# Supplement to: "A comparison of two forecasting models for COVID-19
#                 hospitalizations using wastewater concentration data"

# Code written by Alexander Keyel <alexander.keyel@health.ny.gov>

# Goal: Fit R(t) at the scale of the state,
# then compare the classification to regional R(t)'s

# NOTE: Mostly irrelevant to the above manuscript, but part of a shared
#       processing workflow with another manuscript in preparation.

# Load required packages
library(zoo)
library(EpiEstim)

Run.Rt.Classify = function(cleaned.daily.hospitalizations, step2.main.output,
                           diagnostic.folder){
  if (!file.exists(diagnostic.folder)){dir.create(diagnostic.folder)}
  # Read in hospitalization data
  hosp.df = read.csv(cleaned.daily.hospitalizations)
  # For some reason, data before May 2, 2020 are coming up 0. But was present in the original data set from Dustin
  hosp.df = hosp.df[hosp.df$NumDate > 18383, ] # Drop weird 0's that weren't actually zeros
  regions = unique(hosp.df$region) # 10
  
  rt.df = data.frame(NumDate = seq(18384, 19898)) # Hard-coded based on 1st non-zero data and max of hosp.df
  
  # Aggregate for state R(t) calculation
  hosp.df$count = 1
  state.df = aggregate(hosp.df$Hospitalizations_7avg, by = list(hosp.df$NumDate), sum)
  colnames(state.df) = c("NumDate", "Hospitalizations_7avg")
  
  # For the data range, all regions appear to be equally represented in this data set
  state.df$timestep = seq(1, nrow(state.df))
  
  write.csv(state.df, "diagnostics/state_df.csv", row.names = FALSE)
  
  # Calculate R(t) based on hospitalizations -look at difference in R(t) before and after time point
  rt_config = make_config(list(t_start=c(4:(nrow(state.df)-4)), t_end=c(8:(nrow(state.df))),
                               mean_si = 5.29, std_si = 5.32,
                               mean_prior=5, std_prior=5, cv_posterior=0.3))
  r_sim <- estimate_R(incid=state.df$Hospitalizations_7avg, method = "parametric_si", config = rt_config)
  
  update.df = data.frame(timestep = r_sim$R$t_end)
  update.df$state_rt = r_sim$R$`Mean(R)`
  update.df$state_lower = r_sim$R$`Quantile.0.05(R)`
  update.df$state_upper = r_sim$R$`Quantile.0.95(R)`
  update.df = merge(update.df, state.df[ ,c("timestep", "NumDate")], by = 'timestep')
  update.df$timestep = NULL # Drop the timestep column, because this may be different for each region, and that will get confusing.
  
  rt.df = merge(rt.df, update.df, by = 'NumDate', all.x = TRUE)
  
  
  # Calculated regional R(t)'s
  for (region in regions){
    # Add this region to timestep.df
    lower.ci.field = sprintf("%s_lower", region)
    upper.ci.field = sprintf("%s_upper", region)
    rt.estimate.field = sprintf("%s_rt", region)
    
    hosp.df2 = hosp.df[hosp.df$region == region, ]
    # Remove NA rows
    hosp.df2 = hosp.df2[!is.na(hosp.df2$Hospitalizations_7avg), ]
    # Add timestep
    hosp.df2$timestep = seq(1,nrow(hosp.df2)) # R(t) uses timesteps, but we need to merge based on NumDate, or we'll have an awful jumble of dates
    
    # Calculate R(t) based on hospitalizations -look at difference in R(t) before and after time point
    rt_config = make_config(list(t_start=c(4:(nrow(hosp.df2)-4)), t_end=c(8:(nrow(hosp.df2))),
                                 mean_si = 5.29, std_si = 5.32,
                                 mean_prior=5, std_prior=5, cv_posterior=0.3))
    r_sim <- estimate_R(incid=hosp.df2$Hospitalizations_7avg, method = "parametric_si", config = rt_config)
    
    update.df = data.frame(timestep = r_sim$R$t_end)
    update.df[[rt.estimate.field]] = r_sim$R$`Mean(R)`
    update.df[[lower.ci.field]] = r_sim$R$`Quantile.0.05(R)`
    update.df[[upper.ci.field]] = r_sim$R$`Quantile.0.95(R)`
    update.df = merge(update.df, hosp.df2[ ,c("timestep", "NumDate")], by = 'timestep')
    update.df$timestep = NULL # Drop the timestep column, because this may be different for each region, and that will get confusing.
    
    rt.df = merge(rt.df, update.df, by = 'NumDate', all.x = TRUE)
  }
  
  # Quick QC plot to see how everything looks
  pdf("diagnostics/rt/quick_rt_plot.pdf")
  plot(rt.df$NumDate, rt.df$state_rt)
  for (i in 1:length(regions)){
    region = regions[i]
    lines(rt.df$NumDate, rt.df[[sprintf("%s_rt",region)]], col = i)
  }
  dev.off()
  
  # Compare each regional R(t) to the state R(t) for timesteps where the state R(t) is statistically distinguishable from 1
  
  # Classify each region as increasing, decreasing, or around 1
  # 1 = increasing
  # 2 = increasing R(t) estimate and increasing at state level
  # 3 = decreasing
  # 4 = decreasing R(t) estimate and decreasing at the state level
  # 5 = not increasing or decreasing, and not sig. different from 1 at state level
  # 0 = some other combination (e.g., increasing R(t) estimate and decreasing at state level)
  
  summary.df = data.frame(code = seq(0,5), description = c('other', "sig_increasing", "increasing_sig_increaseing_state",
                                                           'sig_decreasing', 'decreasing_sig_decreasing_state',
                                                           'stable_stable_state'))
  
  for (i in 1:length(regions)){
    region = regions[i]
    r.field = sprintf("%s_trend", region)
    r.lower = sprintf("%s_lower", region)
    r.upper = sprintf("%s_upper", region)
    r.est = sprintf("%s_rt", region)
    
    rt.df[[r.field]] = 0
    rt.df[[r.field]][rt.df[[r.est]] > 1 & rt.df$state_lower > 1] = 2
    rt.df[[r.field]][rt.df[[r.lower]] > 1] = 1 # this line comes after, to ensure those that are sig. on their own aren't reclassified
    rt.df[[r.field]][rt.df[[r.est]] < 1 & rt.df$state_upper < 1] = 4 # point estimate is decreasing and state trend is decreasing
    rt.df[[r.field]][rt.df[[r.upper]] < 1] = 3
    rt.df[[r.field]][(rt.df[[r.lower]] < 1 & rt.df[[r.upper]] > 1) & 
                       (rt.df$state_lower < 1 & rt.df$state_upper > 1)] = 5
    
    # checkdf was used to visually inspect the results and confirm that the expected outcomes were observed.
    #check.df = rt.df[ , c("NumDate", "state_rt", "state_lower", "state_upper", "Capital Region_rt", "Capital Region_lower",
    #                    "Capital Region_upper", "Capital Region_trend")]
    this.table = table(rt.df[[r.field]]) # Substantially boosts sample size for increasing/decreasing if we accept this approach.
    this.table = matrix(c(names(this.table), this.table), byrow = FALSE, ncol = 2)
    colnames(this.table) = c("code", sprintf("%s_count", region))
    summary.df = merge(summary.df, this.table, by = 'code', all.x = TRUE)
  }
  
  write.csv(summary.df, "diagnostics/rt/RT_by_region_summary.csv", row.names = FALSE)
  
  ### Thin out R(t) estimates to preserve independence
  start.pad = 8 # Start on 18392 [2024-08-30: Changed start to be on Sunday, so that the forecasts are on the first day of an epi week, not the last - need to have the data released.]
  sample.window = 13 # Pads 13 days between samples - every 2 weeks including the sample
  sample.interval = c(1, rep(0, sample.window)) 
  sample.times = floor((nrow(rt.df) - start.pad) / (sample.window + 1))
  end.pad = (nrow(rt.df) - start.pad) %% (sample.window + 1) - 1 # Add one last sample, and pad remainder as 0's.
  evaluate.vec = c(rep(0,start.pad), rep(sample.interval, sample.times), c(1, rep(0, end.pad)))
  
  rt.df = cbind(rt.df, evaluate.vec)
  write.csv(rt.df, "diagnostics/rt/RT_by_region.csv", row.names = FALSE)
  
  eval.df = rt.df[rt.df$evaluate.vec == 1, ] # from 1515 to 108.
  
  eval.summary.df = data.frame(code = seq(0,5))
  for (i in 1:length(regions)){
    region = regions[i]
    r.field = sprintf("%s_trend", region)
    this.table = table(eval.df[[r.field]])
    this.table = matrix(c(names(this.table), this.table), byrow = FALSE, ncol = 2)
    colnames(this.table) = c("code", sprintf("%s_count", region))
    eval.summary.df = merge(eval.summary.df, this.table, by = 'code', all.x = TRUE)
  }
  
  # Replace Mid-Hudson and Long Island NA's with 0's - there just weren't any of these to join!
  eval.summary.df$`Mid-Hudson_count`[1] = 0
  eval.summary.df$`Long Island_count`[1] = 0
  
  write.csv(eval.df, step2.main.output, row.names= FALSE)
  write.csv(eval.summary.df, "diagnostics/rt/Evaluation_Dates_14_Sunday_Summary.csv", row.names = FALSE)
  
  plot.eval.df = eval.df # Create a new data frame to allow re-coding.
  
  # And this does not consider the idea that the data will be aggregated weekly...
  pdf("diagnostics/rt/Rt_Trend_by_region_14_all.pdf")
  for (region in regions){
    rt.field = sprintf("%s_rt", region)
    trend.field = sprintf("%s_trend", region)
    
    # Check that y limits are sufficient,if not, recode.
    add.warning = 0
    if (max(plot.eval.df[[rt.field]] > 1.8)){
      #North Country has some values that exceed the upper limit.
      plot.eval.df[[rt.field]][plot.eval.df[[rt.field]] > 1.8] = 1.8
      add.warning = 1
    }
    if (min(plot.eval.df[[rt.field]] < 0.7)){stop("Please adjust ylim max")}
    
    
    # Make a plot to visualize what this looks like
    plot(plot.eval.df$NumDate, plot.eval.df$state_rt, col = 'white', ylim = c(0.7, 1.8),
         xlab = "Numeric Date", ylab = "R(t) estimate")
    
    # Put in context of all data - what data are we selecting?
    lines(rt.df$NumDate, rt.df$state_rt, lty = 2)
    points(rt.df$NumDate[rt.df[[trend.field]] == 1],
           rt.df[[rt.field]][rt.df[[trend.field]] == 1],
           col = 'firebrick4', pch = 16, cex = 0.5)
    
    points(rt.df$NumDate[rt.df[[trend.field]] == 2],
           rt.df[[rt.field]][rt.df[[trend.field]] == 2],
           col = 'firebrick2', pch = 6, cex = 0.5)
    
    points(rt.df$NumDate[rt.df[[trend.field]] == 3],
           rt.df[[rt.field]][rt.df[[trend.field]] == 3],
           col = 'dodgerblue3', pch = 17, cex = 0.5)
    
    points(rt.df$NumDate[rt.df[[trend.field]] == 4],
           rt.df[[rt.field]][rt.df[[trend.field]] == 4],
           col = 'dodgerblue1', pch = 3, cex = 0.5)
    
    # For now, group 'stable' and 'other'.
    points(rt.df$NumDate[rt.df[[trend.field]] == 0 | rt.df[[trend.field]] == 5],
           rt.df[[rt.field]][rt.df[[trend.field]] == 0 | rt.df[[trend.field]] == 5],
           col = 'gray', pch = 16, cex = 0.5)
    
    
    # Now plot those selected for evaluation
    lines(plot.eval.df$NumDate, plot.eval.df$state_rt)
    points(plot.eval.df$NumDate[plot.eval.df[[trend.field]] == 1],
           plot.eval.df[[rt.field]][plot.eval.df[[trend.field]] == 1],
           col = 'firebrick4', pch = 16, cex = 1.25)
    
    points(plot.eval.df$NumDate[plot.eval.df[[trend.field]] == 2],
           plot.eval.df[[rt.field]][plot.eval.df[[trend.field]] == 2],
           col = 'firebrick4', pch = 15)
    
    points(plot.eval.df$NumDate[plot.eval.df[[trend.field]] == 3],
           plot.eval.df[[rt.field]][plot.eval.df[[trend.field]] == 3],
           col = 'dodgerblue3', pch = 17, cex = 1.25)
    
    points(plot.eval.df$NumDate[plot.eval.df[[trend.field]] == 4],
           plot.eval.df[[rt.field]][plot.eval.df[[trend.field]] == 4],
           col = 'dodgerblue3', pch = 15)
    
    # For now, group 'stable' and 'other'.
    points(plot.eval.df$NumDate[plot.eval.df[[trend.field]] == 0 | plot.eval.df[[trend.field]] == 5],
           plot.eval.df[[rt.field]][plot.eval.df[[trend.field]] == 0 | plot.eval.df[[trend.field]] == 5],
           col = 'black', pch = 16, cex = 0.5)
    
    mtext(region)
    if (add.warning == 1){
      mtext("R(t) values > 1.8 were recoded to 1.8 to fit on the plot", line = -1)
    }
  }
  dev.off()
}

