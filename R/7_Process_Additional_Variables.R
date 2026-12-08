# Supplement to: "A comparison of two forecasting models for COVID-19
#                 hospitalizations using wastewater concentration data"

# Code Author: Alexander Keyel <alexander.keyel@health.ny.gov>

# NOTE: Used primarily by a second manuscript in preparation, but part of a
# shared data processing workflow.

# Process additional variables for consideration
library(ggplot2)
library(dplyr)
library(zoo)
library(lubridate)

# Index of additional variables to consider
# Time dimensions
# Quantity of WW data
# Number of Treatment plants
# Hospitalization variability

# Index of functions in this file:
#  Process.Additional.Variables: Overview function to run everything in an organized manner
#  Get.Time.Dimensions: Calculate different time dimensions as covariates for analysis
#  explore.sine.wave: Function to fit regional sine waves
#  fit.sine.wave: Function to fit a single state-wide sine wave to the time dimension
#  Get.WW.Dimensions: Function to calculate numbers of treatment plants and sampling effort
#  Get.Hosp.Var: Function to calculate variability in hospitalizations based on
#  a moving window of standard deviations

Process.Additional.Variables = function(additional.variables, week.lookup,
                                        ww.data, week.data){
  
  time.dimensions = additional.variables[1]
  ww.variables = additional.variables[2]
  hospitalization.variability = additional.variables[3]
  
  if (!file.exists(time.dimensions)){
    Get.Time.Dimensions(time.dimensions, week.lookup)
  }
  if (!file.exists(ww.variables)){
    Get.WW.Dimensions(ww.variables, week.lookup, ww.data)
  }
  if (!file.exists(hospitalization.variability)){
    Get.Hosp.Var(hospitalization.variability, week.data)
  }
}

###### Time dimensions ######
Get.Time.Dimensions = function(time.dimensions, week.lookup){
  weeks = read.csv(week.lookup)
  # Forecast date
  weeks$Date = as.Date(weeks$NumDate)
  # Year
  weeks$Year = as.numeric(sapply(as.character(weeks$Date), substr, 1, 4))
  # Month as 1-12 and as continuous
  weeks$Month = as.numeric(sapply(as.character(weeks$Date), substr, 6,7))
  weeks$Month_Index = weeks$Month + (weeks$Year - 2020)*12
  # Jan - June and July - Dec, as repeating, and as continuous increments
  weeks$SemiAnnual = 1
  weeks$SemiAnnual[weeks$Month > 6] = 2
  weeks$SemiAnnual_Index = weeks$SemiAnnual + (weeks$Year - 2020)*2
  # Divide year into 4 quarters. Either repeat, or increment across years.
  weeks$Quarterly = 1
  weeks$Quarterly[weeks$Month > 3] = 2
  weeks$Quarterly[weeks$Month > 6] = 3
  weeks$Quarterly[weeks$Month > 9] = 4
  weeks$Quarterly_Index = weeks$Quarterly + (weeks$Year - 2020)*4

  # Idea here is there is a winter peak and a summer lull,
  # so adding indicators for winter, summer, and not-winter/summer
  weeks$Custom = 1 # Nov, Dec, Jan
  weeks$Custom[weeks$Month %in% c(2,3,4,5,9,10)] = 2
  weeks$Custom[weeks$Month %in% c(6,7,8)] = 3 # June, July, August

  # Try a sine wave fit 
  region.params.df = explore.sine.wave(week.data)
  # Predicted values based on a simple sine wave fit
  weeks$Sinusoidal_Index = fit.sine.wave(week.data, region.params.df, weeks) 
  
  write.csv(weeks, time.dimensions, row.names = FALSE)
}

### Fit a sine wave to SARS-CoV-2 hospitalizations by region
explore.sine.wave = function(week.data){
  week.hosp.df = read.csv(week.data)
  
  region.params.df = data.frame(region = "Initial", A = 8.2, B = 2*pi/52,
                                C = 30.3, D = 11, A.std.err = NA,
                                B.std.err = NA, C.std.err = NA, D.std.err = NA)
  tiff("diagnostics/SineFit_by_region.tif", res = c(300), compression = c('lzw'),
       height = 1800, width = 2400)
  par(mfrow = c(2,5))
  par(mar = c(0,0,0,0))
  par(oma = c(4,4,2,2))
  
  # Note: Week index of 1 is in April!
  regions = unique(week.hosp.df$region)
  for (i in 1:length(regions)){
    region = regions[i]
    region.week = week.hosp.df[week.hosp.df$region == region, ]
    # Start with mid-hudson, to keep things simpler
    region.week = region.week[region.week$WeekIndex > 4, ] # Remove weird leading zeros
    
    # Mid-Hudson fitted parameters from testing:
    #8.2, 0.127, 30.3, 11
    
    # Need to convert the dates into radians, then take the sine,
    # and do it with the appropriate phase off-set
    initial_params <- list(A = 8.2, B = 2*pi/52, C = 30.3, D = 11)
    model <- nls(Incidence ~ A * sin(B * (WeekIndex - C)) + D, 
                 data = region.week,
                 start = initial_params)
    model.summary = summary(model)
    new.row = c(region, model.summary$coefficients[ ,1], model.summary$coefficients[ ,2])
    region.params.df = rbind(region.params.df, new.row)
    
    region.week$fitted_values <- predict(model)
    
    ylab = ""
    yaxt = 'n'
    if (i == 1| i == 6){
      ylab = "Incidence"
      yaxt = 's'}
    xlab = ""
    xaxt = 'n'
    if (i > 5){
      xlab = "Week Index"
      xaxt = 'n'
    }
    plot(region.week$WeekIndex, region.week$Incidence, xlab = xlab, ylab = ylab,
         ylim = c(0,85), xaxt = xaxt, yaxt = yaxt, xpd = NA)
    lines(region.week$WeekIndex, region.week$fitted_values)
    mtext(region, side = 3, line = -1.5)
  }
  
  dev.off()
  
  write.csv(region.params.df, file = "diagnostics/SineParameters_for_Region_fits.csv",
            row.names = FALSE)
  return(region.params.df)
}

fit.sine.wave = function(week.data, region.params.df, weeks){
  
  week.hosp.df = read.csv(week.data)
  mean.A = mean(as.numeric(region.params.df[2:nrow(region.params.df), "A"]))
  mean.B = mean(as.numeric(region.params.df[2:nrow(region.params.df), "B"]))
  mean.C = mean(as.numeric(region.params.df[2:nrow(region.params.df), "C"]))
  mean.D = mean(as.numeric(region.params.df[2:nrow(region.params.df), "D"]))
  
  initial_params <- list(A = mean.A, B = mean.B, C = mean.C, D = mean.D)
  model <- nls(Incidence ~ A * sin(B * (WeekIndex - C)) + D, 
               data = week.hosp.df,
               start = initial_params)
  model.summary = summary(model)
  pred_values <- predict(model, newdata = weeks)
  
  return(pred_values)
}

###### Wastewater Information ######
Get.WW.Dimensions = function(ww.variables, week.lookup, ww.data){
  ww = read.csv(ww.data) 
  
  # Read in a file where the weeks have already been classified
  weeks = read.csv(week.lookup)
  ww$NumDate = as.numeric(as.Date(ww$date))
  ww = merge(ww, weeks, by = "NumDate", all.x = TRUE)
  ww$count = 1 # Add a variable for the aggregation to aggregate
  
  # Get count of ww samples by treatment plant by region by week
  wwtp.samples = aggregate(ww$count, by = list(ww$region, ww$sw_id, ww$WeekIndex), sum)
  # This will silently omit weeks with 0's.
  colnames(wwtp.samples) = c('region', 'sw_id', "WeekIndex", "N_Samples") 
  
  sample.info = table(wwtp.samples$N_Samples)
  sample.info2 = t(t(sample.info)) # It displays in a horizontal format initially, but it is actually columns, so the double transpose makes it look like columns.
  colnames(sample.info2) = c("Count_in_Dataset")
  cat("Samples_Per_Week,", file = "diagnostics/WWTP_samples_by_WWTP.csv")
  write.table(sample.info2, file = "diagnostics/WWTP_samples_by_WWTP.csv", append = TRUE, sep = ",")
  
  # Get count of treatment plants by region by week
  wwtp.samples$count_for_aggregation = 1
  wwtp.count = aggregate(wwtp.samples$count_for_aggregation, by = list(wwtp.samples$region, wwtp.samples$WeekIndex),
                         sum)
  colnames(wwtp.count) = c("region", "WeekIndex", "N_WWTPs")
  warning("Looks like most recent week for SARS-CoV-2 was incomplete. Dropping these inconsistent weeks.")
  wwtp.count = wwtp.count[wwtp.count$WeekIndex < 213, ] # All the 213's look incomplete
  wwtp.count = wwtp.count[!(wwtp.count$WeekIndex == 212 & wwtp.count$region == "Long Island"), ] # Drop 212 for Long Island
  wwtp.count = wwtp.count[!(wwtp.count$WeekIndex == 212 & wwtp.count$region == "Western New York"), ] # Drop 212 for Long Island
  
  #### Add percent of population covered as a covariate

  # Find population covered by each ww treatment plant
  wwtp.pop = aggregate(ww$pop.served, by = list(ww$sw_id), mean) # Should all be the same for this data set, so taking the mean should just grab the values
  colnames(wwtp.pop) = c("sw_id", "pop.served")

  # Get unique list of ww treatment plants at each time point
  wwtp.samples2 = merge(wwtp.samples, wwtp.pop, by = 'sw_id', all.x = TRUE)
  
  # Sum up the population
  wwtp.covered = aggregate(wwtp.samples2$pop.served, by = list(wwtp.samples2$region, wwtp.samples2$WeekIndex),
                           sum)
  colnames(wwtp.covered) = c("region", "WeekIndex", "pop.served")
  
  # Merge with wwtp.count object to output the result
  wwtp.count = merge(wwtp.count, wwtp.covered, by = c('region', 'WeekIndex'), all.x = TRUE)
  
  write.csv(wwtp.count, file = ww.variables, row.names = FALSE)
  
  # make a diagnostic plot of WWTP's by week
  wwtp.num.plot = ggplot(wwtp.count, aes(WeekIndex, N_WWTPs))
  wwtp.num.plot = wwtp.num.plot + geom_point(aes(colour = factor(region)))
  wwtp.num.plot
  save(wwtp.num.plot, file = "diagnostics/WastewaterTreatmentPlants_by__week_and_region_ggplot_object.rda")
  tiff(filename = "diagnostics/WastewaterTreatmentPlants_by_week_and_region.tif", 
       height = 1200, width = 1200, compression = c('lzw'), res = c(150))
  wwtp.num.plot
  dev.off()
  
  # make a diagnostic plot of population served by week
  wwtp.pop.plot = ggplot(wwtp.count, aes(WeekIndex, pop.served))
  wwtp.pop.plot = wwtp.pop.plot + geom_point(aes(colour = factor(region)))
  wwtp.pop.plot
  save(wwtp.pop.plot, file = "diagnostics/WastewaterPopulationServed_by__week_and_region_ggplot_object.rda")
  tiff(filename = "diagnostics/WastewaterPopulationServed_by_week_and_region.tif", 
       height = 1200, width = 1200, compression = c('lzw'), res = c(150))
  wwtp.pop.plot
  dev.off()
}


###### Hospitalization variability - can come from the weekly hospitalization data set #####
Get.Hosp.Var = function(hospitalization.variability, week.data){
  week.hosp.df = read.csv(week.data)

  # Drop early week indices - no WW Data for these, and not sure I trust these data
  # By week 5, things start to look OK.
  week.hosp.df = week.hosp.df[week.hosp.df$WeekIndex > 4, ]
  
  week.hosp.df = week.hosp.df %>% 
    group_by(region) %>%
    arrange(region) %>% 
    mutate(sd_12 = rollapply(Incidence, 12, FUN = sd, fill = NA, align = 'right'))
  
  # Now plot it
  hosp.plot = ggplot(week.hosp.df, aes(WeekIndex, sd_12))
  hosp.plot = hosp.plot + geom_line(aes(colour = factor(region)))
  hosp.plot = hosp.plot + ylab("SD Incidence (12-week moving window)")
  hosp.plot
  save(hosp.plot, file ="diagnostics/Incidence_sd_12_week_moving_average_by_region_plot_object.rda" )
  tiff(filename = "diagnostics/Incidence_sd_12_week_moving_average_by_region.tif", 
       height = 1200, width = 1200, compression = c('lzw'), res = c(150))
  hosp.plot
  dev.off()
  
  hosp.out = week.hosp.df[ , c("WeekIndex", "region", "sd_12")]
  hosp.out = hosp.out[!is.na(hosp.out$sd_12), ]
  write.csv(hosp.out, hospitalization.variability,
            row.names = FALSE)
}

