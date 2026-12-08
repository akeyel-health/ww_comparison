# Supplement to: "A comparison of two forecasting models for COVID-19
#                 hospitalizations using wastewater concentration data"

# Code written by Alexander Keyel <alexander.keyel@health.ny.gov>

# Identify proposed evaluation dates that are missing wastewater data and
# provide a summary of sample sizes for the analysis for reporting purposes

Check.Evaluation.Dates = function(proposed.evaluation.dates, ww.data, focal.dates,
                                  sample.sizes, failed.dates.file){
  #### Read in wastewater data for assessing sample sizes
  ww.df = read.csv(ww.data)
  # Correct NA for St. Lawrence region issue
  ww.df$region[ww.df$county == "St Lawrence"] = "North Country"
  ww.df$NumDate = as.numeric(as.Date(ww.df$date))
  ww.df$lab_wwtp_unique_id = as.numeric(as.factor(ww.df$WWTP))
  # Natural log used here, but base 10 would lead to same outcome - used to identify NA's,
  # and ww.df object is not saved below here, so these edits are not permanent.
  ww.df$log_conc = log(ww.df$pcr_target_avg_conc) 
  
  # Check for duplicates in ww.df
  nrow(ww.df)
  test.df = ww.df[ , c("date", "region", "lab_wwtp_unique_id")]
  test2.df = test.df[!duplicated(test.df), ]  #25462 without region
  test3 = test.df[duplicated(test.df), ]
  if (nrow(test2.df) != nrow(ww.df)){
    warning("Need to handle duplicate entries. For now, just dropping them.")
    ww.df = ww.df[!duplicated(test.df), ] # uses the duplicates identified by test.df, to remove from ww.df
  }
  
  #### Read in evaluation dates (will merge by region, to avoid data frame bloat)
  eval.df = read.csv(proposed.evaluation.dates) # Evaluation dates are every two weeks
  
  # Set a threshold for length of wastewater data window
  # Not all forecast dates have 90 days of wastewater training data behind them 
  # 90 days is an absolute requirement for hospitalization data per package rules
  days.before = 90
  min.required = 80 
  sample.min = 5 
  forecast.horizon = 28
  
  regions = unique(ww.df$region)
  # Loop through regions 
  good.dates = data.frame(forecast.date = NA, region = NA, label = NA)
  failed.dates = data.frame(forecast.date = NA, region = NA, label = NA, failcode = NA)
  for (i in 1:length(regions)){
    region = regions[i]
    # Reading in led to dropping spaces from the region headers - need to sub those out of the region names
    eval_field = sprintf("%s_trend", gsub(" ", ".", region))
    eval_field = gsub("-", ".", eval_field)
    
    region.df = ww.df[ww.df$region == region, ]
    n.wwtp = length(unique(region.df$lab_wwtp_unique_id))
    
    n.dates = max(ww.df$NumDate, na.rm = TRUE) - min(ww.df$NumDate, na.rm = TRUE) + 1 # +1 is to be inclusive of end point
    date.df = data.frame(NumDate = rep(seq((min(ww.df$NumDate, na.rm = TRUE)), (max(ww.df$NumDate, na.rm = TRUE))), n.wwtp),
                         lab_wwtp_unique_id = sort(rep(unique(region.df$lab_wwtp_unique_id), n.dates)))
    
    region.date.df = merge(date.df, region.df, by = c("NumDate", 'lab_wwtp_unique_id'), all.x = TRUE)
    region.date.df = merge(region.date.df, eval.df[ ,c("NumDate", eval_field)], by = c('NumDate'), all.x = TRUE)
    
    # Find out how many in increasing and decreasing categories
    increasing.tier1 = region.date.df$NumDate[region.date.df[[eval_field]] == 1]
    increasing.tier1 = increasing.tier1[!is.na(increasing.tier1)]
    increasing.tier1 = unique(increasing.tier1)
    i1 = rep(1, length(increasing.tier1))
    
    increasing.tier2 = region.date.df$NumDate[region.date.df[[eval_field]] == 2]
    increasing.tier2 = increasing.tier2[!is.na(increasing.tier2)]
    increasing.tier2 = unique(increasing.tier2) # 12 for Long Island
    i2 = rep(2, length(increasing.tier2))
    
    increasing = c(increasing.tier1, increasing.tier2)
    
    decreasing.tier1 = region.date.df$NumDate[region.date.df[[eval_field]] == 3]
    decreasing.tier1 = unique(decreasing.tier1[!is.na(decreasing.tier1)])
    decreasing.tier2 = region.date.df$NumDate[region.date.df[[eval_field]] == 4]
    decreasing.tier2 = unique(decreasing.tier2[!is.na(decreasing.tier2)])
    d1 = rep(3, length(decreasing.tier1))
    d2 = rep(4, length(decreasing.tier2))
    # 21 + 13 for Long Island
    
    decreasing = c(decreasing.tier1, decreasing.tier2)
    
    remaining = region.date.df$NumDate[region.date.df[[eval_field]] == 0 |  region.date.df[[eval_field]] == 5] # Grab the things that are not classified, but exclude the non-evaluation dates.
    remaining = unique(remaining[!is.na(remaining)])
    r1 = rep(5, length(remaining))
    
    forecast.dates = c(increasing, decreasing, remaining)
    forecast.labels = c(i1,i2,d1,d2, r1)

    # Loop through forecast dates 
    for (j in 1:length(forecast.dates)){
      forecast.date = forecast.dates[j]
      forecast.type = forecast.labels[j]
      # Subset to 90 days prior to forecast date for training data, to reduce the model run time
      # Subset to 28 days after, to limit how far in advance of the forecast date predictions are made
      forecast.df = region.date.df[region.date.df$NumDate >= forecast.date - days.before
                                   & region.date.df$NumDate < forecast.date + forecast.horizon, ]

      # Add required t variable here
      t.df = data.frame(NumDate = seq((forecast.date - days.before), (forecast.date + forecast.horizon - 1)),
                        t = seq(1, days.before + forecast.horizon))
      forecast.df = forecast.df[order(forecast.df$NumDate), ] # Sort by NumDate first
      forecast.df = forecast.df[order(forecast.df$lab_wwtp_unique_id), ] # Then sort by wwtp
      forecast.df = merge(forecast.df, t.df, all.x = TRUE)

      # Drop wastewater treatment plants that do not have wastewater for ANY dates
      #test.df = aggregate(forecast.df$log_conc, by = list(forecast.df$lab_wwtp_unique_id), sum, na.rm = TRUE)
      test.df = aggregate(forecast.df$pcr_target_avg_conc, by = list(forecast.df$lab_wwtp_unique_id), sum, na.rm = TRUE)
      keep = test.df$Group.1[test.df$x > 0] # Find those that have ANY wastewater data
      forecast.df = forecast.df[forecast.df$lab_wwtp_unique_id %in% keep, ]
      
      fail.code = 0
      if (nrow(forecast.df) == 0){
        fail.code = 1
      }
      
      if (fail.code != 1){
        if (min(forecast.df$t[!is.na(forecast.df$log_conc)]) > (90 - min.required)){
          fail.code = 2
        }
      }
      
      # Require at least a certain number of ww samples within the sample period
      if (!fail.code %in% c(1,2)){
        forecast.df$count = 1
        ww.count = aggregate(forecast.df$count[!is.na(forecast.df$log_conc)], by = list(forecast.df$lab_wwtp_unique_id[!is.na(forecast.df$log_conc)]), sum)
        keep2 = ww.count$Group.1[ww.count$x >= sample.min] # Require at least a minimum number of samples
        forecast.df = forecast.df[forecast.df$lab_wwtp_unique_id %in% keep2, ]
        if (nrow(forecast.df) == 0){
          fail.code = 3
        }
      }
      
      # Only proceed if at least min.required days of wastewater data are present
      if (fail.code == 0){
        good.dates = rbind(good.dates, c(forecast.date, region, forecast.type))
      }else{
        failed.dates = rbind(failed.dates, c(forecast.date, region, forecast.type, fail.code))
      }
    }
  }
  
  good.dates = good.dates[2:nrow(good.dates), ] # Drop NA initialization
  write.csv(good.dates, file = focal.dates, row.names = FALSE)
  write.csv(failed.dates[2:nrow(failed.dates), ], file = failed.dates.file, row.names = FALSE)
  
  good.dates.table = table(good.dates$label, by = good.dates$region)
  model.runs = sum(table(good.dates$label, by = good.dates$region)) * 2
  write.csv(good.dates.table, file = sample.sizes)
  message(sprintf("%s model runs for the good dates", model.runs))
}
