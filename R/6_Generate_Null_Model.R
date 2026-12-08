# Supplement to: "A comparison of two forecasting models for COVID-19
#                 hospitalizations using wastewater concentration data"

# Code Author: Alexander Keyel <alexander.keyel@health.ny.gov>

# This script runs two null models to use as a baseline. The first model assumes
# a flat line, while the second assumes sustained linear trend based on the most
# recent 3 data points.

# Function Index
# Generate_Null_Models: Script to run the null models
# run.null.1:           Run the model that assumes no change, but with variability
#                       defined by the error associated with no change
# run.null.2:           Run a linear trend, based on the 3 most recent data points

#' Main function for running a null model
#' 
#' @param nulls The two output files, one for null1 and one for null2.
#' @param week.data The data file containing weekly data
#' @param proposed.evaluation.dates The forecast dates for which to generate forecasts
#' 
Generate_Null_Models = function(nulls, week.data, proposed.evaluation.dates){

  # Break out the three null model output files  
  null1 = nulls[1]
  null2 = nulls[2]
  null3 = nulls[3]
  
  # Read in full hospitalization data set
  week.df = read.csv(week.data)
  
  # Read in evaluation dates for forecasting
  eval.df = read.csv(proposed.evaluation.dates)
  
  # Create data frames to contain the outputs
  null1.df = data.frame(forecast_date = NA, scale = NA, region = NA, obs = NA,
                        prior.obs = NA, prior.err.sd = NA, crps = NA, 
                        training.n = NA, obs.flag = NA)

  null2.df = data.frame(forecast_date = NA, scale = NA, region = NA, obs = NA,
                        predicted.value = NA, predicted.sd = NA,
                        crps = NA, training.n = NA, obs.flag = NA)

  null3.df = data.frame(forecast_date = NA, scale = NA, region = NA, obs = NA,
                        predicted.value = NA, predicted.sd = NA,
                        crps = NA, training.n = NA, obs.flag = NA)
  
    
  regions = unique(week.df$region)
  # Loop through forecast dates
  for (scale in c('natural', 'log')){
    for (i in 1:nrow(eval.df)){
      forecast.date = eval.df$NumDate[i]

      # Loop through regions
      for (j in 1:length(regions)){
        region = regions[j]
        region.df = week.df[week.df$region == region, ]
        
        ## Null Model 1: Simple persistence prediction with error
        if (!file.exists(null1)){
          nm1.forecast = run.null.1(region.df, forecast.date, scale, region)
          null1.df = rbind(null1.df, nm1.forecast)
        }
        
        if (!file.exists(null2)){
          # Null Model 2: Linear trend based on 3 most recent observations
          nm2.forecast = run.null.2(region.df, forecast.date, scale, region)
          null2.df = rbind(null2.df, nm2.forecast)
        }
      }
    }
  }
  
  # The first null model was run before the second, so no need to re-run.
  if (!file.exists(null1)){
    write.csv(null1.df[2:nrow(null1.df), ], file = null1, row.names = FALSE)
  }
  if (!file.exists(null2)){
    write.csv(null2.df[2:nrow(null2.df), ], file = null2, row.names = FALSE)
  }
}


#' Run a simple null model that projects the most recent Incidence forward
#'
#' Consider adjusting lag to be flexible - currently hard-coded to give a 1-week prediction
#' A prior version of this model (not shared, 0Projects/Wastewater/CDC_Model/HospForecast.R)
#' ran the null model for daily data
#'
#' @param simple_null A data frame containing Incidence, subset to a specific region
#' @param forecast.date The monday of the week to be forecast.
#' @param scale 'natural' or 'log' - the scale on which to calculate the CRPS scores
#' @param region the region being run (for inclusion in the data frame)
#' @param incidence.floor A minimum value for incidence, to avoid taking the log of 0.
#' 
#' @return A row containing information for this week's forecast:
#' Forecast date, scale, region, observed incidence, prior week's Incidence,
#' standard deviation based on error for previous forecasts made using prior week's Incidence,
#' and the CRPS score for this forecast against the observed incidence.
#' c(forecast.week, scale, region, obs, mean(x), null.mean.sd, crps_null_score)
#' NOTE: obs and prior obs are log-transformed for log output, but the prior sd is not, because the mean and sd are calculated, and THEN log transformed.
#' May want to consider a less-confusing way of presenting this. 
#' 
run.null.1 = function(simple_null, forecast.date, scale, region,
                      incidence.floor = 0.1){
  forecast.date = as.Date(forecast.date)
  forecast.week = forecast.date + 6 # Need to add 6 to get it to the end of the week to match up
  simple_null$Date = as.Date(simple_null$Date)
  obs = simple_null$Incidence[simple_null$Date == forecast.week]
  
  # Cannot log 0, so if it is log-scale and 0, then set it to the incidence floor value
  # 0.2 was the lowest observed minimum non-zero incidence across all regions. So 0.1 is half the lowest reported non-zero incidence.
  # 0.1 was not added to everything, because this was assumed to be a problem of
  # 0 being below the limit of detection, rather than treating this as a data transformation
  # Basically, with low population size, one would have difficulty observing low-incidence values
  obs.flag = FALSE
  if (obs == 0 & scale == 'log'){
    obs = 0.1 
    obs.flag = TRUE
  }
  
  # Truncate to ensure it's not using future data
  simple_null = simple_null[simple_null$Date < forecast.week, ]
  
  # Ensure it's not using weird 0 data that aren't actually zeros for training
  simple_null = simple_null[simple_null$WeekIndex > 4, ]
  
  # Make sure simple_null is properly sorted
  simple_null = simple_null[order(simple_null$WeekIndex), ]
    
  # Calculate MAE for predictions
  simple_null$Lag = c(NA, simple_null$Incidence[1:(nrow(simple_null) - 1)])
  
  simple_null$ERR = simple_null$Lag - simple_null$Incidence
  training.n = nrow(simple_null) - 1 # Because the first lag is NA
  # Check that there are at least 3 values for calculating sd
  if (training.n < 3){
    nm1.forecast = c(as.character(forecast.date), as.character(scale), as.character(region), as.character(obs),
                     as.character(simple_null$Incidence[nrow(simple_null)]),
                     NA, NA, as.character(training.n), obs.flag = FALSE)
  }else{
    null.mean.sd = sd(simple_null$ERR, na.rm = TRUE) # Calculate SD for observations prior to forecast date
    
    # Predict future Incidence using sd to generate a prediction interval 
    if (scale == "natural"){
      y = obs
      x = simple_null$Incidence[nrow(simple_null)] # Use the most recent Incidence observation
      crps_null_score = crps(y, family = 'normal', mean = x, sd = null.mean.sd)
    }
    if (scale == "log"){
      n.draws = 1000
      y = log(obs)
      x = rnorm(n.draws, mean = simple_null$Incidence[nrow(simple_null)], sd = null.mean.sd)
      x[x <incidence.floor] = incidence.floor # Put in a floor for incidence predictions to prevent negative/0 predictions
      x = log(x)
      crps_null_score = crps_sample(y, dat = x)
    }
    
    nm1.forecast = c(as.character(forecast.date), as.character(scale), 
                     as.character(region), as.character(y),
                     as.character(mean(x)), as.character(null.mean.sd),
                     as.character(crps_null_score), as.character(training.n),
                     obs.flag = obs.flag)
  }
  
  return(nm1.forecast)
}

#' Define a function to run the second null model
#' 
#' Switching from an R(t)-based null to a linear trend
#' NOTE: in this current version, the model may predict negative Incidence
#' when using a natural scale. An upgraded version that truncates to 0 may be
#' desirable for future use. Also consider adding the slope, intercept, and
#' se of slope estimate to null model outputs
#' 
#' @param linear_null a region-subset dataframe of Incidence
#' @param forecast.date The monday of the week to be forecast.
#' @param scale  'natural' or 'log' - the scale on which to calculate the CRPS scores
#' @param region the region being run (for inclusion in the data frame)

run.null.2 = function(linear_null, forecast.date, scale, region){
  
  forecast.date = as.Date(forecast.date)
  forecast.week = forecast.date + 6 # Need to add 6 to get it to the end of the week to match up
  linear_null$Date = as.Date(linear_null$Date)
  obs = linear_null$Incidence[linear_null$Date == forecast.week]
  
  # See note in run.null.1: basically adding a semi-arbitrary low incidence to 0's for log purposes
  obs.flag = FALSE
  if (obs == 0 & scale == 'log'){
    obs = 0.1 
    obs.flag = TRUE
  }
  
  # Truncate to ensure it's not using future data
  linear_null = linear_null[linear_null$Date < forecast.week, ]
  
  # Ensure it's not using weird 0 data that aren't actually zeros for training
  linear_null = linear_null[linear_null$WeekIndex > 4, ]
  
  # Make sure linear_null is properly sorted
  linear_null = linear_null[order(linear_null$WeekIndex), ]
  
  training.n = nrow(linear_null)
  
  if (training.n < 3){
    nm2.forecast = c(as.character(forecast.date), as.character(scale), as.character(region), as.character(obs),
                     NA,NA, NA, as.character(training.n), obs.flag = FALSE)
  }else{
    # Subset to 3 most recent records
    linear_null = linear_null[(nrow(linear_null) - 3):nrow(linear_null), ]
    
    if (scale == 'natural'){
      lin.reg = lm(Incidence ~ NumDate, data = linear_null)
    }
    if (scale == 'log'){
      obs = log(obs)
      linear_null$Incidence[linear_null$Incidence <= 0] = 0.1
      lin.reg = lm(log(Incidence) ~ NumDate, data = linear_null)
    }
    pred.df = data.frame(NumDate = as.numeric(forecast.week))
    pred.out = predict(lin.reg, newdata = pred.df, se.fit = TRUE)
    
    # Consider pulling individual draws and evaluation those after truncating negative values to 0
    crps_null_score = crps(obs, mean = pred.out$fit, sd = pred.out$se.fit * sqrt(3), family = "normal")
    null.ci = as.character(pred.out$se.fit * sqrt(3))
    
    nm2.forecast = c(as.character(forecast.date), as.character(scale), 
                     as.character(region), as.character(obs),
                     as.character(pred.out$fit), null.ci,
                     as.character(crps_null_score), as.character(training.n),
                     obs.flag = obs.flag)
  }
  return(nm2.forecast)
}

