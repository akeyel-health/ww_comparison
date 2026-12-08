# Supplement to: "A comparison of two forecasting models for COVID-19
#                 hospitalizations using wastewater concentration data"

# Code written by Alexander Keyel <alexander.keyel@health.ny.gov>

# Forecast weekly incidence using the wwinference model

## Load Required packages
# remotes::install_github("CDCgov/ww-inference-model")
# ww-inference-model: last updated on 2024-12-03; Version 0.1.1.99
# R Version 4.3.3 (2024-02-29)
# RStudio Version 2023.12.1+402 "Ocean Storm" Release 
library(wwinference)

# Read in package inputs
pop.df = read.csv('data/inputs/Population_by_Region.csv')
hosp_data_eval_all = read.csv("data/inputs/DailyInterpolated.csv") # This is the full data set
hosp_data_eval_all$daily_hosp_admits = hosp_data_eval_all$Hospitalizations
hosp_data_eval_all$Hospitalizations = NULL #Drop redundant column
ww_data = read.csv("data/inputs/ww.data_2024-04-24_loq.csv") 
warning("Wastewater data stops 2 months prior to the hospitalization data")
ww_data$date = as.Date(ww_data$date)
ww_data$NumDate = as.numeric(ww_data$date)

# Check for Duplicate WW entries (dropping duplicates for now - but <5% of the NY data set)
ww_data$lab_wwtp_unique_id = as.numeric(as.factor(ww_data$sw_id))
dup.check = max(duplicated(ww_data[ ,c('NumDate', 'lab_wwtp_unique_id')]))
if (dup.check > 0){
  n.dups = sum(duplicated(ww_data[ ,c('NumDate', 'lab_wwtp_unique_id')])) # 2 duplicates for Long Island set
  ww_data = ww_data[!duplicated(ww_data[ ,c('NumDate', 'lab_wwtp_unique_id')]), ] # 2088 for Long Island
  warning(sprintf("%s duplicate sample dates were dropped.", n.dups))
}

ww_data$site_pop = ww_data$pop.served

wwtps.temp = unique(ww_data$lab_wwtp_unique_id)
for (m in 1:length(wwtps.temp)){
  subpop = ww_data[ww_data$lab_wwtp_unique_id == wwtps.temp[m], ]
  if (length(unique(subpop$pop.served)) > 1){
    message(unique(subpop$WWTP))
    message(unique(subpop$region))
  }
}

# Lot of NA values in the data set where LOQ < 5. 
warning("NA's for values below LOQ. These are being filled with an arbitrary small value")
ww_data$pcr_target_avg_conc[is.na(ww_data$pcr_target_avg_conc)] = (0.5 * ww_data$LOQ[is.na(ww_data$pcr_target_avg_conc)])
# Changed to use 0.5 * LOD, which is what is used by NWSS

# Set up parameters for model fitting
params = get_params(system.file('extdata', 'example_params.toml', package = 'wwinference'))
calibration_time = 90
forecast_horizon = 28
generation_interval = infection_feedback_pmf = default_covid_gi
inf_to_hosp = wwinference::default_covid_inf_to_hosp

# Compile statistical model for processing
# Same model is used for no_ww run - just need a line of include_ww = FALSE
model = wwinference::compile_model()

good.dates = read.csv("data/eval_dates/ValidEvaluationDates.csv")

# Get starting/ending indices for each region
start.i.vec = c(1)
end.i.vec = c()
current.region = good.dates$region[1]
for (i in 2:nrow(good.dates)){
  if (good.dates$region[i] != current.region){
    start.i.vec = c(start.i.vec, i)
    end.i.vec = c(end.i.vec, (i - 1))
    current.region = good.dates$region[i]
  }
}
end.i.vec = c(end.i.vec, nrow(good.dates)) # Add last row as an end
if (length(start.i.vec) != length(end.i.vec)){
  stop("These need to match")
}

# Run for non-wastewater and with wastewater
# Starting with non-wastewater runs, as these will go faster,
for (is.ww in c(FALSE, TRUE)){
  # is.ww = TRUE # For running manually outside the loop
  
  ww.label = ""
  if (is.ww){ww.label = "_ww"}
  
  # Loop through regions
  # z = 7 # For running regions individually
  for (z in 1:length(start.i.vec)){ 
    start.i = start.i.vec[z]
    end.i = end.i.vec[z]
    run_label = sprintf("_%s_%s", start.i, end.i)

    successful.model.runs = data.frame(region = NA, forecast_date = NA, is_ww = NA,
                                       label = NA)
    flag.model.runs = data.frame(region = NA, forecast_date = NA, is_ww = NA,
                                 label = NA)
    error.model.runs = data.frame(region = NA, forecast_date = NA, is_ww = NA,
                                  label = NA, err.message = NA)
    
    # Loop through individual model runs within a region
    for (i in start.i:end.i){
      forecast_date_num = good.dates$forecast.date[i]
      forecast_date = as.Date(forecast_date_num)
      region = good.dates$region[i]
      label = good.dates$label[i]
      
      hosp_data_eval = hosp_data_eval_all[hosp_data_eval_all$region == region, ]
      hosp_data_eval = hosp_data_eval[hosp_data_eval$NumDate > forecast_date_num - calibration_time - 1
                                      & hosp_data_eval$NumDate < forecast_date_num + forecast_horizon, ]
      write.csv(hosp_data_eval, file = sprintf("data/eval_data/hosp_data_eval_%s_%s.csv", region, forecast_date), row.names = FALSE)
      # Had to add the -1 to give enough calibration time BEFORE the forecast date.
      
      hosp_data = hosp_data_eval # First use the eval data as template
      hosp_data = hosp_data[hosp_data$NumDate < forecast_date_num, ] # Drop forecast date and following to prevent them from being used in predictions
      hosp_data$pop_size = pop.df$pop_size[pop.df$region == region]
      hosp_data$date = as.Date(hosp_data$NumDate) # Date column was in string format, so used the NumDate column instead.
      
      hosp_data_preprocessed = wwinference::preprocess_count_data(
        hosp_data, count_col_name = "daily_hosp_admits",
        pop_size_col_name = "pop_size"
      )
      hosp_data_preprocessed = hosp_data_preprocessed[ , names(hosp_data_preprocessed) %in% c('count', 'total_pop', 'date')]

      # Restrict ww data set to the selected time period
      ww_final = ww_data[ww_data$NumDate > forecast_date_num - calibration_time - 1
                         & ww_data$NumDate < forecast_date_num, ]
      ww_final = ww_final[!is.na(ww_final$region), ] # Above subsetting can generate spurious NA's that need to be removed, due to some odd NA's for region
      ww_final = ww_final[ww_final$region == region, ]
      ww_final$lab_wwtp_unique_id_link = ww_final$lab_wwtp_unique_id # OUR Identifier
      ww_final = ww_final[order(as.numeric(as.character(ww_final$lab_wwtp_unique_id))), ]
      lab.ids = unique(as.numeric(as.character(ww_final$lab_wwtp_unique_id)))
      for (k in 1:length(lab.ids)){
        # If you do not use link for identification, something can get recoded, and then get recoded again at a later step!
        ww_final$lab_wwtp_unique_id[ww_final$lab_wwtp_unique_id_link == lab.ids[k]] = k
      }
      ww_final$site = ww_final$lab_wwtp_unique_id
      ww_final$lab = ww_final$lab_wwtp_unique_id
      ww_final = ww_final[order(ww_final$lab), ]
  
      ww_data_preprocessed = wwinference::preprocess_ww_data(
        ww_final, conc_col_name = "pcr_target_avg_conc", lod_col_name = "LOQ")
      
      ww_data_to_fit = wwinference::indicate_ww_exclusions(
        ww_data_preprocessed,
        outlier_col_name = 'flag_as_ww_outlier',
        remove_outliers = TRUE
      )
      ww.columns = c('date', 'log_genome_copies_per_ml', 'site_pop', 'site', 'lab',
                     'lab_site_index', 'site_index', 'lab_site_name', 'log_lod', 'below_lod',
                     'flag_as_ww_outlier', 'exclude')
      keep.cols = names(ww_data_to_fit) %in% ww.columns
      ww_data_to_fit = ww_data_to_fit[ , keep.cols]
      
      # Watch for errors with tryCatch - seems to be working for now
      # https://stackoverflow.com/questions/12193779/how-to-use-the-trycatch-function
      outcome = tryCatch(
        #Try part
        {
          fit = wwinference::wwinference(
            ww_data = ww_data_to_fit,
            count_data = hosp_data_preprocessed,
            forecast_date = forecast_date,
            calibration_time = calibration_time,
            forecast_horizon = forecast_horizon,
            model_spec = get_model_spec(
              generation_interval = generation_interval,
              inf_to_count_delay = inf_to_hosp,
              infection_feedback_pmf = infection_feedback_pmf,
              include_ww = is.ww,
              params = params
            ),
            fit_opts = get_mcmc_options(),
            compiled_model = model
          )
          # Save fit object, to have maximum options
          save(fit, file = sprintf("data/fits/fit_%s_%s_%s.RData", region, forecast_date, is.ww))
          # Save draws object, as this is mostly what we'll be working with
          draws_df = get_draws(fit) #fit$draws_df
          # Saving as .rda to save space. Could also export as a .csv for greater compatibility
          save(draws_df, file = sprintf("data/draws/draws_%s_%s_%s.rda", region, forecast_date, is.ww))
          
          convergence_flag_df = wwinference::get_model_diagnostic_flags(fit)
          if (max(convergence_flag_df) == 0){
            successful.model.runs = rbind(successful.model.runs, c(region, forecast_date, is.ww, label))
          }else{
            flag.model.runs = rbind(flag.model.runs, c(region, forecast_date, is.ww, label))
          }
          list(0) # list(0, successful.model.runs, flag.model.runs)
        },
        error = function(cond){
          # Error Part
          message(cond)
          error.model.run = c(region, forecast_date, is.ww,
                              label, err.message = conditionMessage(cond))
          # This does NOT update the global object,
          # probably because it is happening within a function,
          # while the try block DOES because it is not within another function
          list(1, error.model.run) # This is returned
        },
        finally = {
          message(sprintf("\nRun: %s %s for forecast date: %s. Check console for errors", region, is.ww, forecast_date))
        })
      if (outcome[[1]] == 1){
        error.model.runs = rbind(error.model.runs, outcome[[2]])
      }
    }
  
    successful.model.runs = successful.model.runs[2:nrow(successful.model.runs), ] # Drop initialization NA's
    write.csv(successful.model.runs, file = sprintf('data/runs/3_successful_runs%s%s.csv', run_label, ww.label), row.names = FALSE)
    
    # Output list of model runs with convergence issues
    if (nrow(flag.model.runs > 1)){
      write.csv(flag.model.runs[2:nrow(flag.model.runs), ], file = sprintf("data/runs/3_flagged_runs%s%s.csv", run_label, ww.label), row.names = FALSE)
    }
    
    # Only create the error output if there are errors.
    if (nrow(error.model.runs > 1)){
      write.csv(error.model.runs[2:nrow(error.model.runs), ], file = sprintf('data/runs/3_error_runs%s%s.csv', run_label, ww.label), row.names = FALSE)
    }
  }  
}

