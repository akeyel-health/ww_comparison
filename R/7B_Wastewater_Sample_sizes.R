# Supplement to: "A comparison of two forecasting models for COVID-19
#                 hospitalizations using wastewater concentration data"

# Code written by Alexander Keyel <alexander.keyel@health.ny.gov>

# Modify 4_RunRegressionModel_package.R to get wastewater sample sizes without
# re-running the actual forecasting part of the loop

# R Version 4.5.1
# RStudio 2025.05.1+513 "Mariposa Orchid" 

ww_data = read.csv("data/inputs/ww.data_2024-04-24_loq.csv")

# Swap out the dates identified by criteria to the dates used in the final analysis
#good.dates = read.csv("data/eval_dates/ValidEvaluationDates.csv")
get.dates = read.csv("data/outputs/00_CombinedData_Wide_for_comparison_natural_scale.csv")

ww_data$date = as.Date(ww_data$date)
ww_data$NumDate = as.numeric(ww_data$date)

# Check for Duplicate WW entries (dropping duplicates for now - but <5% of the NY data set)
ww_data$lab_wwtp_unique_id = as.numeric(as.factor(ww_data$sw_id))
dup.check = max(duplicated(ww_data[ ,c('NumDate', 'lab_wwtp_unique_id')]))
if (dup.check > 0){
  n.dups = sum(duplicated(ww_data[ ,c('NumDate', 'lab_wwtp_unique_id')])) # 2 duplicates for Long Island set
  ww_data = ww_data[!duplicated(ww_data[ ,c('NumDate', 'lab_wwtp_unique_id')]), ] # 2088 for Long Island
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

# Lot of NA values in the data set where LOQ < 5. I think the CDC model censors <LOQ values?
ww_data$pcr_target_avg_conc[is.na(ww_data$pcr_target_avg_conc)] = (0.5 * ww_data$LOQ[is.na(ww_data$pcr_target_avg_conc)])
# Changed to use 0.5 * LOD, which is what is used by NWSS



# Set up parameters for model fitting
calibration_time = 90
forecast_horizon = 28


ww.info.df = data.frame(region = NA, forecast_date = NA, N_WWTP = NA, N_WW_Samples = NA,
                        q5 = NA, q25 = NA, q50 = NA, q75 = NA, q95 = NA)

# Loop through individual model runs within a region
for (i in 1:nrow(get.dates)){
  forecast_date_num = get.dates$forecast_date[i]
  forecast_date = as.Date(forecast_date_num)
  region = get.dates$region[i]

  # Restrict ww data set to the selected time period
  ww_final = ww_data[ww_data$NumDate > forecast_date_num - calibration_time - 1
                     & ww_data$NumDate < forecast_date_num, ]
  ww_final = ww_final[!is.na(ww_final$region), ] # Above subsetting can generate spurious NA's that need to be removed, due to some odd NA's for region
  ww_final = ww_final[ww_final$region == region, ]
  ww_final$lab_wwtp_unique_id_link = ww_final$lab_wwtp_unique_id # OUR Identifier
  ww_final = ww_final[order(as.numeric(as.character(ww_final$lab_wwtp_unique_id))), ]
  ww_final = ww_final[order(ww_final$lab), ]

  # CALCULATE n.wwtp and n.samples
  n.wwtp = length(unique(ww_final$lab_wwtp_unique_id))
  n.samples = nrow(ww_final)
  
  # Get distribution among WWTP through median and quantiles from the table
  wwtp.distribution = table(ww_final$lab_wwtp_unique_id)
  quantiles = quantile(wwtp.distribution, c(0.05, 0.25, 0.5, 0.75, 0.95))
  
  new.row = c(region, forecast_date, n.wwtp, n.samples, quantiles)
  ww.info.df = rbind(ww.info.df, new.row)  

}  

ww.info.df = ww.info.df[2:nrow(ww.info.df), ]
ww.info.df$N_WW_Samples = as.numeric(ww.info.df$N_WW_Samples)
ww.info.df$N_WWTP = as.numeric(ww.info.df$N_WWTP)
ww.info.df$q50 = as.numeric(ww.info.df$q50)
write.csv(ww.info.df, file = "diagnostics/ww_samples_per_forecast_date_shared_dates.csv", row.names = FALSE)

