# Supplement to: "A comparison of two forecasting models for COVID-19
#                 hospitalizations using wastewater concentration data"

# Code Author: Alexander Keyel <alexander.keyel@health.ny.gov>

# Compare performance of different wastewater forecasting models on a natural log scale
# This version compares log-transformed outcomes and compares them to log-transformed observations

library(scoringRules)

###### Read in CDC CFA model with joined variables ######
cdc.cfa = read.csv("data/outputs/5_CDC_CFA_incidence_CRPS_with_natural_and_log_scale_results_final.csv")
cdc.cfa$Date = as.Date(cdc.cfa$forecast_date)
cdc.cfa2 = cdc.cfa[cdc.cfa$scale == "log", ]
cdc.full = cdc.cfa2[cdc.cfa2$is_ww == TRUE, ] 
nrow(cdc.full) # 732
cdc.hosp = cdc.cfa2[cdc.cfa2$is_ww == FALSE, ]
nrow(cdc.hosp) # 769

###### Read in CRPS Scores from Syracuse group's model ######
# Full forecast
full.df = read.csv("data/outputs/regional forecasts for evaluation_gaussian_2024-11-06.csv")
nrow(full.df) # 1746
# Hospital-only forecast
#hosp.df = read.csv("data/outputs/hosp model_regional forecasts for evaluation_gaussian_2024-11-06.csv")
hosp.df = read.csv("data/outputs/full model minus wastewater_regional forecasts for evaluation_gaussian_2025-02-28.csv")
nrow(hosp.df) # 1746

# Remove missing hospitalization values for 6/29
# These are missing because they go beyond the end of the data set.
full.df = full.df[!is.na(full.df$hospital_incidence), ]
hosp.df = hosp.df[!is.na(hosp.df$hospital_incidence), ]
nrow(full.df) # 1736
nrow(hosp.df) # 1736

# This was leading to inflated prediction intervals, not sure why, but just the
# se was used for this model.
# Add sd 
#n = 24 # Number of weeks used to train the model
# Gaussian distribution, so this should work
#full.df$sd  = full.df$se.fit * sqrt(n)
#hosp.df$sd = hosp.df$se.fit * sqrt(n)

# Simulate outcomes, then log-transform the simulated predictions
# Problem with log-transforming the fit and the SD is that the predictions then follow the log-normal distribution, and may have some very large values.
n.draws = 1000
set.seed(20241030)
full.sample = rnorm(nrow(full.df) * n.draws, mean = full.df$fit, sd = full.df$se.fit)
full.mat = matrix(full.sample, ncol = n.draws)
# Getting predictions <0. The normal distribution doesn't understand that incidence is truncated at 0.
# Truncating the predictions to limit the outcomes to possible outcomes.
# Also, this raises a problem for the log-transformation - if incidence is 0, then the log transform will fail.
# Using 0.1 as an arbitrary replacement for any 0 incidence predictions, to prevent the log-transformation from failing.
# This was not added to all values, it was just assumed to be a problem with the 0 measurements.
# 0.206 is lowest observed incidence. So use 0.1 as an arbitrary replacement minimum prediction
min(full.df$hospital_incidence, na.rm = TRUE) 

# Replace 0 and negative values with a semi-arbitrary lower limit (half of minimum observed value)
full.mat[full.mat < 0.1] = 0.1
ln.full.mat = log(full.mat)
full.df$ln_incidence = log(full.df$hospital_incidence)

hosp.sample = rnorm(nrow(hosp.df) * n.draws, mean = hosp.df$fit, sd = hosp.df$se.fit)
hosp.mat = matrix(hosp.sample, ncol = n.draws)
hosp.mat[hosp.mat < 0.1] = 0.1
ln.hosp.mat = log(hosp.mat)
hosp.df$ln_incidence = log(hosp.df$hospital_incidence)

# Use scoringRules to calculate CRPS scores
full.df$CRPS = crps_sample(y = full.df$ln_incidence, dat = ln.full.mat)
mean(full.df$CRPS) # 0.15
hosp.df$CRPS = crps_sample(y = hosp.df$ln_incidence, dat = ln.hosp.mat)

# Check sensitivity to SE
# I expected SD to be better, but SE was a better input to the CRPS function.
# This block explores whether changing the value of SE gives improved outcomes,
# and was run manually, hence using the if statement to exclude it from normal analysis.
if (FALSE){
  full.sample.test = rnorm(nrow(full.df) * n.draws, mean = full.df$fit, sd = full.df$se.fit * 0.5)
  full.df.test = full.df
  full.mat.test = matrix(full.sample.test, ncol = n.draws)
  # Replace 0 and negative values with a semi-arbitrary lower limit (half of minimum observed value)
  full.mat.test[full.mat.test < 0.1] = 0.1
  ln.full.mat.test = log(full.mat.test)
  full.df.test$ln_incidence = log(full.df.test$hospital_incidence)
  full.df.test$CRPS = crps_sample(y = full.df.test$ln_incidence, dat = ln.full.mat.test)
  mean(full.df.test$CRPS) # for se.fit * 0.8: 0.146 - narrowing the interval further leads to a better score.
  # Still better with 0.5: 0.145
  # Worse at 0.2: 0.161
  # Worse at 0.4: 0.148
  # Worse at 1.2: 0.160
  
  # I don't think these are big enough differences to change the results, and it runs the risk of 'tuning'
  # the CRPS score. I think sticking with the se of the fit makes the most sense.
}


# forecast_week_start is the start of the forecast week, and is the earliest a forecast could likley be made using data from the prior week.
full.df$region_date = sprintf("%s_%s", full.df$region, as.numeric(as.Date(full.df$forecast_week_start))) 
hosp.df$region_date = sprintf("%s_%s", hosp.df$region, as.numeric(as.Date(hosp.df$forecast_week_start)))

##### Combine wwinference and glmm models into a single data frame ######
combined.df = cdc.full[,c("region", "forecast_date", "week1_CRPS", "week1_obs")]
nrow(combined.df) # 732
names(combined.df) = c("region", "forecast_date", "cdc_ww_crps", "cdc_ww_obs")
combined.df$region_date = sprintf("%s_%s", combined.df$region, combined.df$forecast_date)
cdc.hosp2 = cdc.hosp[ ,c("region","forecast_date","week1_CRPS", "week1_obs")]
cdc.hosp2$region_date = sprintf("%s_%s",cdc.hosp2$region, cdc.hosp2$forecast_date)
nrow(cdc.hosp2) #769
combined.df = merge(combined.df, cdc.hosp2[ , c("region_date", "week1_CRPS", "week1_obs")],
                    by = 'region_date')
colnames(combined.df)[6:7] = c("cdc_noww_crps", "cdc_noww_obs")
nrow(combined.df) # 727

combined.df2= merge(combined.df, full.df[ , c("region_date", "CRPS", "ln_incidence")])
colnames(combined.df2)[8:9] = c("syr_crps", "syr_obs")
combined.df2 = merge(combined.df2, hosp.df[ , c('region_date', "CRPS", "ln_incidence")])
colnames(combined.df2)[10:11] = c("syr_noww_crps", "syr_noww_obs") # still 360 observations
nrow(combined.df2) # 713

combined.df2$obs_diff = combined.df2$cdc_noww_obs - combined.df2$syr_noww_obs
combined.df2$obs_diff = round(combined.df2$obs_diff, 5) # Check if same to 5 decimal points - originally there were discrepancies at 15 or 16 decimal places due to rounding.
if (max(combined.df2$obs_diff) > 0) stop("Observations must match")

##### Include trend labels #####
eval.dates = read.csv("data/eval_dates/ValidEvaluationDates.csv")
colnames(eval.dates)[1] = "forecast_date" # Change from . to _ for consistency's sake
combined.df2 = merge(combined.df2, eval.dates, by = c('region', 'forecast_date'),
                     all.x = TRUE)
colnames(combined.df2)[ncol(combined.df2)] = "trend" # More intuitive than 'label'

# Use year as surrogate for dominant variant
combined.df2$forecast_date_df = as.Date(combined.df2$forecast_date)
combined.df2$year = substr(combined.df2$forecast_date_df, 1,4)

##### Read in CRPS scores from Null model ######
null1 = read.csv("data/outputs/Null1_CRPS.csv")
null1 = null1[!is.na(null1$crps), ] # Drop forecasts where a CRPS score could not be calculated
null1$forecast_date_df = as.Date(null1$forecast_date)
null1$forecast_date = as.numeric(as.Date(null1$forecast_date))
null1 = null1[null1$scale == 'log', ]

# Merge in null model
combined.df3 = merge(combined.df2, null1[ , c('forecast_date', 'region', 'obs', 'crps')], by = c('region', 'forecast_date'))
colnames(combined.df3)[(ncol(combined.df3) - 1)] = "null1_obs"
colnames(combined.df3)[ncol(combined.df3)] = "null1_crps"
nrow(combined.df3) #713

# merge in the second null model
null2 = read.csv('data/outputs/Null2_CRPS.csv')
null2 = null2[!is.na(null2$crps), ] # Drop forecasts where a CRPS score could not be calculated
null2$forecast_date_df = as.Date(null2$forecast_date)
null2$forecast_date = as.numeric(as.Date(null2$forecast_date))
null2 = null2[null2$scale == 'log', ]

combined.df3 = merge(combined.df3, null2[ , c('forecast_date', 'region', 'obs', 'crps')], by = c('region', 'forecast_date'))
colnames(combined.df3)[(ncol(combined.df3) - 1)] = "null2_obs"
colnames(combined.df3)[ncol(combined.df3)] = "null2_crps"
nrow(combined.df3) # 713

##### Add additional explanatory variables to understand when predictions are stronger #####
week.add = read.csv("data/outputs/week_lookup_2024-08-02_with_derived_variables.csv")
colnames(week.add)[1] = "forecast_date"

wwtp.count = read.csv("data/outputs/wwtp_count_by_region_week.csv")
incidence.variability = read.csv("data/outputs/hospitalization_incidence_sd.csv")

combined.df3 = merge(combined.df3, week.add, by = "forecast_date", all.x = TRUE)
combined.df3 = merge(combined.df3, wwtp.count, by = c("WeekIndex", "region"), all.x = TRUE)
combined.df3 = merge(combined.df3, incidence.variability, by = c("WeekIndex", "region"), all.x = TRUE)

# Add in regional populations
pop.df = read.csv("data/inputs/Population_by_Region.csv")
combined.df3 = merge(combined.df3, pop.df, by = "region", all.x = TRUE)
nrow(combined.df3) # 713

write.csv(combined.df3, "data/outputs/00_CombinedData_Wide_for_comparison_ln_scale.csv", row.names = FALSE) # 00 to give it top billing.


# What is sample size by region?
region.N = table(combined.df3$region)
region.N.df = data.frame(var = region.N)
colnames(region.N.df) = c("region", "N")
write.csv(region.N.df, file = "data/outputs/Sample_Size_by_Region_ln_scale.csv", row.names = FALSE)

#####  NEED TO REFORMAT FOR THIS - CAN THEN TEST MODEL, WW, REGION, YEAR, TREND #####
combined.df4 = data.frame(year = NA, trend = NA, region = NA, forecast_date = NA,
                          model = NA, has_ww = NA, CRPS = NA, obs = NA,
                          Month = NA, Month_Index = NA, SemiAnnual = NA,
                          SemiAnnual_Index = NA, Quarterly = NA, Quarterly_Index = NA,
                          Custom_Index = NA, Sinusoidal_Index = NA,
                          N_WWTPs = NA, WWTP_Pop_Served = NA,
                          hospitalization_variability_sd_12wk = NA, pop_size = NA)

# This could be done quicker with tidyr::pivot.longer, but I can't think about how to quickly get the syntax right
crps.fields = c("cdc_ww_crps", "cdc_noww_crps", "syr_crps", "syr_noww_crps", 'null1_crps', 'null2_crps')
models = c("wwinference", "wwinference", "glmm", "glmm", 'null1', 'null2')
ww.vec = c(TRUE, FALSE, TRUE, FALSE, FALSE, FALSE)
for (i in 1:nrow(combined.df3)){
  
  for (j in 1:length(crps.fields)){
    # Just arbitrarily chosing one of the 'observations' for this. Ultimately they should all be the same. (see check above!)
    this.row = c(combined.df3$year[i], combined.df3$trend[i], combined.df3$region[i],
                 combined.df3$forecast_date[i], models[j], ww.vec[j], combined.df3[[crps.fields[j]]][i],
                 combined.df3$cdc_ww_obs[i],
                 combined.df3$Month[i], combined.df3$Month_Index[i],
                 combined.df3$SemiAnnual[i], combined.df3$SemiAnnual_Index[i],
                 combined.df3$Quarterly[i], combined.df3$Quarterly_Index[i],
                 combined.df3$Custom[i], combined.df3$Sinusoidal_Index[i],
                 combined.df3$N_WWTPs[i], combined.df3$pop.served[i],
                 combined.df3$sd_12[i], combined.df3$pop_size[i])
    combined.df4 = rbind(combined.df4, this.row)
    
  }
}
combined.df4 = combined.df4[2:nrow(combined.df4), ] # Drop initialization row
write.csv(combined.df4, "data/outputs/00_CombinedData_Long_for_analysis_ln_scale.csv", row.names = FALSE) # 00 is for co-top-billing.

