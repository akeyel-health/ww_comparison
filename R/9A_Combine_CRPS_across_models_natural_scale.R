# Supplement to: "A comparison of two forecasting models for COVID-19
#                 hospitalizations using wastewater concentration data"

# Code Author: Alexander Keyel <alexander.keyel@health.ny.gov>

# Compile different Wastewater Forecasting Approaches into a data set with
# CRPS scores calculated on the natural scale

library(scoringRules)

####### Read in CDC CFA model with joined variables #######
cdc.cfa = read.csv("data/outputs/5_CDC_CFA_incidence_CRPS_with_natural_and_log_scale_results_final.csv")
cdc.cfa$Date = as.Date(cdc.cfa$forecast_date)
cdc.cfa2 = cdc.cfa[cdc.cfa$scale == "natural", ]
cdc.full = cdc.cfa2[cdc.cfa2$is_ww == TRUE, ]  # 732
nrow(cdc.full)
cdc.hosp = cdc.cfa2[cdc.cfa2$is_ww == FALSE, ] # 769
nrow(cdc.hosp)

good.dates = read.csv("data/eval_dates/ValidEvaluationDates.csv")
nrow(good.dates)
# 775; so 6 lost for no-ww and 43 lost for ww version. 

nrow(good.dates) - nrow(cdc.full) # 43
nrow(good.dates) - nrow(cdc.hosp) # 6
# 43 failed runs from the models with wastewater and 6 from non-wastewater runs
# Could investigate these in the future as a future direction.
# This will lose 48 model runs from the comparison, as they are not the same forecast dates.

###### Read in CRPS Scores from Syracuse group's model ######
# Full forecast
full.df = read.csv("data/outputs/regional forecasts for evaluation_gaussian_2024-11-06.csv")
# Hospital-only forecast
#hosp.df = read.csv("data/outputs/hosp model_regional forecasts for evaluation_gaussian_2024-11-06.csv")
hosp.df = read.csv("data/outputs/full model minus wastewater_regional forecasts for evaluation_gaussian_2025-02-28.csv")
nrow(full.df)
nrow(hosp.df)
# 1746 predictions, but not spaced every 2 weeks like those above

# Remove missing hospitalization values for 6/29
# These are missing because they go beyond the end of the data set.
full.df = full.df[!is.na(full.df$hospital_incidence), ]
hosp.df = hosp.df[!is.na(hosp.df$hospital_incidence), ]
nrow(full.df)
nrow(hosp.df)
# 1736 for both data sets

# Add sd for CRPS calculation
# Empirically, converting the SE to a SD was giving too wide of prediction intervals.
# se is working better, so we are using that for the scoring.
#n = 24 
#full.df$sd  = full.df$se.fit * sqrt(n)
#hosp.df$sd = hosp.df$se.fit * sqrt(n)

# Use scoringRules to calculate CRPS scores
#full.df$CRPS = crps(y = full.df$hospital_incidence, family = 'normal', mean = full.df$fit, sd = full.df$sd)
#hosp.df$CRPS = crps(y = hosp.df$hospital_incidence, family = 'normal', mean = hosp.df$fit, sd = hosp.df$sd)
full.df$CRPS = crps(y = full.df$hospital_incidence, family = 'normal', mean = full.df$fit, sd = full.df$se.fit)
hosp.df$CRPS = crps(y = hosp.df$hospital_incidence, family = 'normal', mean = hosp.df$fit, sd = hosp.df$se.fit)
# The normal distribution will contain negative values in the tails - assuming this is infreqeunt enough not to bias the results.

# forecast_week_start is the start of the forecast week, and is the earliest a forecast could likely be made using data from the prior week.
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

combined.df2= merge(combined.df, full.df[ , c("region_date", "CRPS", "hospital_incidence")])
nrow(combined.df2) # 713
colnames(combined.df2)[8:9] = c("syr_crps", "syr_obs")
combined.df2 = merge(combined.df2, hosp.df[ , c('region_date', "CRPS", "hospital_incidence")])
colnames(combined.df2)[10:11] = c("syr_noww_crps", "syr_noww_obs")
nrow(combined.df2) # still 713 observations

# Lost 14 more runs. I think these were runs that had insufficient wastewater data for the GLMM model
# but still fit within the criteria for the wwinference model.

# Check that the observed values are the same for both models
combined.df2$obs_diff = combined.df2$cdc_noww_obs - combined.df2$syr_noww_obs
if (max(combined.df2$obs_diff) > 0){
  stop("Need to use the same observations for both models!")
}


###### ADD TREND LABELS (for increasing/decreasing and confidence in that trend) #####
eval.dates = read.csv("data/eval_dates/ValidEvaluationDates.csv")
colnames(eval.dates)[1] = "forecast_date" # Change from . to _ for consistency's sake
combined.df2 = merge(combined.df2, eval.dates, by = c('region', 'forecast_date'),
                     all.x = TRUE)
colnames(combined.df2)[ncol(combined.df2)] = "trend" # More intuitive than 'label'
nrow(combined.df2[is.na(combined.df2$trend), ]) # Check that everything was assigned a trend label, 0

# Use year as surrogate for dominant variant
combined.df2$forecast_date_df = as.Date(combined.df2$forecast_date)
combined.df2$year = substr(combined.df2$forecast_date_df, 1,4)

###### Read in CRPS scores from Null models ######
null1 = read.csv("data/outputs/Null1_CRPS.csv")
null1 = null1[!is.na(null1$crps), ] # Drop forecasts where a CRPS score could not be calculated
null1$forecast_date_df = as.Date(null1$forecast_date)
null1$forecast_date = as.numeric(as.Date(null1$forecast_date))
null1 = null1[null1$scale == 'natural', ]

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
null2 = null2[null2$scale == 'natural', ]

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

write.csv(combined.df3, "data/outputs/00_CombinedData_Wide_for_comparison_natural_scale.csv", row.names = FALSE) # 00 to give it top billing.


# What is sample size by region?
region.N = table(combined.df3$region)
region.N.df = data.frame(var = region.N)
colnames(region.N.df) = c("region", "N")
write.csv(region.N.df, file = "data/outputs/Sample_Size_by_Region.csv", row.names = FALSE)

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
write.csv(combined.df4, "data/outputs/00_CombinedData_Long_for_analysis_natural_scale.csv", row.names = FALSE) # 00 is for co-top-billing.

