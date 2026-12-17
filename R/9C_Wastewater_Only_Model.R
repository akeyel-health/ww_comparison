# Supplement to "A comparison of two forecasting models for COVID-19
#                 hospitalizations using wastewater concentration data"

# Code Author: Alexander Keyel
# Goal is to add in wastewater-only model predictions sent by 
# Dustin Hill on 4/10/2026

# Created 2026-04-21
# Updated on 2026-12-07 to correct for the accidental drop of the Capital

library(scoringRules)

# Read in new data from Dustin
ww.only = read.csv("data/ww only regional forecasts for evaluation_gaussian_2026-12-04.csv")
ww.only = ww.only[!is.na(ww.only$hospital_incidence), ]
# Drop NA's, as these cause problems for scoring rules

##### Natural Scale Calculations #####

# Calculate CRPS scores for new data from Dustin
ww.only$CRPS = crps(y = ww.only$hospital_incidence, family = 'normal', mean = ww.only$fit, sd = ww.only$se.fit)

# Read in combined data set
data.wide.ns = read.csv("data/outputs/00_CombinedData_Wide_for_comparison_natural_scale.csv")

# Merge with combined data set
ww.only$region_date = sprintf("%s_%s", ww.only$region, as.numeric(as.Date(ww.only$forecast_week_start)))
# Keep only hospital incidence, CRPS, and region_date columns
data.wide.ns2 = merge(data.wide.ns, ww.only[ , c('hospital_incidence','CRPS','region_date')], by = 'region_date', all.x = TRUE)

# Confirm no loss of data from data.wide.ns2
nrow(data.wide.ns2) # 713 -> 713, but there are NA's. Was the WW-only only for the updated subset?

data.wide.ns3 = data.wide.ns2[!is.na(data.wide.ns2$CRPS), ]
nrow(data.wide.ns3) # 713 -> 701 # Losing 12 that we had data on for the other forecasts
# Are the dates relevant?
View(data.wide.ns2) # sorted by CRPS, visually looked at dates for NA records, all were befor 9/2022.

# Check that observations were correctly aligned
data.wide.ns3$diff = data.wide.ns3$cdc_noww_obs - data.wide.ns3$hospital_incidence
max(data.wide.ns3$diff, na.rm = TRUE) # 0, forecasts are correctly aligned!

# Rename added columns for clarity & drop redundant columns
data.wide.ns3$hospital_incidence = NULL
data.wide.ns3$diff = NULL
colnames(data.wide.ns3)[ncol(data.wide.ns3)] = "syr_ww_only_crps"

# Write to an output file
write.csv(data.wide.ns3, file = "data/outputs/00_CombinedData_Wide_for_comparison_natural_scale_20261207_update.csv",
          row.names = FALSE)

##### Log Scale Calculations #####
# Clear out natural scale results
ww.only$CRPS = NULL
ww.only$CRPS2 = NULL

# Calculate log-scale CRPS using simulation to get the prediction interval
# Taking a log of the SD (SE) was creating too wide of a prediction interval combined with a log-transformed mean.
# Simulate outcomes, then log-transform the simulated predictions
# Problem with log-transforming the fit and the SD is that the predictions then follow the log-normal distribution, and may have some very large values.
n.draws = 1000
set.seed(20260423)
full.sample = rnorm(nrow(ww.only) * n.draws, mean = ww.only$fit, sd = ww.only$se.fit)
full.mat = matrix(full.sample, ncol = n.draws)
# Getting predictions <0. The normal distribution doesn't understand that incidence is truncated at 0.
# Truncating the predictions to limit the outcomes to possible outcomes.
# Also, this raises a problem for the log-transformation - if incidence is 0, then the log transform will fail.
# Using 0.1 as an arbitrary replacement for any 0 incidence predictions, to prevent the log-transformation from failing.
# This was not added to all values, it was just assumed to be a problem with the 0 measurements.
# 0.206 is lowest observed incidence. So use 0.1 as an arbitrary replacement minimum prediction
min(ww.only$hospital_incidence, na.rm = TRUE) 

# Replace 0 and negative values with a semi-arbitrary lower limit (half of minimum observed value)
full.mat[full.mat < 0.1] = 0.1
ln.full.mat = log(full.mat)
ww.only$ln_incidence = log(ww.only$hospital_incidence)

# Use scoringRules to calculate CRPS scores
ww.only$CRPS = crps_sample(y = ww.only$ln_incidence, dat = ln.full.mat)
mean(ww.only$CRPS) # 0.18

#nrow(ww.only) # 1569

# Read in combined data set
data.wide.ln = read.csv("data/outputs/00_CombinedData_Wide_for_comparison_ln_scale.csv")
nrow(data.wide.ln) # 713 

# Keep only ln hospital incidence, CRPS, and region_date columns
data.wide.ln2 = merge(data.wide.ln, ww.only[ , c(12, 13, 14)], by = 'region_date', all.x = TRUE)
# 713

# Confirm no loss of data from data.wide.ln2
nrow(data.wide.ln2) # 713 -> 713, but there are NA's. Was the WW-only only for the updated subset?

data.wide.ln3 = data.wide.ln2[!is.na(data.wide.ln2$CRPS), ]
nrow(data.wide.ln3) # 713 -> 701 # Expected based on above

# Check that observations were correctly aligned
data.wide.ln3$diff = data.wide.ln3$cdc_noww_obs - data.wide.ln3$ln_incidence
max(data.wide.ln3$diff, na.rm = TRUE)
# # 7.5 x 10^-15, looks like a rounding error to me - that is small enough I'm not worried about it.

# Rename added columns for clarity & drop redundant columns
data.wide.ln3$ln_incidence = NULL
data.wide.ln3$diff = NULL
colnames(data.wide.ln3)[ncol(data.wide.ln3)] = "syr_ww_only_crps"

# Write to an output file
write.csv(data.wide.ln3, file = "data/outputs/00_CombinedData_Wide_for_comparison_ln_scale_20261207_update.csv",
          row.names = FALSE)


###### CONVERT NATURAL SCALE RESULTS TO LONG FORMAT ######
combined.df.ns = data.frame(year = NA, trend = NA, region = NA, forecast_date = NA,
                          model = NA, has_ww = NA, CRPS = NA, obs = NA,
                          Month = NA, Month_Index = NA, SemiAnnual = NA,
                          SemiAnnual_Index = NA, Quarterly = NA, Quarterly_Index = NA,
                          Custom_Index = NA, Sinusoidal_Index = NA,
                          N_WWTPs = NA, WWTP_Pop_Served = NA,
                          hospitalization_variability_sd_12wk = NA, pop_size = NA)

# This could be done quicker with tidyr::pivot.longer, but I can't think about how to quickly get the syntax right
crps.fields = c("cdc_ww_crps", "cdc_noww_crps", "syr_crps", "syr_noww_crps", 'syr_ww_only_crps', 'null1_crps', 'null2_crps')
models = c("wwinference", "wwinference", "glmm", "glmm", 'glmm_ww_only', 'null1', 'null2')
ww.vec = c(TRUE, FALSE, TRUE, FALSE, TRUE, FALSE, FALSE)
for (i in 1:nrow(data.wide.ns3)){
  
  for (j in 1:length(crps.fields)){
    # Just arbitrarily chosing one of the 'observations' for this. Ultimately they should all be the same. (see check above!)
    this.row = c(data.wide.ns3$year[i], data.wide.ns3$trend[i], data.wide.ns3$region[i],
                 data.wide.ns3$forecast_date[i], models[j], ww.vec[j], data.wide.ns3[[crps.fields[j]]][i],
                 data.wide.ns3$cdc_ww_obs[i],
                 data.wide.ns3$Month[i], data.wide.ns3$Month_Index[i],
                 data.wide.ns3$SemiAnnual[i], data.wide.ns3$SemiAnnual_Index[i],
                 data.wide.ns3$Quarterly[i], data.wide.ns3$Quarterly_Index[i],
                 data.wide.ns3$Custom[i], data.wide.ns3$Sinusoidal_Index[i],
                 data.wide.ns3$N_WWTPs[i], data.wide.ns3$pop.served[i],
                 data.wide.ns3$sd_12[i], data.wide.ns3$pop_size[i])
    combined.df.ns = rbind(combined.df.ns, this.row)
    
  }
}
combined.df.ns = combined.df.ns[2:nrow(combined.df.ns), ] # Drop initialization row
write.csv(combined.df.ns, "data/outputs/00_CombinedData_Long_for_analysis_natural_scale_20261207_update.csv", row.names = FALSE) # 00 is for co-top-billing.


####### CONVERT LOG SCALE RESULTS TO LONG FORM ##########
combined.df.ln = data.frame(year = NA, trend = NA, region = NA, forecast_date = NA,
                            model = NA, has_ww = NA, CRPS = NA, obs = NA,
                            Month = NA, Month_Index = NA, SemiAnnual = NA,
                            SemiAnnual_Index = NA, Quarterly = NA, Quarterly_Index = NA,
                            Custom_Index = NA, Sinusoidal_Index = NA,
                            N_WWTPs = NA, WWTP_Pop_Served = NA,
                            hospitalization_variability_sd_12wk = NA, pop_size = NA)

# This could be done quicker with tidyr::pivot.longer, but I can't think about how to quickly get the syntax right
crps.fields = c("cdc_ww_crps", "cdc_noww_crps", "syr_crps", "syr_noww_crps", 'syr_ww_only_crps', 'null1_crps', 'null2_crps')
models = c("wwinference", "wwinference", "glmm", "glmm", 'glmm_ww_only', 'null1', 'null2')
ww.vec = c(TRUE, FALSE, TRUE, FALSE, TRUE, FALSE, FALSE)
for (i in 1:nrow(data.wide.ln3)){
  
  for (j in 1:length(crps.fields)){
    # Just arbitrarily chosing one of the 'observations' for this. Ultimately they should all be the same. (see check above!)
    this.row = c(data.wide.ln3$year[i], data.wide.ln3$trend[i], data.wide.ln3$region[i],
                 data.wide.ln3$forecast_date[i], models[j], ww.vec[j], data.wide.ln3[[crps.fields[j]]][i],
                 data.wide.ln3$cdc_ww_obs[i],
                 data.wide.ln3$Month[i], data.wide.ln3$Month_Index[i],
                 data.wide.ln3$SemiAnnual[i], data.wide.ln3$SemiAnnual_Index[i],
                 data.wide.ln3$Quarterly[i], data.wide.ln3$Quarterly_Index[i],
                 data.wide.ln3$Custom[i], data.wide.ln3$Sinusoidal_Index[i],
                 data.wide.ln3$N_WWTPs[i], data.wide.ln3$pop.served[i],
                 data.wide.ln3$sd_12[i], data.wide.ln3$pop_size[i])
    combined.df.ln = rbind(combined.df.ln, this.row)
    
  }
}
combined.df.ln = combined.df.ln[2:nrow(combined.df.ln), ] # Drop initialization row
write.csv(combined.df.ln, "data/outputs/00_CombinedData_Long_for_analysis_ln_scale_20261207_update.csv", row.names = FALSE) # 00 is for co-top-billing.

