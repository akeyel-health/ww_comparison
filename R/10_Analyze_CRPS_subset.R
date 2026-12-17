# Supplement to: "A comparison of two forecasting models for COVID-19
#                 hospitalizations using wastewater concentration data"

# Code Author: Alexander Keyel <alexander.keyel@health.ny.gov>


library(MASS) # used for histograms
library(dplyr) # For summary

# Scope:
# 1) Subset data sets to September 2022 - April 2024
# 2) Analyze data sets on natural log and natural scales


####### Subset Data Sets #######
scales = c("ln", "natural")
# Simple comparision of models and wastewater contribution
for (scale in scales){
  
  data.wide = read.csv(sprintf("data/outputs/00_CombinedData_Wide_for_comparison_%s_scale_20261207_update.csv", scale))
  data.long = read.csv(sprintf("data/outputs/00_CombinedData_Long_for_analysis_%s_scale_20261207_update.csv", scale))
  
  data.wide$keep = 0
  data.wide$keep[data.wide$Year > 2022] = 1
  data.wide$keep[data.wide$Year == 2022 & data.wide$Month >= 9] = 1
  data.wide.subset = data.wide[data.wide$keep == 1, ]
  data.wide.subset$keep = NULL
  write.csv(data.wide.subset, row.names = FALSE, file = 
              sprintf("data/outputs/00_CombinedData_Wide_for_comparison_%s_scale_Sep2022_Apr2024_v2.csv", scale))

  data.long$keep = 0
  data.long$keep[data.long$year > 2022] = 1
  data.long$keep[data.long$year == 2022 & data.long$Month >= 9] = 1
  data.long.subset = data.long[data.long$keep == 1, ]
  data.long.subset$keep = NULL
  write.csv(data.long.subset, row.names = FALSE, file = 
              sprintf("data/outputs/00_CombinedData_Long_for_anaylsis_%s_scale_Sep2022_Apr2024_v2.csv", scale))
}  

##### CHECK SAMPLE SIZE FOR SUBSET ######
# ww.info.df is created in 7B_Wastewater_Sample_sizes.R
ww.info.df = read.csv("diagnostics/ww_samples_per_forecast_date_shared_dates.csv")

# Use ln scale, but should be same evaluation dates as natural scale 
data.wide = read.csv("data/outputs/00_CombinedData_Wide_for_comparison_ln_scale_Sep2022_Apr2024_v2.csv")
keep.dates = unique(data.wide$forecast_date)

# Subset ww.info.df to just dates in shared range (not sure this was done in the original.
# It may just have been based on the wwinference dates)
ww.info.df2 = ww.info.df[ww.info.df$forecast_date %in% keep.dates, ] # 713 -> 405 for sample size
write.csv(ww.info.df2, file = "diagnostics/ww_samples_per_forecast_date_shared_dates_Sep2022_Apr2024.csv",
          row.names = FALSE)

tiff(filename = "results/SampleSizeHistograms_Sep2022_Apr2024_Dec.tif", height = 2400, width = 1200, res = c(300),
     compression = c('lzw'))
par(mfrow = c(3,1))
hist(ww.info.df2$N_WWTP, main = "",
     breaks = seq(1,40,1),
     xlab = "Number of Wastewater Treatment Plants\nContributing to the Forecast")
text(-6.5, 90, "a.", xpd = NA)

hist(ww.info.df2$N_WW_Samples, main = "",
     breaks = seq(1,650, 10),
     xlab = "Number of Wastewater Samples\nContributing to the Forecast")
text(-125, 45, "b.", xpd = NA)


hist(ww.info.df2$q50, main = "",
     breaks = seq(0,40,5),
     xlab = "Median Number of Wastewater Samples\nper Wastewater Treatment Plant per Forecast")
text(-7.8, 325, "c.", xpd = NA)

dev.off()



###### Make a custom function to compare two models and update an input data frame ######
paired.t.update = function(model1, model2, data.wide, paired.t.df){
  m1.vs.m2 = t.test(data.wide[[model1]], data.wide[[model2]],
                      alternative = c('two.sided'), paired = TRUE, var.equal = FALSE)
  update.row = c(model1, model2, m1.vs.m2$estimate,
                 m1.vs.m2$statistic, m1.vs.m2$parameter, m1.vs.m2$p.value)
  paired.t.df = rbind(paired.t.df, update.row)
  
  return(paired.t.df)
}

###### Paired t-test Comparison ###### 

scales = c("ln", "natural")
# Simple comparision of models and wastewater contribution
for (scale in scales){
  
  data.wide = read.csv(sprintf("data/outputs/00_CombinedData_Wide_for_comparison_%s_scale_Sep2022_Apr2024_v2.csv", scale))
  # Wide data for natural scale was renamed to have 23 instead of 21 to make file name consistent.
  data.long = read.csv(sprintf("data/outputs/00_CombinedData_Long_for_anaylsis_%s_scale_Sep2022_Apr2024_v2.csv", scale))

  # Approach 1: Paired T-tests
  paired.t.df = data.frame(model1 = NA, model2 = NA, difference = NA,
                           statistics = NA, df = NA, p = NA)
  paired.t.df = paired.t.update("cdc_noww_crps", "cdc_ww_crps", data.wide, paired.t.df)
  paired.t.df = paired.t.update("syr_noww_crps", "syr_crps", data.wide, paired.t.df)
  paired.t.df = paired.t.update("syr_noww_crps", "cdc_noww_crps", data.wide, paired.t.df)
  paired.t.df = paired.t.update("syr_crps", "cdc_ww_crps", data.wide, paired.t.df)
  paired.t.df = paired.t.update("syr_noww_crps", "syr_ww_only_crps", data.wide, paired.t.df)
  paired.t.df = paired.t.update("syr_noww_crps", "null1_crps", data.wide, paired.t.df)
  paired.t.df = paired.t.update("syr_noww_crps", "null2_crps", data.wide, paired.t.df)

  # Update to compare all sets of models
  paired.t.df = paired.t.update("syr_crps", "syr_ww_only_crps", data.wide, paired.t.df)
  paired.t.df = paired.t.update("syr_crps", "null1_crps", data.wide, paired.t.df)
  paired.t.df = paired.t.update("syr_crps", "null2_crps", data.wide, paired.t.df)
  
  paired.t.df = paired.t.update("cdc_noww_crps", "syr_ww_only_crps", data.wide, paired.t.df)
  paired.t.df = paired.t.update("cdc_noww_crps", "null1_crps", data.wide, paired.t.df)
  paired.t.df = paired.t.update("cdc_noww_crps", "null2_crps", data.wide, paired.t.df)
  
  paired.t.df = paired.t.update("cdc_ww_crps", "syr_ww_only_crps", data.wide, paired.t.df)
  paired.t.df = paired.t.update("cdc_ww_crps", "null1_crps", data.wide, paired.t.df)
  paired.t.df = paired.t.update("cdc_ww_crps", "null2_crps", data.wide, paired.t.df)
  
  paired.t.df = paired.t.update("syr_ww_only_crps", "null1_crps", data.wide, paired.t.df)
  paired.t.df = paired.t.update("syr_ww_only_crps", "null2_crps", data.wide, paired.t.df)
  
  
  paired.t.df = paired.t.df[2:nrow(paired.t.df), ] 
  write.csv(paired.t.df, file = sprintf('results/Paired_t_comparison_%s_Sep2022_Apr2024.csv', scale), row.names = FALSE)

}

###### TEST FOR DIFFERENCES BY REGION ######
# Read in natural scale long-format data
data.long.ns = read.csv("data/outputs/00_CombinedData_Long_for_anaylsis_natural_scale_Sep2022_Apr2024_v2.csv")

# Drop null models and ww_only model
subset.ns = data.long.ns[data.long.ns$model %in% c('wwinference', 'glmm'), ]

region_summary = subset.ns %>%
  group_by(region) %>%
  summarise(mean_CRPS = mean(CRPS, na.rm = TRUE))

# Get region with minimum value for reference purposes
min.region = region_summary$region[grep(min(region_summary$mean_CRPS), region_summary$mean_CRPS)]
min.region # New York City

subset.ns$region = as.factor(subset.ns$region)
subset.ns$region = relevel(subset.ns$region, ref = min.region)

stat.result.ns = glm(CRPS ~ has_ww + model*region, data = subset.ns)
summary(stat.result.ns)
ns.out = summary(stat.result.ns)
write.csv(ns.out$coefficients, row.names = TRUE, file = "results/TableS2_NaturalScaleRegionRegressionResults.csv")
# Note: NOT RECOVERING SIG. DIFFERENCE, BECAUSE NOT INCLUDING PAIRED NATURE OF DATA SET.
# But comparison across regions, and REGIONS are not paired, just forecasts. So I think this is OK and simpler.
# Could calculate difference between model forecasts, and then run the stats on THAT.
# but I think keeping with the simpler stats is easier

# Read in data on natural-log scale
data.long.ln = read.csv("data/outputs/00_CombinedData_Long_for_anaylsis_ln_scale_Sep2022_Apr2024_v2.csv")
# Drop null models and ww_only model
subset.ln = data.long.ln[data.long.ln$model %in% c('wwinference', 'glmm'), ]

region_summary = subset.ln %>%
  group_by(region) %>%
  summarise(mean_CRPS = mean(CRPS, na.rm = TRUE))

# Get region with minimum value for reference purposes
min.region = region_summary$region[grep(min(region_summary$mean_CRPS), region_summary$mean_CRPS)]
min.region # Finger Lakes

subset.ln$region = as.factor(subset.ln$region)
subset.ln$region = relevel(subset.ln$region, ref = min.region)

stat.result.ln = glm(CRPS ~ has_ww + model*region, data = subset.ln)
summary(stat.result.ln)
ln.out = summary(stat.result.ln)
write.csv(ln.out$coefficients, row.names = TRUE, file = "results/TableS3_LogScaleRegionRegressionResults.csv")


# Create Forecast Data Objects to include as supplement to meet EpiForge recommendations
# Natural Scale
data.long.ns = read.csv("data/outputs/00_CombinedData_Long_for_anaylsis_natural_scale_Sep2022_Apr2024_v2.csv")
data.long.ns.out = data.long.ns[ , c('year', 'region', 'forecast_date', 'model', 'has_ww',
                                     'CRPS', 'obs', 'N_WWTPs', 'WWTP_Pop_Served', 'pop_size')]
data.long.ns.out$forecast_date = as.Date(data.long.ns.out$forecast_date)
write.csv(data.long.ns.out, file = 'data/outputs/NaturalScaleForecasts.csv', row.names = FALSE)

# Log scale
data.long.ln = read.csv("data/outputs/00_CombinedData_Long_for_anaylsis_ln_scale_Sep2022_Apr2024_v2.csv")
data.long.ln.out = data.long.ln[ , c('year', 'region', 'forecast_date', 'model', 'has_ww',
                                     'CRPS', 'obs', 'N_WWTPs', 'WWTP_Pop_Served', 'pop_size')]
data.long.ln.out$forecast_date = as.Date(data.long.ln.out$forecast_date)
write.csv(data.long.ln.out, file = 'data/outputs/LogScaleForecasts.csv', row.names = FALSE)



