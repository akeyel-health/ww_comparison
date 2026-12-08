# Supplement to: "A comparison of two forecasting models for COVID-19
#                 hospitalizations using wastewater concentration data"

# Code written by Alexander Keyel <alexander.keyel@health.ny.gov>

# Assemble the individual CRPS scores into a single file

# This allowed the CRPS scores to be calculated as regions were run, and then
# compiled at the end.

setwd("data/crps")
my_files = list.files()

for (a.file in my_files){
  
  is.ww = TRUE
  ww.check = grep("_ww", a.file)
  if (length(ww.check) == 0) is.ww = FALSE
  
  this.run = read.csv(a.file)
  
  if (is.ww) this.run = this.run[this.run$is_ww, ]
  # This should not actually do anything in the current workflow,
  # hold over from when ww and non-ww runs were in the same files.

  if (a.file == my_files[1]){
    successful.out = this.run
  }else{
    successful.out = rbind(successful.out, this.run)
  }
}

successful.out$region_date = sprintf("%s_%s", successful.out$region, successful.out$forecast_date)

write.csv(successful.out, file = "../outputs/5_CDC_CFA_incidence_CRPS_with_natural_and_log_scale_results_final.csv", row.names = FALSE)

# Check for duplicates in successful.out
successful.out$region_date = sprintf("%s_%s", successful.out$region, successful.out$forecast_date)
scale.df = successful.out[successful.out$scale == "natural", ]
scale.ww = scale.df[scale.df$is_ww, ]
scale.noww = scale.df[!scale.df$is_ww, ]
test = table(scale.ww$region_date)
test2 = test[test > 1]
max(table(scale.ww$region_date)) # 1 - looks like duplication is under control in the wastewater runs now.
max(table(scale.noww$region_date)) # 1 - fixed duplication here as well.

# Reset wd to original project directory
setwd("../../")
