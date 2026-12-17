# Supplement to: "A comparison of two forecasting models for COVID-19
#                 hospitalizations using wastewater concentration data"

# Code Author: Alexander Keyel <alexander.keyel@health.ny.gov>

# This file generates figures used in the final manuscript.

# Requires the functions in 11A_Manuscript_Figure_Functions.R
library(gridExtra)
require(terra)
source("R/11B_Manuscript_Figure_Functions.R")

#### Read in data sets #####
data.long.ln = read.csv("data/outputs/00_CombinedData_Long_for_anaylsis_ln_scale_Sep2022_Apr2024_v2.csv")
data.long.ns = read.csv("data/outputs/00_CombinedData_Long_for_anaylsis_natural_scale_Sep2022_Apr2024_v2.csv")
data.wide.ln = read.csv("data/outputs/00_CombinedData_Wide_for_comparison_ln_scale_Sep2022_Apr2024_v2.csv")
data.wide.ns = read.csv("data/outputs/00_CombinedData_Wide_for_comparison_natural_scale_Sep2022_Apr2024_v2.csv")


# Adjust colors to be color-blind and gray-scale friendly (2025-07-28)
# http://www.cookbook-r.com/Graphs/Colors_(ggplot2)/ based on http://jfly.iam.u-tokyo.ac.jp/color/
# Adjusted to have the darker color be with wastewater, and lighter color without
#cbbPalette <- c("#000000", "#E69F00", "#56B4E9", "#009E73", "#F0E442", "#0072B2", "#D55E00", "#CC79A7")
cbbPalette <- c("gray20", "#E69F00","#009E73", "#56B4E9", "#F0E442", "#0072B2", "#D55E00", "#CC79A7")

##### Figure 1 #####
##### Sewershed prep for QGIS figure created by in Fig1_Map.qgz #####
# Read in NYS Sewersheds
sewersheds = read.csv("data/nys-wws-sewersheds.csv")

# Read in wwtp data set
wwtp = read.csv("data/inputs/ww.data_2024-04-24_loq.csv")

# Subset wwtp data set to time period of study
wwtp$date_df = as.Date(wwtp$date, format = "%Y-%m-%d")
wwtp_subset = wwtp[wwtp$date_df >= as.Date("2022-09-01", format = "%Y-%m-%d"), ]

# Reduce wwtp data set to unique WWTPs
wwtp_unique = unique(wwtp_subset$sw_id) # 204 # = wastewater treatment plant as used in manuscript

# Merge with NYS Sewershed points to get subset used in this study
sewersheds2 = sewersheds[sewersheds$sw_id %in% wwtp_unique, ]

# Export as a shape file for use in the map figure
sewersheds_gis = terra::vect(sewersheds2, geom = c('wwtp_longitude', 'wwtp_latitude'),
                             crs = "+proj=longlat +datum=WGS84")
writeVector(sewersheds_gis, filename = "data/sewersheds_gis/sewersheds_gis.shp")


#### Figure 2 ####
# Comparison plots for model predictions

# Natural scale version (panel a)
ns.fig2a = generate.overview.fig(data.long.ns, cbbPalette, 'a.', 'Natural Scale') 

# Log scale version (panel b)
ln.fig2b = generate.overview.fig(data.long.ln, cbbPalette, 'b.', 'Ln Scale') 

Fig2 = "results/Mean_CRPS_by_Model_SE_log_natural_scale.tif"
tiff(filename = Fig2, width = 2400, height = 1400,
     res = c(300), compression = c('lzw'))
grid.arrange(ns.fig2a, ln.fig2b, nrow = 1)
dev.off()


#### Figure 3 ####
# Compare regions for with and without wastewater models

# Make Panel A: Bar Charts by Region
panel_A = plot.ww_vs_not.by.region.ggplot(data.long.ns, cbbPalette, 'a')

panel_B = plot.ww_vs_not.by.region.ggplot(data.long.ln, cbbPalette, 'b')

out.tif = "results/Fig3_by_region.tif" 
tiff(out.tif, width = 3600, height = 2400, res = c(300), compression = c('lzw'))
gridExtra::grid.arrange(panel_A, panel_B, nrow = 2)
dev.off()


##### Figure 4 ####
# Make Panel B: CRPS of Model Over Time for one region
focal.region = "Long Island"
font.size = 14
panel_4A = plot.ww_vs_not.example(data.long.ns, focal.region, cbbPalette,
                                  font.size)


# Make Panel C: CRPS difference between WW and no WW
# And Make Panel D: Hospitalizations over time [SWITCHED TO NATURAL SCALE ON 7/13]
rd.plot.y.limits = c(-0.75, 0.75)
model.plot.y.limits = c(-3, 3)
stuff.out = relative.diff.plot.R2(data.wide.ns, focal.region, cbbPalette,
                                  rd.plot.y.limits, model.plot.y.limits,
                                  font.size)
panel_4B = stuff.out[[1]]
panel_4C = stuff.out[[2]]
panel_4D = stuff.out[[3]]
region.with.diffs = stuff.out[[4]]

# Assemble into a single large figure using grid.arrange
out.tif = "results/Fig4_CRPS_Time_Long_Island_natural_scale.tif" 

# Need to align plot areas
# From Sandy Muspratt's answer here: https://stackoverflow.com/questions/16255579/how-can-i-make-consistent-width-plots-in-ggplot-with-legends
A = ggplotGrob(panel_4A)
B = ggplotGrob(panel_4B)
C = ggplotGrob(panel_4C)
D = ggplotGrob(panel_4D)

# Changed order of presentation, hence C then B.
g = gridExtra::gtable_rbind(A, C, B, D, size = 'max')
tiff(out.tif, width = 2400, height = 4000, res = c(300), compression = c('lzw'))
gridExtra::grid.arrange(g)
dev.off()

##### Fig. 5 #####
region = 'Long Island'
start.date = '2023-07-01'
end.date = '2024-02-15'


# Add CRPS Scores to the Syracuse data set
initial.full.file = "data/outputs/regional forecasts for evaluation_gaussian_2024-11-06.csv"
updated.full.file = "data/outputs/regional forecasts for evaluation_gaussian_2024-11-06_with_CRPS.csv"
full.df = update.full.set(updated.full.file, initial.full.file, analysis.scale = 'natural')

# Add CRPS score info to the wwinference data set
updated.combined.data.file = "data/outputs/00_CombinedData_Wide_for_comparison_natural_scale_with_wwinference_ww_CI.csv"
combined.data.ww = update.combined.data(data.wide.ns, updated.combined.data.file, is.ww = TRUE)

# Create a pared-down data set for plotting
plot.data = merge(combined.data.ww[combined.data.ww$region == region, ],
                  full.df[full.df$region == region, ],
                  by.x = "forecast_date_df", by.y = "forecast_week_start")

plot.data2 = plot.data[ , c("forecast_date_df", "cdc_ww_crps", "cdc_ww_obs",
                            "syr_crps", 'wwinference_median', 'wwinference_lower', 'wwinference_upper',
                            'fit', 'se.fit', 'LL', 'UL')]

write.csv(plot.data2, file = "data/outputs/Long_Island_Subset_for_comparison_plot.csv", row.names = FALSE)

fp = ForecastPlot(plot.data2, start.date, end.date, cbbPalette)

fp.plot = "results/ForecastExample_LongIsland.tif"
tiff(fp.plot, width = 1800, height = 1800, res = c(300), compression = c('lzw'))
fp
dev.off()



##### Fig. 6 ##### 
# Plot CRPS for WW model vs. CRPS for non-WW model for wwinference and glmm
out.scatter.comparison = "results/Scatterplot_with_vs_without_wastewater_2panel.tif"
with.without.scatter(data.wide.ns, out.scatter.comparison, cbbPalette,
                     xmax = 6, ymax = 6)


#### Figure S1 #####
# Created in PowerPoint
# results/S1_Workflow_Figure.pptx

#### Figure S2 ####
# Created in PowerPoint:
# results/S2_Flowchart_Figure.pptx

##### Figure S3 #####
# Created in script "R/10_Analyze_CRPS_subset.R"



