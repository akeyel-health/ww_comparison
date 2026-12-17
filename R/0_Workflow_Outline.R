# Supplement to: "A comparison of two forecasting models for COVID-19
#                 hospitalizations using wastewater concentration data"

# Code written by Alexander Keyel <alexander.keyel@health.ny.gov> except for
# 8A and 8B, which were written and run by Dustin Tanner Hill

# This script serves as an overview of the data processing for the manuscript.
# This is a polished version of the scripts for distribution. The actual
# analysis was run interactively and incrementally over time. As a consequence,
# not all exploratory analyses that were performed are documented here, nor
# was the code run in a single block in a single sitting as outlined here.

# Run on R version 4.3.2 and 4.3.3
# RStudio 2023.03.0+386 "Cherry Blossom" Release
# (3c53477afb13ab959aeb5b34df1f10c237b256c3, 2023-03-09) for Windows
# and RStudio Version 2023.12.1+402 "Ocean Storm" Release

# Index to analysis steps

#### STEPS:
# 0) Create an outline of analysis steps for clear organization
# 1) Set up data sets used in this study from data inputs
# 2) Identify dates for evaluating forecasts and classify timepoints according
#    to R(t) trend as increasing, decreasing, or other
#    NOTE: R(t) trend analysis is not applicable to this manuscript
# 3) Identify which candidate dates have sufficient wastewater data for analysis
# 4) Run the wwinference model for each valid forecast date and region
#      This step is time-consuming, may want to run on cluster / multiple computers
# 5A) Calculate the CRPS score for the wwinference model output generated in step 4.
# 5B) Compile the CRPS scores for the wwinference model output generated in step 5B
# 6) Run the two null models for each forecast date and region
# 7) Compile additional variables for assessing model performance
#    NOTE: These are not used in this manuscript, but this manuscript uses a
#          shared data output that contains these variables.
# 8A & B) These scripts run the GLMM model.
# 9A) Put all the models and variables together into one data frame.
#    Calculate CRPS scores for the GLMM and null models, ensuring the same
#    observations are used for evaluation for all models
# 9B) Like 9A, but on a log scale
# 9C Add in a wastewater-only prediction model to the natural and log scale results
# 10) Analyze the Continuous Ranked Probability Score results
# 11) Create figures for the manuscript

# Index to R scripts.
# It is assumed that all scripts have been placed in a folder named "R"
# and that the working directory is one level up from that folder.

#### SCRIPTS:
# 0_Workflow_Outline.R (this script!)
# 1_Data_Setup.R
# 2_Rt_state_classify.R
# 3_SampleCheck.R                
# 4_RunRegionalModel_Package.R
# 5A_CRPS_Calculations.R
# 5B_AssembleCRPS.R
# 6_Generate_Null_model.R
# 7_Process_Additional_Variables.R
# 7B_Wastewater_Sample_sizes.R
# 8A_Hospital forecasting evaluation - data prep script.R
# 8B_glmmTMB wastewater hospital forecast model for COVID-19.R
# 9A_Combine_CRPS_across_models_natural_scale.R
# 9B_Combine_CRPS_across_models_ln_scale.R
# 9C_Wastewater_Only_Model.R
# 10_Analyze_CRPS_subset.R
# 11A_Make_Manuscript_Figures.R
# 11B_Manuscript_Figure_Functions.R

#### Workflow

# Step 1: Make sure the input data sets exist
# Note: The input used here already had NA values filled in with a previous script,
# but this ignores that gap-filling, and replaces it with an updated version.
step1.input = "data.region_2024-06-26.csv"
cleaned.daily.hospitalizations = "data/inputs/data.region_2024-08-02.csv"
week.data = "data/inputs/data.region.week_2024-08-02.csv"
# Note: there was another week.data object used in the workflow:
# 'data/inputs/old/data.region.week_2024-08-02_v2.csv'
# This file differs only in some added date columns, which were not used here,
# so the constructed week.date object was used. (but v2 has more clarity on start/end dates)
week.lookup = "data/inputs/week_lookup_2024-08-02.csv" 
step1.outputs = c("data/inputs/data.region_2024-06-26_filled_fewer_columns.csv",
                  cleaned.daily.hospitalizations, week.data,
                  'data/inputs/Population_by_Region.csv', "data/inputs/DailyInterpolated.csv",
                  week.lookup)
step1.missing = FALSE
for (output in step1.outputs){
  if (!file.exists(output)){
    step1.missing = TRUE
  }
}
if (step1.missing){
  # Packages:    lubridate
  # Input Data: "data.region_2024-06-26.csv"
  # Creates:    "data/inputs/data.region_2024-06-26_filled_fewer_columns.csv"
  #             "data/inputs/data.region_2024-08-02.csv"
  #             "data/inputs/data.region.week_2024-08-02.csv"
  #             'data/inputs/Population_by_Region.csv'
  #             "data/inputs/DailyInterpolated.csv"
  #             "data/4_week_lookup_2024-08-02.csv"
  source("R/1_Data_Setup.R")
  Run.Data.Setup(step1.input, step1.outputs)
}

# Step 2
proposed.evaluation.dates = "data/eval_dates/Evaluation_dates_14_Sunday.csv"
diagnostic.folder = "diagnostics/rt"
if (!file.exists(proposed.evaluation.dates)){
  # Packages:    zoo, EpiEstim
  # Input Data:  data.region_2024-08-02.csv data set (or updated hospitalizations)
  # Diagnostics: Evaluation_Dates_14_Summary.csv, quick_rt_plot.pdf,
  #              RT_by_region.csv, RT_by_region_summary.csv, Rt_eval_plot.pdf,
  #              Rt_Trend_by_region_14_all.pdf
  # Creates:     Evaluation_dates_14_Sunday.csv,
  #              
  source("R/2_Rt_state_classify.R")
  Run.Rt.Classify(cleaned.daily.hospitalizations, proposed.evaluation.dates,
                  diagnostic.folder)
}

# Step 3
focal.dates = "data/eval_dates/ValidEvaluationDates.csv"
sample.sizes = "data/eval_dates/Sample_Sizes_by_type.csv"
failed.dates.file = "diagnostics/rt/No_WW_ForecastDates.csv"
ww.data = "data/inputs/ww.data_2024-04-24_loq.csv"
if (!file.exists(focal.dates)){
  # Input Data:    ww.data_2024-04-24_loq.csv
  #                Evaluation_dates_14_Sunday.csv
  # Diagnostics:   diagnostics/rt/Uncertain_Rt_ForecastDates.csv
  #                diagnostics/rt/No_WW_ForecastDates.csv
  # Creates:       ValidEvaluationDates.csv, 
  #                data/rt/Sample_Sizes_by_type.csv
  source("R/3_SampleCheck.R")
  Check.Evaluation.Dates(proposed.evaluation.dates, ww.data, focal.dates,
                         sample.sizes, failed.dates.file)
}

# Step 4
# This runs the wwinference model for everything. This is not how it was actually
# run - it was run in pieces, checking that the outputs were successfully generated.
# The wastewater only step runs in less than a day for everything, but the models
# with wastewater took over a week on a laptop with 64 GB RAM.
# This step could easily be run in parallel, and running on a computing cluster
# is recommended.
run.wwinference.model = FALSE
if (run.wwinference.model){
  # Packages: remotes::install_github("CDCgov/ww-inference-model")
  # Input Data: "data/inputs/ww.data_2024-04-24_loq.csv"  
  #             'data/inputs/Population_by_Region.csv'
  #             "data/inputs/DailyInterpolated.csv" # For evaluation, not for prediction
  #             "data/eval_dates/ValidEvaluationDates.csv" # When run used the version: 2_ValidEvaluationDates_2024_12_03.csv
  # Creates:    runs, fits, draws, eval_data folder contents with model outputs
  #             from the wwinference model
  source("R/4_RunRegionalModel_Package.R")
}

# Step 5A
if (!file.exists("CDC_CFA_incidence_CRPS_with_natural_and_log_scale_results_final.csv")){
  # Input Data:  runs, draws, eval_data from 4_RunRegionalModel_Package.R script
  # Creates:     CRPS Scores for each region in the crps folder
  source("R/5A_CRPS_Calculations.R")
}

# Step 5B Assembling the crps scores into a single file
if (!file.exists("CDC_CFA_incidence_CRPS_with_natural_and_log_scale_results_final.csv")){
  # Input Data:  The CRPS Scores for wwinference model created in Step 5A  
  # Creates:     "CDC_CFA_incidence_CRPS_with_natural_and_log_scale_results_final.csv"
                 # which is a single file with all the CRPS scores from wwinference model
  source("R/5B_AssembleCRPS.R")
}

# Step 6: Null Models
nulls = c("data/outputs/Null1_CRPS.csv", "data/outputs/Null2_CRPS.csv")
do.step6 = FALSE
for (model in nulls){
  if(!file.exists(model)){
    do.step6 = TRUE
  }
}

if (do.step6){
  # Input Data: "data/inputs/data.region.week_2024-08-02.csv" (weekly hospitalizations)
  #             "data/eval_dates/Evaluation_dates_14_Sunday.csv" (biweekly evaluation dates)
  # Creates: "data/outputs/Null1_CRPS.csv" # Predict persistence, with historical
  #              variation
  #          "data/outputs/Null2_CRPS.csv" # Predict linear trend based on 3 most
  #              recent points
  source("R/6_Generate_Null_Model.R")
  Generate_Null_Models(nulls, week.data, proposed.evaluation.dates)
}

# Step 7: Additional variables for assessing forecast quality
time.dimensions = "data/outputs/week_lookup_2024-08-02_with_derived_variables.csv"
ww.variables = "data/outputs/wwtp_count_by_region_week.csv"
hospitalization.variability = "data/outputs/hospitalization_incidence_sd.csv"
additional.variables = c(time.dimensions, ww.variables, hospitalization.variability)
do.step7 = FALSE
for (var in additiona.variables){
  if (!file.exists(var)){
    do.step7 = TRUE
  }
}
if (do.step7){
  # Packages: ggplot2, dplyr, zoo, lubridate
  # Input Data: "data/inputs/week_lookup_2024-08-02.csv"
  #             "data/inputs/ww.data_2024-04-24_loq.csv"
  #             "data/inputs/data.region.week_2024-08-02.csv"
  # Creates: "data/outputs/week_lookup_2024-08-02_with_derived_variables.csv"
  #          "data/outputs/wwtp_count_by_region_week.csv"
  #          "data/outputs/hospitalization_incidence_sd.csv"
  #          "diagnostics/SineParameters_for_Region_fits.csv" (hardcoded)
  #          "diagnostics/SineFit_by_region.tif" (hardcoded)
  #          "diagnostics/WWTP_samples_by_WWTP.csv" (hardcoded)
  #          "diagnostics/WastewaterTreatmentPlants_by__week_and_region_ggplot_object.rda" (hardcoded)
  #          "diagnostics/WastewaterTreatmentPlants_by_week_and_region.tif" (hardcoded)
  #          "diagnostics/WastewaterPopulationServed_by__week_and_region_ggplot_object.rda" (hardcoded)
  #          "diagnostics/WastewaterPopulationServed_by_week_and_region.tif" (hardcoded)
  #          "diagnostics/Incidence_sd_12_week_moving_average_by_region_plot_object.rda" (hardcoded)
  #          "diagnostics/Incidence_sd_12_week_moving_average_by_region.tif" (hardcoded)
  source("R/7_Process_Additional_Variables.R")
  Process.Additional.Variables(additional.variables, week.lookup, ww.data, week.data)
}

# Step 7B: Wastewater Sample Size Exploration
do.step7B = FALSE
if (do.step7B){
  # Inputs:
  #         "data/inputs/ww.data_2024-04-24_loq.csv"
  #         "data/outputs/00_CombinedData_Wide_for_comparison_natural_scale.csv"
  # Creates:
  #         "diagnostics/ww_samples_per_forecast_date_shared_dates.csv"
  source("7B_Wastewater_Sample_sizes.R")
}

# Step 8: GLMM Model from Dustin
do.step8 = FALSE
if (do.step8){
  # Note: data folder referenced here is a Syracuse machine not the DOH machine above
  # Packages*: rstatix, scales, dplyr, tm, lubridate, stringr, tidyr, zoo,
  #           ggplot2, ggpubr, glmmTMB, insight, scoringRules
  # * these are referenced in the scripts, but not all are needed/used
  # Input Data: 8A: Wastewater SARS-CoV-2 GitHub Repository
  #             8A: DOH COVID DASHBOARD
  #             8B: "data/data.region_weekly_2024-08-23.rds"
  #             8B: "data/data.region.week_2024-08-02_v2.csv"
  #             8B: "data/9_Simple_dates.csv"
  # Creates: 8A: "data/data.region_weekly_2024-08-23.rds"
  #          8B: "data/regional forecasts for evaluation_gaussian_2024-11-06.csv"
  #          8B: "data/full model minus wastewater_regional forecasts for evaluation_gaussian_2025-02-28.csv"
  #          # The two files created in 8B are in data/outputs in the main project directory.
  
  source("8A_Hospital forecasting evaluation - data prep script.R")
  source("8B_glmmTMB wastewater hospital forecast model for COVID-19.R")
}

# Step 9
combine.data = TRUE
wwinference_crps = "data/outputs/5_CDC_CFA_incidence_CRPS_with_natural_and_log_scale_results_final.csv"
required.files = c(wwinference_crps, glmm, null_models, addional_variables)
missing.files = C()
for (r.file in required.files){
  if (!file.exists(r.file)){
    combine.data = FALSE
    missing.files = c(missing.files, r.file)
  }
}

# This blocks the above section of code from controlling the analysis flow,
# but it could be commented out.
combine.data = FALSE 
# Run the data combination steps
if (combine.data){
  # Packages:      scoringRules
  # Inputs:        "data/outputs/5_CDC_CFA_incidence_CRPS_with_natural_and_log_scale_results_final.csv"
  #                "data/eval_dates/ValidEvaluationDates.csv" # used to check sample sizes in 9A
  #                "data/outputs/regional forecasts for evaluation_gaussian_2024-11-06.csv" # Full model
  #                "data/outputs/hosp model_regional forecasts for evaluation_gaussian_2024-11-06.csv" # Hospital-only model
  #                "data/outputs/Null1_CRPS.csv"
  #                "data/outputs/Null2_CRPS.csv"
  #                "data/outputs/week_lookup_2024-08-02_with_derived_variables.csv"
  #                "data/outputs/wwtp_count_by_region_week.csv"
  #                "data/outputs/hospitalization_incidence_sd.csv"
  #                "data/inputs/Population_by_Region.csv"
  
  # Creates:       "data/outputs/00_CombinedData_Wide_for_comparison_natural_scale.csv"
  #                "data/outputs/00_CombinedData_Long_for_analysis_natural_scale.csv"
  #                "data/outputs/00_CombinedData_Wide_for_comparison_ln_scale.csv"
  #                "data/outputs/00_CombinedData_Long_for_analysis_ln_scale.csv"
  #                "data/outputs/00_CombinedData_Wide_for_comparison_natural_scale_20261207_update.csv"
  #                "data/outputs/00_CombinedData_Long_for_analysis_natural_scale_20261207_update.csv"
  #                "data/outputs/00_CombinedData_Wide_for_comparison_ln_scale_20261207_update.csv"
  #                "data/outputs/00_CombinedData_Long_for_analysis_ln_scale_20261207_update.csv"
  #                "data/outputs/Sample_Size_by_Region.csv"
  #                "data/outputs/Sample_Size_by_Region_ln_scale.csv"

  source("R/9A_Combine_CRPS_across_models_natural_scale.R")
  source("R/9B_Combine_CRPS_across_models_ln_scale.R")
  source("R/9C_Wastewater_Only_Model.R")
}

# Step 10: Subset to September 2022 - April 2024 and analyze CRPS Scores
do.step10 = FALSE
if (do.step10){
  # Inputs
  #                "data/outputs/00_CombinedData_Wide_for_comparison_natural_scale_20261207_update.csv"
  #                "data/outputs/00_CombinedData_Long_for_analysis_natural_scale_20261207_update.csv"
  #                "data/outputs/00_CombinedData_Wide_for_comparison_ln_scale_20261207_update.csv"
  #                "data/outputs/00_CombinedData_Long_for_analysis_ln_scale_20261207_update.csv"
  #                "diagnostics/ww_samples_per_forecast_date_shared_dates.csv"

  # Creates: 
  #                "00_CombinedData_Long_for_anaylsis_ln_scale_Sep2022_Apr2024_v2.csv"
  #                "00_CombinedData_Long_for_anaylsis_natural_scale_Sep2022_Apr2024_v2.csv"
  #                "00_CombinedData_Wide_for_comparison_ln_scale_Sep2022_Apr2024_v2.csv"
  #                "00_CombinedData_Wide_for_comparison_natural_scale_Sep2022_Apr2024_v2.csv"
  #                "results/SampleSizeHistograms_Sep2022_Apr2024_Dec.tif"
  #                'results/Paired_t_comparison_ln_scale_Sep2022_Apr2024.csv'
  #                'results/Paired_t_comparison_natural_scale_Sep2022_Apr2024.csv'
  #                "results/TableS1_NaturalScaleRegionRegressionResults.csv"
  #                "results/TableS2_LogScaleRegionRegressionResults.csv"
  #                'data/outputs/NaturalScaleForecasts.csv'
  #                'data/outputs/LogScaleForecasts.csv'
  #                "diagnostics/ww_samples_per_forecast_date_shared_dates_Sep2022_Apr2024.csv"
  
  source("R/10_Analyze_CRPS_subset.R")
}


generate.figures = FALSE
if (generate.figures){
  # Packages: ggplot2, gridExtra, tidyr, dplyr
  # Inputs:
  #                "00_CombinedData_Long_for_anaylsis_ln_scale_Sep2022_Apr2024_v2.csv"
  #                "00_CombinedData_Long_for_anaylsis_natural_scale_Sep2022_Apr2024_v2.csv"
  #                "00_CombinedData_Wide_for_comparison_natural_scale_Sep2022_Apr2024_v2.csv"
  #                "data/nys-wws-sewersheds.csv"
  #                "data/inputs/ww.data_2024-04-24_loq.csv"
  #                "data/outputs/regional forecasts for evaluation_gaussian_2024-11-06.csv"
  #                "data/outputs/regional forecasts for evaluation_gaussian_2024-11-06_with_CRPS.csv"
  #                "data/outputs/00_CombinedData_Wide_for_comparison_natural_scale_with_wwinference_ww_CI.csv"
  
  
  # Creates: Fig. 2: "results/Mean_CRPS_by_Model_SE_log_natural_scale.tif"
  #          Fig. 3: "results/Fig3_by_region.tif"
  #          Fig. 4: "results/Fig4_CRPS_Time_Long_Island_natural_scale.tif"
  #          Fig. 5: "results/ForecastExample_LongIsland.tif"
  #          Fig. 6. "results/Scatterplot_with_vs_without_wastewater_2panel.tif"
  #          "data/sewersheds_gis/sewersheds_gis.shp"
  #          "data/outputs/Long_Island_Subset_for_comparison_plot.csv"

  source("R/11A_Make_Manuscript_Figures.R")
  # source("R/11B_Manuscript_Figure_Functions.R") # These will be sourced by script 12A
}


