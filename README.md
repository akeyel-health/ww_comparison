# ww_comparison
Code in support of "A comparison of two forecasting models for COVID-19 hospitalizations using wastewater concentration data"
Please see 0_Workflow_Outline.R for an orientation to the code and associated data sets.
Zenodo Repository snapshot: DOI: 10.5281/zenodo.25395331

Citation:
MedRxiv Pre-print:
Keyel, A.C., Hill, D.T, Johnson, K.E., Lang, D., Rosenberg, E.S., Bush, K. and Larsen, D.A. (2026) A comparison of two forecasting models for COVID-19 hospitalizations using wastewater concentration data. MedRxiv. https://doi.org/10.64898/2026.09.08.26362558

Attribution:
Wadsworth Center, New York State Department of Health, with contributions from Dustin Hill (Syracuse University).
Code written by Alexander Keyel <alexander.keyel@health.ny.gov> except for 8A and 8B, which were written and run by Dustin Tanner Hill

See LICENSE file for license terms.

Version Information:
This code was run over several years on different computers, making reporting exact versions for each section difficult.
The code was primarily run using:
R version 4.3.2 and 4.3.3
RStudio 2023.03.0+386 "Cherry Blossom" Release
(3c53477afb13ab959aeb5b34df1f10c237b256c3, 2023-03-09) for Windows
and RStudio Version 2023.12.1+402 "Ocean Storm" Release

Scripts 9C - 11B were run on R version 4.5.1 with RStudio Version 2025.05.1 Build 513
Packages as of 2026-12-17 were on the following versions*:
lubridate 1.9.4
zoo 1.8-15
EpiEstim 2.2-4
wwinference 0.1.1
ggplot2 4.0.3
dplyr 1.2.0
scoringRules 1.1.3
gridExtra 2.3
tidyr 1.3.1
scales 1.4.0
stringr 1.6.0
glmmTMB 1.1.14
rstatix 0.7.3
tm 0.7-18
ggpubr 0.6.3
insight 1.5.1

*These are not necessarily the versions used during the project, as packages and R have been updated since the initial analyses were conducted.

Data Inputs:
Hospitalization data are available online at:
https://coronavirus.health.ny.gov/daily-hospitalization-summary

Clinical data are available from:
https://health.data.ny.gov/Health/New-York-State-Statewide-COVID-19-Testing/jvfi-ffup/about_data

The majority of New York State wastewater data are publicly available:
https://health.data.ny.gov/Health/New-York-State-Statewide-COVID-19-Wastewater-Surve/hdxs-icuh/about_data

The exact data set used here is not publicly available, as it contained data from a few additional treatment plants that are not publicly available due to small population sizes of the sewershed catchments.
