# Supplement to "A comparison of two forecasting models for COVID-19
#                 hospitalizations using wastewater concentration data"

#####
#####
##### PREP DATA FROM WASTEWATER, COVARIATES, AND HOSPITAL ADMISSIONS FOR USE IN FORECASTING MODEL EVALUATION PROJECT
#####

# Original author Dustin T. Hill

# Updated January 9, 2025

# ---------------------------------
# PACKAGES
# ---------------------------------

# PACKAGES
library(rstatix)
library(scales)
library(dplyr)
library(tm) # remove words function
library(lubridate)
library(stringr)
library(tidyr)
library(zoo)
library(ggplot2)
library(tidyr)

# ---------------------------------
# FUNCTIONS
# ---------------------------------

# Note - this loads data from GitHub repository. We could switch to using NY Open data
# Open data link: https://health.data.ny.gov/Health/New-York-State-Statewide-COVID-19-Wastewater-Surve/hdxs-icuh/about_data

# Import data function
import.data = function(file.name) {
  httr::GET(url = glue::glue('https://raw.githubusercontent.com/cndunham/NYS-WWS-Data/main/{file.name}'),
            config = httr::add_headers(Authorization = glue::glue("Token {Sys.getenv('GITHUB_PAT')}"))) |> 
    httr::content(as = 'raw') |>
    readr::read_delim(delim = ',', show_col_types = FALSE)
}


# ---------------------------------
# WASTEWATER DATA LOAD AND PROCESSING
# ---------------------------------

# Data load
# sewer shed metadata
meta = import.data('nys-wws-sewersheds.csv')

# LINK WITH QUANTIFICATION DATA

# load quantification data to identify the categories of : no sample, no sars-cov-2 detected, and no seq data available
ww.data = import.data('sars2-concentration.csv') |> 
  tidyr::separate(sample_id, into = c('date', 'cdc_id'), sep = 8) |> 
  mutate(date = ymd(date))

# add suffolk  bergen point historic data 
# NOTE shared by stonybrook team for publication of oritinal hospitalization paper
suffolk <- read.csv("data/Suffolk_SD3_summary 2020-2022.csv",stringsAsFactors = FALSE)

# edit column names of suffolk data
suffolk$date <- mdy(suffolk$Date)
suffolk$pcr_target_avg_conc <- as.numeric(suffolk$N1.gene.copy.per.liter)/1000
suffolk$sw_id <- "36103NY0104809SCWWA"
suffolk$pcr_lab<- "stonybrook"

ww.data <- bind_rows(ww.data, suffolk)

# Calculating copies of SARS2 RNA #
ww.data$copies <- 3.5
ww.data$copies <- ifelse(!is.na(ww.data$sars2_copies_ml), as.numeric(as.character(ww.data$sars2_copies_ml)), ww.data$copies)
ww.data$copies <- ifelse(ww.data$sars_pos==0, 1, ww.data$copies)
ww.data$copies <- ifelse(is.na(ww.data$copies), as.numeric(as.character(ww.data$sars2_copies_ml)), ww.data$copies)
ww.data$copies <- ifelse(is.na(ww.data$copies), 1, ww.data$copies)
ww.data$copies[ww.data$sars2_copies_ml == 0] <- 1
ww.data$copies <- ifelse(ww.data$copies == 0, 1, ww.data$copies)
ww.data$copies[ww.data$copies < 1] <- 1

# merge meta to ww.data
ww.data <- left_join(ww.data, meta, by = c("cdc_id", "sw_id", "site_id"))

# ---------------------------------------------------------------------
# FILL MISSING LAB IDENTIFIERS AND RESCALE UNIVERSITY AT BUFFALO DATA
# ---------------------------------------------------------------------

# University at Buffalo's data is on a much different scale than the rest of the state. We can rescale their data to better match to avoid bias in the 
# population weighted data per day

ww.data$sars2 <- ww.data$copies

# check lab ids
table(ww.data$pcr_lab)

# fill missing lab id
ub <- c("Erie", "Chautauqua", "Cattaraugus", "Allegany", "Niagara")
nyc <- c("New York", "Richmond", "Bronx", "Kings", "Queens")
Stonybrook <- c("Suffolk")
gohealth <- c("Orleans", "Genesee")
other_labs <- c("Erie", "Chautauqua", "Cattaraugus", "Allegany", "Niagara", "New York", "Richmond", "Bronx", "Kings", "Queens", "Suffolk",
                "Orleans", "Genesee")

# fill missing lab ids with previous
ww.data <- ww.data %>%
  arrange(-desc(date)) %>%
  group_by(county) %>%
  fill(pcr_lab) %>%
  ungroup()

# remove outliers
# outlier data for Niagara county in July 2022
dat_outliers <-
  ww.data %>% 
  group_by(sw_id) %>%
  mutate(log_sars2 = log(sars2))%>%
  identify_outliers(log_sars2) %>%
  ungroup()

# niagara only
dat_outliers <- dat_outliers %>%
  filter(county == "Niagara" & date == "2023-07-17")

# remove from main dat
ww.data <- ww.data %>% 
  anti_join(dat_outliers, by = c("sw_id", "date")) 

# remove additional outliers
# booneville feb 29
boon <- ww.data %>%
  filter(sw_id == "36065NY0020494OCWWL" & sample_collect_date == "2024-02-29")
ww.data <- ww.data %>%
  anti_join(boon, by = c("sw_id", "date"))

# montgomery county amsterdam plant Nov 28 2023
amsterdam <- ww.data %>%
  filter(sw_id == "36057NY0020290MCWWE" & date == "2023-11-28")
ww.data <- ww.data %>%
  anti_join(amsterdam, by = c("sw_id", "date"))

# remove lackawanna
lack <- ww.data %>%
  filter(sw_id == "36029NY0022136E025" & sample_collect_date == "2024-05-07")
ww.data <- ww.data %>%
  anti_join(lack, by = c("sw_id", "date"))

# rescale University of Buffalo data to match quadrant, then add back in
quadrant <- ww.data %>%
  filter(pcr_lab == "quadrant")
summary((quadrant$sars2))

test_rescale <- ww.data %>%
  filter(pcr_lab == "suny_buffalo")
summary(test_rescale$sars2)

test_rescale$rescale_sars2.avg <- rescale(
  test_rescale$sars2,
  to = c(1,14600), from = c(1, 64099)
)
ggplot()+
  geom_line(data = test_rescale %>% filter(date >= "2022-04-01"), aes(x= date, y = log(rescale_sars2.avg)), color = "red")+
  geom_line(data = quadrant%>% filter(date >= "2022-04-01"), aes(x = date, y = log(sars2)), color = "green")
test_rescale <- test_rescale %>%
  select(-sars2) %>%
  rename(sars2 = rescale_sars2.avg)

ww.data <- ww.data%>%
  filter(pcr_lab != "suny_buffalo") %>%
  bind_rows(test_rescale)

# ------------------------------------------
##### REGIONAL WASTEWATER AGGREGATION ####
# ------------------------------------------

# fill in missing dates
ww.region <- ww.data %>%
  dplyr::group_by(sw_id, region, population_served) %>%
  complete(date = seq.Date(min(date), max(date), by = "day")) %>%
  ungroup()

# linear approximation for wastewater data
ww.region <- ww.region %>%
  group_by(sw_id, region, population_served) %>%
  dplyr::arrange(date)%>%
  dplyr::mutate(
                sars2.approx_swid = na.approx(sars2, maxgap = 8, na.rm = FALSE)
  )%>%
  dplyr::ungroup()

# rolling average per site
ww.region <- ww.region %>%
  group_by(sw_id, region, population_served) %>%
  dplyr::arrange(date)%>%
  dplyr::mutate(
    sars2.approx.7avg_swid = purrr::map_dbl(date, ~mean(sars2.approx_swid[between(date, .-6, .)], na.rm = TRUE))
  )%>%
  dplyr::ungroup()
summary(ww.region)

# aggregate to region with weighted mean
ww.region_weekly_7day <- ww.region %>%
  arrange(date) %>%
  filter(!is.na(sw_id))%>%
  group_by(week = floor_date(date, unit = "weeks", week_start = 7), region)%>%
  summarise(
    sars2_weekly = weighted.mean(sars2.approx.7avg_swid, population_served, na.rm = TRUE)
  )%>%
  ungroup()

# select what we want to keep
ww.region_weekly_7day <- ww.region_weekly_7day %>% select(week,  region, sars2_weekly) %>% 
  distinct()
summary(ww.region_weekly_7day)

# check for dups
dups <- ww.region_weekly_7day %>%
  group_by(week, region) %>%
  summarize(n = n()) %>%
  ungroup() %>%
  arrange(desc(n))

# plot out long island ww
ggplot(data = ww.region_weekly_7day %>% filter(region == "Long Island"), aes(x = week, y = sars2_weekly))+
  geom_line()

#---------------------------------
######### CASE DATA PROCESSING
#---------------------------------

# CASE DATA FROM DOH COVID DASHBOARD
all.cases <- read.csv("https://health.data.ny.gov/api/views/jvfi-ffup/rows.csv?accessType=DOWNLOAD", header = TRUE, sep = ",")

# data prep (date variable change and make case data numeric)
all.cases$Date <- mdy(all.cases$Test.Date)
all.cases$Cases <- as.numeric(gsub(",", "", all.cases$Total.New.Positives))
all.cases$county <- all.cases$Geography.Description
all.cases$county[all.cases$county == "St. Lawrence"] <- "St Lawrence"

# sum per week
all.cases_weekly <- all.cases %>%
  arrange(Date) %>%
  group_by(county, week = floor_date(Date, unit = "weeks", week_start = 7)) %>%
  summarize(cases = sum(Cases, na.rm = TRUE)
  ) %>%
  ungroup()

# remove region names from county list
names_remove<- c("Capital Region ", "Central New York", "Long Island", "Mid-Hudson", "Mohawk Valley", "New York City", "North Country",
                 "Southern Tier", "STATEWIDE", "Western New York", "Finger Lakes")
cases_region <- all.cases_weekly %>% filter(!county %in% names_remove)


# add region and county pop to the main dataset
county_region <- read.csv("data/County_Region.csv") %>%
  dplyr::select(region, county, county_pop)%>%
  rename(Region = region,
         County_pop = county_pop)

cases_region <- left_join(cases_region, county_region, by = c("county"))
cases_region <- cases_region %>%
  group_by(Region, week) %>%
  summarize(cases = sum(cases))%>%
  ungroup() %>%
  rename(region = Region)

# ----------------------------------------
# HOSPITAL ADMISSIONS FROM COVID DATA
# ----------------------------------------

beds <- read.csv("https://health.data.ny.gov/api/views/jw46-jpb7/rows.csv?accessType=DOWNLOAD",header = TRUE, sep = ",")
#"https://health.data.ny.gov/api/views/jw46-jpb7/rows.csv?accessType=DOWNLOAD"
#backup <- beds

# fill nas with 0, then fill missing days

# fix date
beds$date <- strptime(beds$As.of.Date, "%m/%d/%Y")
beds$date <- ymd(beds$date)
beds$county <- str_to_title(beds$Facility.County)
beds$county <- ifelse(beds$county == "St. Lawrence", "St Lawrence", beds$county)

# bed capacity reate
beds$beds_available <- beds$Total.Staffed.Beds.Currently.Available / beds$Total.Staffed.Beds

# sum by county
beds_county <- beds %>%
  group_by(week = floor_date(date, unit = "weeks", week_start = 7), county) %>%
  summarise(
    nys_hos.count = sum(Patients.Newly.Admitted, na.rm = TRUE),
    sum_Total.New.Admissions.Reported = sum(Total.New.Admissions.Reported, na.rm = TRUE)
  ) %>%
  ungroup()

# add region and region pop
county_region <- read.csv("data/County_Region.csv") %>%
  dplyr::select(region, county, region_pop)

beds_region <- left_join(beds_county, county_region, by = c("county"))

# sum across regions
beds_region <- beds_region %>%
  group_by(region, week, region_pop) %>%
  summarize(hospitalizations = sum(sum_Total.New.Admissions.Reported, na.rm = TRUE))%>%
  ungroup()

beds_region$hospital_incidence<- beds_region$hospitalizations * (100000)/beds_region$region_pop

# ------------------------------
# MERGE THE DATA OBJECTS
# -----------------------------

data.region <- left_join(ww.region_weekly_7day, cases_region, by = c("region", "week"))
data.region <- left_join(data.region, beds_region, by = c("region", "week"))

# NOTE - Sasha's updated hospital admissions data are merged in the 
# analysis script "glmmTMB wastewater hospital forecast model for COVID-19.R"

# --------------------------------------------------------
# ADD LAGGED WASTEWATER, CASES, AND HOSPITALIZATIONS DATA
# --------------------------------------------------------

# create lagged cases and lagged sars and intensity data
#data.sw <- backup
data.region <- data.region %>%
  arrange(week)%>%
  group_by(region) %>%
  mutate(
    # case data
    cases_lag1w = lag(cases, 1, default = NA),
    
    # ww data
    sars2_weekly_lag1w = lag(sars2_weekly, 1, default = NA),
    sars2_weekly_lag2w = lag(sars2_weekly, 2, default = NA),
    sars2_weekly_lag3w = lag(sars2_weekly, 3, default = NA),
    
    # hosp data
    hosp_incidence_lag1w = lag(hospital_incidence, 1, default = NA)
  ) %>%
  ungroup()

## rolling means for differen weekly aggregations. 
# I tried these for a few models, but ultimately did not use them

data.region <- data.region %>%
  ungroup() %>%
  arrange(week) %>%
  group_by(region) %>%
  mutate(mean_sars2_weekly_region_12w = rollmean(sars2_weekly, 12, align = "right", na.pad = TRUE),
         mean_sars2_weekly_region_2w = rollmean(sars2_weekly, 2, align = "right", na.pad = TRUE),
         mean_sars2_weekly_region_3w = rollmean(sars2_weekly, 3, align = "right", na.pad = TRUE),
         mean_sars2_weekly_region_4w = rollmean(sars2_weekly, 4, align = "right", na.pad = TRUE),
         mean_sars2_weekly_region_5w = rollmean(sars2_weekly, 5, align = "right", na.pad = TRUE)
         
         
  ) %>%
  group_by(region) %>%
  arrange(week) %>%
  mutate(mean_sars2_weekly_region_12w = rollmean(sars2_weekly, 12, align = "right", na.pad = TRUE),
         mean_sars2_weekly_region_2w = rollmean(sars2_weekly, 2, align = "right", na.pad = TRUE),
         mean_sars2_weekly_region_3w = rollmean(sars2_weekly, 3, align = "right", na.pad = TRUE),
         mean_sars2_weekly_region_4w = rollmean(sars2_weekly, 4, align = "right", na.pad = TRUE),
         mean_sars2_weekly_region_5w = rollmean(sars2_weekly, 5, align = "right", na.pad = TRUE)
  ) %>%
  ungroup()

# add factor for week of the year - 
# this is needed for the autoregressive component of the glmm
data.region$week_Factor <- factor(data.region$week,
                                  levels = seq.Date(from = min(as_date(data.region$week)), to = max(as_date(data.region$week)),by = 1)
)
data.region$date_Factor <- cut(data.region$week, breaks = "week")


# save the data
saveRDS(data.region, "data/data.region_weekly_2024-08-23.rds")