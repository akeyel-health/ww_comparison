# Supplement to: "A comparison of two forecasting models for COVID-19
#                 hospitalizations using wastewater concentration data"

#########
#########
######### PREDICT NEW COVID-19 HOSPITAL ADMISSIONS USING WASTEWATER DATA - glmmTMB APPROACH
#########
#########

# original author Dustin T. Hill

# Updated February 28, 2025

# ------------
# PACKAGES
# ------------

library(ggpubr)
library(lubridate)
library(stringr)
library(zoo)
library(ggplot2)
library(glmmTMB)
library(tidyr)
library(insight)
library(tidyr)
library(dplyr)
library(scoringRules)

# ------------
# FUNCTIONS
# ------------

# NOTE these functions run in the loop function "hosp_eval_loop_function"

# function for extraction coefficients and model summary stats from glmmtmb
model_summary_function <- function(model){
  # try using coefficient table function to extract coefficients
  cc <- coef(summary(model))
  cc <- within(as.data.frame(cc$cond),
               {   `Std. Error` <- `Std. Error`
               `z value` <- Estimate/`Std. Error`
               `Pr(>|z|)` <- 2*pnorm(abs(`z value`), lower.tail=FALSE)
               })
  
  #add ci
  #calculate se from dataframe
  se <- (cc$`Std. Error`)
  # table of estimates with 95% CI
  (tab <- cbind(Est = cc$Estimate, LL = cc$Estimate - 1.96 * se, UL = cc$Estimate + 1.96 *
                  se))
  tab2 <- cbind(cc, tab)
  
  # add stars based on the p value then export the variable names, est, se, and z scores
  tab2$`z value2` <- ifelse(tab2$`Pr(>|z|)` < 0.1, paste(round(tab2$`z value`, 2), "*", sep = ""), round(tab2$`z value`, 2))
  tab2$`z value2` <- ifelse(tab2$`Pr(>|z|)` < 0.05, paste(round(tab2$`z value`, 2), "**", sep = ""), round(tab2$`z value`, 2))
  tab2$`z value2` <- ifelse(tab2$`Pr(>|z|)` < 0.01, paste(round(tab2$`z value`, 2), "***", sep = ""), round(tab2$`z value`, 2))
  
  # add variable names
  tab2$variable <- row.names(tab2)
  # grab columns and export table
  tab_export <- tab2 %>% select(variable, Est,LL, UL, `Std. Error`, `z value2`)
  
  # add AIC, MASE, n, ngroups
  AIC <- round(AIC(model), 3)
  n <- nobs(model)
  
  AIC <- as.data.frame(cbind("AIC", AIC))
  colnames(AIC) = c("variable", "Est") 
  
  n <- as.data.frame(cbind("n", n))
  colnames(n) <- c("variable", "Est")
  
  
  tab_export$Est <- as.character(tab_export$Est)
  tab_export_final <- bind_rows(tab_export, n, AIC)
  
  tab_export_final$Est <- as.numeric(tab_export_final$Est)
  
  return(tab_export_final)
  
}

# validate data function - this helps R make predictions from the glmmTMB model
validation_data_function <- function(data){
  
  validation_df <- data
  new_data <- as.data.frame(cbind(
    (validation_df)[1:ncol(validation_df)]
  ))
  colnames(new_data) <- colnames(validation_df)
  
  #new_data[c(4:51,53:72,74:80)] <- sapply(new_data[c(4:72, 74:80)], as.numeric)
  
  data.3month_valid<- new_data
  return(data.3month_valid)
}

# calculates evaluation metrics for the model like mase, etc.
model_evaluation_function <- function(model_name,
                                      dataframe,
                                      dataframe2,
                                      true_value){
  ########
  # # rmse
  ########
  rmse_1 <- sqrt(mean((dataframe[[true_value]] - dataframe$fit)^2, na.rm = TRUE))
  
  # # # # # # # # # #
  # Correlation (Pearson)
  # # # # # # # # # #
  
  cor_1 <- cor(dataframe[[true_value]], dataframe$fit, method = "pearson", use = "na.or.complete")
  
  ######
  # MASE
  ######
  mase <- mean(dataframe2$mase)
  
  # # # # # # # # # #
  # Sharpness of confidence intervals
  # # # # # # # # # #
  
  # ci width function (used inside sharpness function)
  ci_width_function <- function(dataframe, critical_value, mean_r, se_r){
    dataframe$ll <- mean_r - critical_value * se_r
    dataframe$ul <- mean_r + critical_value * se_r
    dataframe$ci_width <- dataframe$ul - dataframe$ll
  }
  
  # function for sharpness
  sharpness_function <- function(dataframe, mean_r, se_r){
    
    critical_value_list <- as.character(c(1.04, 1.15, 1.28, 1.44, 1.645, 1.75, 1.96, 2.05, 2.33, 2.58))
    
    datalist <- list()
    for(i in unique(critical_value_list)){
      
      # use function to calcuate widths for cis
      width_fit <- ci_width_function(
        dataframe = dataframe,
        critical_value = as.numeric(i),
        mean_r = mean_r,
        se_r = se_r 
      )
      
      # store in df as a vector
      df <- as.data.frame(width_fit)
      colnames(df) <- paste("width", i, sep = "-")
      
      # combine widths
      datalist[[i]] <- df
      
    }
    
    # combine into df
    fit_widths <- do.call(cbind, datalist)
    
    # now calculate the sharpness
    # weighted mean = sum(value * weight)/sum(weights)
    fit_widths$w_mean_sharpness <- (fit_widths$`width-1.04`*(1*(1-0.7)) +
                                      fit_widths$`width-1.15`*(1*(1-0.75))+
                                      fit_widths$`width-1.28`*(1*(1-0.8)) +
                                      fit_widths$`width-1.44`*(1*(1-0.85)) +
                                      fit_widths$`width-1.645`*(1*(1-0.9)) +
                                      fit_widths$`width-1.75`*(1*(1-0.92)) +
                                      fit_widths$`width-1.96`*(1*(1-0.95)) +
                                      fit_widths$`width-2.05`*(1*(1-0.96)) +
                                      fit_widths$`width-2.33`*(1*(1-0.98)) +
                                      fit_widths$`width-2.58`*(1*(1-0.99)) 
                                    
    )/ ((1*(1-0.7)) + 
          (1*(1-0.75)) + 
          (1*(1-0.8)) + 
          (1*(1-0.85)) + 
          (1*(1-0.9)) + 
          (1*(1-0.92)) + 
          (1*(1-0.95)) + 
          (1*(1-0.96)) + 
          (1*(1-0.98)) +
          (1*(1-0.99))
    )
    
    # weighted mean
    sharpness <- mean(fit_widths$w_mean_sharpness, na.rm = TRUE)
    
    return(sharpness)
  }
  
  sharpness_fit <- sharpness_function(dataframe = dataframe,
                                      mean_r = dataframe$fit,
                                      se_r = dataframe$se.fit)
  
  # crps
  dataframe <- dataframe %>%
    tidyr::drop_na()
  dataframe$sd.fit = dataframe$se.fit * sqrt(nrow(dataframe))
  fit1.crps = crps.numeric(y = dataframe[[true_value]], 
                           family = 'normal', 
                           mean = dataframe$fit, 
                           sd = dataframe$sd.fit)
  crps_mean <- mean(fit1.crps)
  
  # one function for all, return a table with all values and the method name
  metrics <- c(rmse_1, cor_1, mase, sharpness_fit, crps_mean)
  metric_names <- c("RMSE", "Pearson Correlation", "MASE",
                    "Sharpness", "CRPS")
  
  eval_table <- as.data.frame(cbind( metric_names, metrics)) 
  colnames(eval_table)[2] <- model_name
  
  return(eval_table)
}



# function for looping through the dates, making predictions for the next time period, and storing 
# predictions in a dataframe
hosp_eval_loop_function <- function(data.test, 
                                    model_formula, 
                                    dates_object, 
                                    model_name,  
                                    true_value, 
                                    true_count){
  
  
  # empty list
  data_list_coefs <- list()
  data_list_predictions <- list()
  
  for(i in dates_object$week){
    
    current_position <- dates_object %>%
      filter(week == i)
    current_position <- as.numeric(current_position$number)
    
    # run the model
    # NOTE - will adjust window size when that analysis is complete
    data.fit <- data.test %>% dplyr::filter(between(week, left = as.Date(i)-weeks(24), right = as.Date(i)))
    
    # ww - NOTE - UB gets the full model, this one leaves them out for now
    all_labs_ww_only <- glmmTMB(model_formula
                                ,
                                data = data.fit,
                                family = gaussian(),
                                control=glmmTMBControl(optimizer=optim, optArgs=list(method="BFGS"))
    )
    summary(all_labs_ww_only)
    
    # store coefs
    coef_table <- model_summary_function(model = all_labs_ww_only)
    
    
    # validate data
    data.fit <- validation_data_function(data = data.fit)
    
    data.fit <- data.fit %>%
      filter(!is.na(cases_lag1w)) %>%
      filter(!is.na(hosp_incidence_lag1w)) %>%
      filter(!is.na(sars2_weekly_lag1w))
    
    # predict and plot
    predictions <- predict(all_labs_ww_only, newdata = data.fit, type = "response")
    
    # bind to data object
    data.predict <- cbind(data.fit, predictions)
    
    # MASE
    truth_vector <- data.predict[[true_value]]
    mase <- yardstick::mase(data.predict, truth = truth_vector, estimate = predictions, na.rm = TRUE) # 0.611 -> full model
    
    coef_table$mase <- mase$.estimate
    coef_table$group <- i
    
    # predictions for each region
    # remove the most recent data for each loop
    current_region_data <- data.fit %>%
      filter(week == i) %>%
      filter(!is.na(sars2_weekly)) %>%
      filter(!is.na(hospital_incidence)) %>%
      group_by(region) %>% 
      mutate(max_week = max(week, na.rm = TRUE) # Add max sample date for each region
      ) %>%
      ungroup() %>%
      # drop the old lagged variables
      dplyr::select(-sars2_weekly_lag3w) %>%
      # rename the current data so the model will run them
      mutate(sars2_weekly_lag3w = sars2_weekly_lag2w,
             sars2_weekly_lag2w = sars2_weekly_lag1w,
             sars2_weekly_lag1w = sars2_weekly,
             cases_lag1w = cases,
             hosp_incidence_lag1w = hospital_incidence) %>%
      filter(week == max_week) %>%
      filter(!is.na(sars2_weekly_lag1w)) %>%
      filter(!is.na(sars2_weekly_lag2w)) %>%
      filter(!is.na(sars2_weekly_lag3w)) 
    
    # fix date_factor
    # fix the date_factor
    current_region_data$date_Factor <- ymd(as.character(current_region_data$date_Factor)) + weeks(1)
    current_region_data$date_Factor <- cut(current_region_data$date_Factor, breaks = "weeks")
    
    current_region_data <- current_region_data %>%
      group_by(region)%>%
      filter(!duplicated(week)) %>%
      ungroup() %>%
      select(-hospital_incidence)
    
    # create validation dataset
    current_region_data <- validation_data_function(data = current_region_data)
    
    # Use the current data to get the future prediction for 10 days out
    #predict_raw_current <- predict(raw_copies_model_WW_cases, newdata = current_data_raw, type = "response",se.fit = TRUE, prediction = "interval")
    predict_region_current <- get_predicted(x = all_labs_ww_only, data = current_region_data, ci=TRUE)
    predict_region_current <- as.data.frame(predict_region_current) %>%
      dplyr::select(Predicted, SE) %>%
      rename(fit = Predicted,
             se.fit = SE)
    
    # Add the predcition week to these, sample_collect_week + ten days
    week <- as.Date(current_region_data$week) + weeks(1)
    region <- current_region_data$region
    sample_collect_week <- current_region_data$week
    region.prop <- current_region_data$region.prop
    
    # Add week ten days out from each max week, then bind rows
    predict_region_current <- cbind(week, sample_collect_week, region,  predict_region_current, region.prop)
    
    # add lower and upper estimates and current indicator
    predict_region_current$LL <- predict_region_current$fit - 1.96 * predict_region_current$se.fit
    predict_region_current$UL <- predict_region_current$fit + 1.96 * predict_region_current$se.fit
    predict_region_current$group_prediction <- "current"
    
    # remove dups
    predict_region_current <- predict_region_current %>% group_by(region, week) %>% distinct() %>% ungroup()
    
    # hospitalization numbers add
    data.test_hosp <- data.test %>% dplyr::select(week, region, one_of(true_value), sars2_weekly)
    predict_region_current$week <- as.Date(predict_region_current$week)
    predict_region_current <- left_join(predict_region_current, data.test_hosp, by = c("region", "week")) %>%
      group_by(region, week) %>% distinct()
    
    # select columns to keep
    predict_region_current <- predict_region_current %>%
      dplyr::select(week, sample_collect_week, region, one_of(true_value), region.prop, fit, se.fit, LL, UL, group_prediction)
    
    # store coef table
    coef_table$group <- i
    data_list_coefs[[i]] <- coef_table
    
    # store predictions
    predict_region_current$group <- i
    data_list_predictions[[i]] <- predict_region_current
    
    print(paste(current_position / length(dates_object$number) * 100, " percent"))
  }
  
  # unlist the data
  region_coefs <- do.call(rbind, data_list_coefs)
  region_predictions_new <- do.call(rbind, data_list_predictions)
  
  # evaluate the region predictions
  eval <- model_evaluation_function(dataframe = region_predictions_new, model_name = model_name,
                                    dataframe2 = region_coefs, true_value = "hospital_incidence")
  
  final_output <- list(region_coefs = region_coefs, region_predictions = region_predictions_new,
                       eval_df = eval)
  
}

# ------------
# DATA LOAD
# ------------

# full dataset data
data.region <- readRDS("data/data.region_weekly_2024-08-23.rds")

# use hospital admissions data from Sasha
hosp_SA <- read.csv("data/data.region.week_2024-08-02_v2.csv")

# load dates to iterate over for forecasts
date_df <- read.csv("data/9_Simple_dates.csv")

# -------------------
# DATA PROCESSING
# -------------------

# remove old hosp fields
data.region <- data.region %>%
  select(-hospitalizations, -hospital_incidence)

# merge in new hosp fields
df_new <- hosp_SA %>%
  rename(hospitalizations = Hospitalizations,
         hospital_incidence = Incidence,
         week = week_start) %>%
  select(-region_pop) %>%
  mutate(week = ymd(week)) %>%
  left_join(data.region, by = c("region", "week"))

# rename df
data.region <- df_new

# add region proporiton for incidence calc
data.region$region.prop <- (100000)/data.region$region_pop

# ---------------------------------------
# ANALYSIS 1 - FIT MODEL WITH WASTEWATER
# ---------------------------------------

# Run for the selected dates

# run for all weeks
week_test <- unique(c(data.region$week))

# create an object with a numeric sequence to keep track of the loop progress
number <- seq(1:length(week_test))
t <- as.data.frame(cbind(week_test, number))
t$week <- as.Date(t$week, origin = "1970-01-01")
t <- t %>%
  filter(week >= "2020-09-15")
t$number <- seq(1:length(t$week_test))

# Specify the model structure
# Note - the 0 or 1 for the random intercept is important for the Gaussian model, with a value of 1, output provides values < 0
model_formula <- as.formula(
  "hospital_incidence ~ 
  scale(log(sars2_weekly_lag1w)) + 
  scale(hosp_incidence_lag1w) +
  scale(sqrt(cases_lag1w))+
  ar1(date_Factor +0|region)"
)

# create copy of regional data object to send through the loop
data_weekly <- data.region

# run analysis
full_model <- hosp_eval_loop_function(model_formula = model_formula,
                                      dates_object = t,
                                      model_name = "model_3_lags",
                                      true_value = "hospital_incidence",
                                      true_count = "hospitalizations",
                                      data.test = data_weekly)

# unlist the output as separate objects in the global environment
list2env(full_model, globalenv())

# model evaluation statistics
full_model_eval <- eval_df

# model coefficients for each week
full_model_coefs <- region_coefs

# predictions from each week
full_model_predictions <- region_predictions

# check the results against the observed
ggplot(data = full_model_predictions, aes(x = fit, y = hospital_incidence)) +
  geom_point()+
  geom_abline(slope = 1)+
  labs(title = "full model - all covariates and wastewater")+
  stat_cor(method = "pearson")

# drop extra columns we do not need anymore
full_model_final <- full_model_predictions %>%
  select(-group, - group_prediction)

# rename fields to match CDC model
full_model_final <- full_model_final %>%
  rename(week_start = sample_collect_week) %>%
  mutate(week_end = week_start + days(6)) %>%
  rename(forecast_week_start = week) %>% 
  mutate(forecast_week_end = forecast_week_start + days(6)) %>%
  select(forecast_week_start, forecast_week_end, region, hospital_incidence, region.prop, fit, se.fit, LL, UL, week_start, week_end)

write.csv(full_model_final, "data/regional forecasts for evaluation_gaussian_2024-11-06.csv", row.names=FALSE)

# -----------------------------------------------------
# ANALYSIS 2 - FIT MODEL WITH HOSPITAL ADMISSIONS ONLY
# -----------------------------------------------------

# Note all covariates are removed except for hospital admissions

# run for all weeks
# create date object to loop through and add an integer sequence column to keep track of loop progress
week_test <- unique(c(data.region$week))
number <- seq(1:length(week_test))
t <- as.data.frame(cbind(week_test, number))
t$week <- as.Date(t$week, origin = "1970-01-01")

# only dates after september 15 2020 when we had continous data reporting
t <- t %>%
  filter(week >= "2020-09-15")
t$number <- seq(1:length(t$week_test))

# model formula with hospital admissions as the only predictor
model_formula <- as.formula(
  "hospital_incidence ~ 
  scale(hosp_incidence_lag1w) +
  ar1(date_Factor +0|region)"
)

# object for the for loop
data_weekly <- data.region

# run the loop
hosp_model <- hosp_eval_loop_function(model_formula = model_formula,
                                      dates_object = t,
                                      model_name = "model_3_lags",
                                      true_value = "hospital_incidence",
                                      true_count = "hospitalizations",
                                      data.test = data_weekly)

# move the lists to the global environment
list2env(hosp_model, globalenv())

# model evaluation metrics
hosp_model_eval <- eval_df

# model coefficients
hosp_model_coefs <- region_coefs

# regional predictions for each week from the hospital model
hosp_model_predictions <- region_predictions

# check the results against the observed
ggplot(data = hosp_model_predictions, aes(x = fit, y = hospital_incidence))+
  geom_point()+
  geom_abline(slope = 1)+
  labs(title = "model with hospitalizations only")+
  stat_cor(method = "pearson")

# drop extra columns we do not need
hosp_model_final <- hosp_model_predictions %>%
  select(-group, - group_prediction)

# rename columns to match the CDC model
hosp_model_final <- hosp_model_final  %>%
  rename(week_start = sample_collect_week) %>%
  mutate(week_end = week_start + days(6)) %>%
  rename(forecast_week_start = week) %>% 
  mutate(forecast_week_end = forecast_week_start + days(6)) %>%
  select(forecast_week_start, forecast_week_end, region, hospital_incidence, region.prop, fit, se.fit, LL, UL, week_start, week_end)


# save
write.csv(hosp_model_final, "data/hosp model_regional forecasts for evaluation_gaussian_2024-11-06.csv", row.names=FALSE)

#--------------------------------------------------------------
# ANALYSIS 3 - FIT MODEL WITH ALL COVARIATES EXCEPT WASTEWATER
#--------------------------------------------------------------

# Run for the selected dates

# run for all weeks
week_test <- unique(c(data.region$week))

# create an object with a numeric sequence to keep track of the loop progress
number <- seq(1:length(week_test))
t <- as.data.frame(cbind(week_test, number))
t$week <- as.Date(t$week, origin = "1970-01-01")
t <- t %>%
  filter(week >= "2020-09-15")
t$number <- seq(1:length(t$week_test))

# Specify the model structure
# Note - the 0 or 1 for the random intercept is important for the GAussian model, with a value of 1, output provides values < 0
model_formula <- as.formula(
  "hospital_incidence ~ 
  scale(hosp_incidence_lag1w) +
  scale(sqrt(cases_lag1w))+
  ar1(date_Factor +0|region)"
)

# create copy of regional data object to send through the loop
data_weekly <- data.region

# run analysis
full_model_minus_ww <- hosp_eval_loop_function(model_formula = model_formula,
                                      dates_object = t,
                                      model_name = "model_3_lags",
                                      true_value = "hospital_incidence",
                                      true_count = "hospitalizations",
                                      data.test = data_weekly)

# unlist the output as separate objects in the global environment
list2env(full_model_minus_ww, globalenv())

# model evaluation statistics
full_model_m_ww_eval <- eval_df

# model coefficients for each week
full_model_m_ww_coefs <- region_coefs

# predictions from each week
full_model_m_ww_predictions <- region_predictions

# check the results against the observed
ggplot(data = full_model_m_ww_predictions, aes(x = fit, y = hospital_incidence))+
  geom_point()+
  geom_abline(slope = 1)+
  labs(title = "full model minus wastewater")+
  stat_cor(method = "pearson")

# drop extra columns we do not need anymore
full_model_final_m_ww <- full_model_m_ww_predictions %>%
  select(-group, - group_prediction)

# rename fields to match CDC model
full_model_final_m_ww <- full_model_final_m_ww %>%
  rename(week_start = sample_collect_week) %>%
  mutate(week_end = week_start + days(6)) %>%
  rename(forecast_week_start = week) %>% 
  mutate(forecast_week_end = forecast_week_start + days(6)) %>%
  select(forecast_week_start, forecast_week_end, region, hospital_incidence, region.prop, fit, se.fit, LL, UL, week_start, week_end)

# save
write.csv(full_model_final_m_ww, "data/full model minus wastewater_regional forecasts for evaluation_gaussian_2025-02-28.csv", row.names=FALSE)
