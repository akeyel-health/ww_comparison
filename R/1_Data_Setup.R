# Supplement to: "A comparison of two forecasting models for COVID-19
#                 hospitalizations using wastewater concentration data"

# Code written by Alexander Keyel <alexander.keyel@health.ny.gov>

# Set up weekly data set and daily interpolated data set from the weekly aggregate
library(lubridate)

# Function Index
# Run.Data.Setup is a function to take data from the input to the final set of outputs
# day.fill is a custom function to fill in NA values to reduce bias and irregularity in the data set

#' Set up some initial data files from a file containing human hospitalizations.
#' 
#' First, the daily hospitalization file has some basic quality control applied,
#' and fields for week are added.
#' Second, a data frame for joining region and regional population is created
#' Third, the daily data are aggregated to a weekly scale
#' Fourth, the weekly data are interpolated to the daily time scale. This
#' is to simulate a future in which daily data are not provided, and the CDC CFA
#' model must be run from weekly data.
#' Output files will only be created if they do not already exist.
#' 
#' @param step1.input The input daily hospitalization file
#' @param step1.outputs The file names for the four outputs to be generated,
#' in the order listed in the description above
#' @param week.baseline The first numerical date of the week to use as a baseline
#' This rescales weeks to be 0 for the baseline week. This is an arbitrary
#' choice for convenience, and should not affect the statistical outcome.
#' 
Run.Data.Setup = function(step1.input, step1.outputs, week.baseline = 18343){
  
  refilled.data = step1.outputs[1]
  QC.data = step1.outputs[2]
  week.data = step1.outputs[3]
  pop.data = step1.outputs[4]
  daily.interpolated = step1.outputs[5]
  week.lookup.file = step1.outputs[6]

  # Correct NA issue in input data file and compile a weekly data set to use for future analysis
  if (!file.exists(refilled.data)){
    hosp.df = read.csv(step1.input)
    hosp.df = hosp.df[order(hosp.df$NumDate), ] # Put in date order
    hosp.df = hosp.df[order(hosp.df$region), ]  # Now put in region order. Should now be sorted by date and region.
    
    # Switch to a reduced data set, to make sure non-updated columns don't piggy-back into the data set by accident
    keep.cols = c("date", "NumDate", "region", "region_Total.New.Admissions.Reported", "region_pop")
    hosp.df2 = hosp.df[ , keep.cols]
    
    # Check for duplicate dates
    hosp.df2$region_date = sprintf("%s_%s", hosp.df2$region, hosp.df2$date)
    test = hosp.df2[duplicated(hosp.df2$region_date), ] # No duplicate dates within the data set
    
    # Drop NA's for NumDate
    hosp.df2 = hosp.df2[!is.na(hosp.df2$NumDate), ]
    # Drop NA's from region
    hosp.df2 = hosp.df2[!is.na(hosp.df2$region), ]
    
    regions = unique(hosp.df2$region)
    
    # Loop through regions and fill
    for (region in regions){
      target.field = "region_Total.New.Admissions.Reported"
      region.df = hosp.df2[hosp.df2$region == region, ]
      region.fill = day.fill(region.df, target.field)
      
      # Add 7-day smooth
      #region.fill$NewHosp.7avg =  zoo::rollapply(region.fill$NewHosp2, 7, mean, fill = NA, align = 'right')
      
      
      # Create a new data frame with the filled results
      if (region == regions[1]){
        hosp.df3 = region.fill
      }else{
        hosp.df3 = rbind(hosp.df3, region.fill)
      }
    }
    write.csv(hosp.df3, refilled.data,
              row.names = FALSE)
  }
  
  # Check that the QC'd hosp.df data object exists
  if (!file.exists(QC.data)){
    initial.df = read.csv(refilled.data)
    initial.df$date = as.Date(initial.df$date)
    
    # Assign week index
    initial.df$WeekIndex = floor((initial.df$NumDate - week.baseline) / 7)
    # Add EpiDay
    initial.df$EpiDay = lubridate::wday(initial.df$date)
    
    initial.df$region_date = sprintf("%s_%s", initial.df$region, initial.df$date)    
    initial.df$Hospitalizations = initial.df$NewHosp2
    
    # Pull just selected columns for export
    hosp.df = initial.df[ , c("date", "NumDate", "region", "region_pop",           
                              "region_date", "Hospitalizations", 
                              "EpiDay", "WeekIndex")]
    
    hosp.df = hosp.df[order(hosp.df$NumDate), ]
    hosp.df = hosp.df[order(hosp.df$region), ]
    
    write.csv(hosp.df, QC.data, row.names = FALSE)
    # This version will be missing two columns that are in the analysis version
    # these were dropped because they were not needed, but I kept using
    # the previously generated file.
  }
  
  
  # Create the pop.df data object
  if (!file.exists(pop.data)){
    hosp.df = read.csv(QC.data)
    pop.df = aggregate(hosp.df$region_pop, by = list(hosp.df$region), mean, na.rm = TRUE) # All are the same, so this will make a region x population table for merging
    colnames(pop.df) = c('region', 'pop_size')
    write.csv(pop.df, pop.data, row.names = FALSE)
  }
  
  
  # Create the weekly data object
  if (!file.exists(week.data)){
    hosp.df = read.csv(QC.data)
    pop.df = read.csv(pop.data)
    
    # Aggregate by week index
    week.df = aggregate(hosp.df$Hospitalizations, by = list(hosp.df$region, hosp.df$WeekIndex),
                        sum)
    colnames(week.df) = c("region", "WeekIndex", "Hospitalizations")
    week.df = merge(week.df, pop.df, by = 'region', all.x = TRUE) # But shouldn't be any NA's
    colnames(week.df)[4] = 'region_pop'
    week.df$Incidence = week.df$Hospitalizations / week.df$region_pop * 100000
    
    hosp.df$count = 1
    count.df = aggregate(hosp.df$count, by = list(hosp.df$region, hosp.df$WeekIndex), sum)
    colnames(count.df) = c("region", "WeekIndex", "count")
    
    # Create a date aggregate by week index to get the last date of data
    date.add = aggregate(hosp.df$NumDate, by = list(hosp.df$region, hosp.df$WeekIndex), max) # Get maximum numeric date associated with the week
    colnames(date.add) = c("region", "WeekIndex", "NumDate")
    
    week.df = merge(week.df, date.add, by = c('region', 'WeekIndex'), all.x = TRUE) # Again, shouldn't need the all.x
    week.df$Date = as.Date(week.df$NumDate)
    
    week.df = merge(week.df, count.df, by = c('region', 'WeekIndex'), all.x = TRUE)
    week.df = week.df[week.df$count == 7, ] # Drop partial weeks
    # Remove the now-extraneous column
    week.df$count = NULL
    
    # Re-order column names to match data frame I'm re-creating for comparison purposes
    week.df = week.df[ ,c("WeekIndex", 'region', 'region_pop', "Hospitalizations", "Incidence", "NumDate", "Date")]
    week.df = week.df[order(week.df$WeekIndex, week.df$region), ]
    
    # Output the aggregated hospitalization data
    write.csv(week.df, week.data, row.names = FALSE)
  }
  
  ## Read in week index for evaluation purposes
  
  if (!file.exists(week.lookup.file)){
    # For joining weeks to the interpolated data
    # Consolidate to make it a one-to-one join, not a many-to-many join!
    week.join.df = read.csv("data/data.region_2024-08-02.csv")
    week.join.df2 = aggregate(week.join.df$WeekIndex, by = list(week.join.df$NumDate), mean, na.rm = TRUE)
    colnames(week.join.df2) = c("NumDate", "WeekIndex")
    write.csv(week.join.df2, file = week.lookup.file, row.names = FALSE)
  }
  
  # Create the daily interpolated data set from the weekly data set
  if (!file.exists(daily.interpolated)){
    week.df = read.csv(week.data)
    
    # Split out by region, calculate daily cases, then re-merge into a single data frame.
    regions = unique(week.df$region)
    
    for (region in regions){
      week.region.df = week.df[week.df$region == region, ]
      
      daily.region.df = data.frame(region = region, NumDate = seq(min(week.region.df$NumDate - 6), max(week.region.df$NumDate))) # Switch to distributing integer cases means first week can be back-allocated
      daily.region.df$Date = as.Date(daily.region.df$NumDate)
      daily.region.df$Hospitalizations = 0
      
      # Loop through weeks in week.region.df
      for (i in 1:nrow(week.region.df)){
        
        this.week = week.region.df$Hospitalizations[i]
        daily.cases = floor(this.week / 7)
        remainder = this.week %% 7
        
        # Assign cases to daily hospitalizations
        case.start.index = (i-1) * 7 + 1 
        case.end.index = (i-1) * 7 + 7
        daily.region.df$Hospitalizations[case.start.index:case.end.index] = daily.cases
        
        # i == 1 can't tell if increasing or decreasing, assume increasing, because early in pandemic.
        if (remainder != 0){
          if (i == 1){
            direction = 'increasing'
          }else{
            difference = this.week - week.region.df$Hospitalizations[(i-1)]
            # If the absolute value is the same, it is positive, and that means increasing trend. Otherwise decreasing
            # If it is 0, it will also be assigned increasing, which seems as good a solution as any.
            if (difference == abs(difference)){
              direction = 'increasing'
            }else{
              direction = 'decreasing'
            }
          }
          
          if (direction == 'increasing'){
            # If cases are increasing, add extra cases to the end of the week.
            add.index = case.end.index
            last.add.index = case.end.index - remainder + 1 # +1 is to be inclusive of the end index
          }
          if (direction == 'decreasing'){
            add.index = case.start.index
            last.add.index = case.start.index + remainder - 1 # -1 is to be inclusive of the start index
          }
          for (j in add.index:last.add.index){
            daily.region.df$Hospitalizations[j] = daily.region.df$Hospitalizations[j] + 1 # Add 1 to spread the remainder out across the week
          }
        }
      }
      
      if (region == regions[1]){
        daily.df = daily.region.df
      }else{
        daily.df = rbind(daily.df, daily.region.df)
      }
    }
    write.csv(daily.df, daily.interpolated, row.names = FALSE)
  }  
}


#' Fill in missing days
#' 
#' 
day.fill = function(ny.df, target.field){
  
  # Check that there are no missing dates to break the fill-in procedure
  if (paste(ny.df$NumDate,collapse = "") != paste(seq(min(ny.df$NumDate), max(ny.df$NumDate)), collapse = "")){
    stop("Missing dates!!!")
  }
  
  # Adjust the day of the week based on known NumDate/Day of week relationship
  # 19827 = Sunday, = 2 # Check 18322 = 2 = Sunday, so looks like code worked!
  ny.df$Day = ny.df$NumDate %% 7 - 1
  ny.df$Day[ny.df$Day == 0] = 7 # Wrap around to other part of the week
  ny.df$Day[ny.df$Day == -1] = 6 # Wrap around to otherp art of the week
  
  ny.df$NewHospitalized = ny.df[[target.field]] # Easier to create a duplicate column than rename downstream code!
  ny.df$NewHosp2 = ny.df[[target.field]]
  
  # Sometimes there was a holiday...
  for (i in 1:(nrow(ny.df) -1)){
    day = ny.df$Day[i]
    
    if (is.na(ny.df$NewHosp2[i]) & !is.na(ny.df$NewHosp2[i + 1])){
      # Pull from next day and divide by 2
      ny.df$NewHosp2[i] = floor(ny.df$NewHospitalized[i + 1] / 2)
      ny.df$NewHosp2[i + 1] = floor(ny.df$NewHospitalized[i + 1] / 2) + (ny.df$NewHospitalized[i + 1] %% 2)
    }
  }
  
  for (i in 1:nrow(ny.df)){
    # Check if it is a Saturday and NA
    day = ny.df$Day[i]
    
    if (day == 1 & is.na(ny.df$NewHosp2[i])){
      
      # Pull from next Monday divided by 3
      ny.df$NewHosp2[i] = floor(ny.df$NewHospitalized[i + 2] / 3)
      ny.df$NewHosp2[i + 1] = floor(ny.df$NewHospitalized[i + 2] / 3)
      ny.df$NewHosp2[i + 2] = floor(ny.df$NewHospitalized[i + 2] / 3) + (ny.df$NewHospitalized[i + 2] %% 3)
    }
  }
  
  # Sometimes the cases were reported on Tuesday
  for (i in 1:nrow(ny.df)){
    day = ny.df$Day[i]
    
    if (day == 3 & is.na(ny.df$NewHosp2[i])){
      # Pull from next Tuesday divided by 4 (still put the remainder on Monday??)
      ny.df$NewHosp2[i] = floor(ny.df$NewHospitalized[i + 1] / 4) + (ny.df$NewHospitalized[i + 1] %% 4)
      ny.df$NewHosp2[i + 1] = floor(ny.df$NewHospitalized[i + 1] / 4)
      ny.df$NewHosp2[i - 1] = floor(ny.df$NewHospitalized[i + 1] / 4) 
      ny.df$NewHosp2[i - 2] = floor(ny.df$NewHospitalized[i + 1] / 4) 
    }
  }
  
  # One-off patch for two weird spots (Easter/Good Friday?)
  for (i in 1:nrow(ny.df)){
    num.day = ny.df$NumDate[i]
    if (num.day == 19097 | num.day == 19307){
      ny.df$NewHosp2[i] = floor(ny.df$NewHospitalized[i + 3] / 4) + (ny.df$NewHospitalized[i + 3] %% 4)
      ny.df$NewHosp2[i + 1] = floor(ny.df$NewHospitalized[i + 3] / 4)
      ny.df$NewHosp2[i + 2] = floor(ny.df$NewHospitalized[i + 3] / 4)
      ny.df$NewHosp2[i + 3] = floor(ny.df$NewHospitalized[i + 3] / 4)
    }
  }
  
  return(ny.df)
}

