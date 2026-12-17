# Supplement to: "A comparison of two forecasting models for COVID-19
#                 hospitalizations using wastewater concentration data"

# Code Author: Alexander Keyel <alexander.keyel@health.ny.gov>

# This file contains functions used by 11A_Make_Manuscript_Figures.R
# To find a particular function, use find (ctrl + f) to search for it.
# Some functions may no longer be used.

library(ggplot2)
library(tidyr)
library(dplyr)


#' @param data.long data in long format
#' @param in.letter The letter to add for the plot's panel (removed 2026-02-24; split into separate figs)
#'
generate.overview.fig = function(data.long, cbbPalette, in.letter, my.title){ # , 

  data.long$model2 = sprintf("%s %s", data.long$model, data.long$has_ww)
  
  bar = aggregate(data.long$CRPS, by = list(data.long$model2), mean)
  colnames(bar) = c("Model", "Mean_CRPS")
  
  bar.sd = aggregate(data.long$CRPS, by = list(data.long$model2), sd)
  colnames(bar.sd) = c("Model", "SD_CRPS")
  
  n = nrow(data.long) / length(unique(data.long$model2))
  bar.sd$SE_CRPS = bar.sd$SD_CRPS / sqrt(n)
  
  bar = merge(bar, bar.sd, by = "Model")
  
  bar$Sort = c(4,3,5,6,7,2,1)
  bar$Model = gsub("wwinference", "wwinf", bar$Model)
  bar$Model = gsub("TRUE", "+ww", bar$Model)
  bar$Model = gsub("FALSE", "-ww", bar$Model)
  bar$Model = gsub("glmm_ww_only", "ww only", bar$Model)
  
  bar$Mean_CRPS = as.numeric(bar$Mean_CRPS)
  bar$SD_CRPS = as.numeric(bar$SD_CRPS)
  bar$SE_CRPS = as.numeric(bar$SE_CRPS)
  
  # Plot as 6 bars on a bar chart: wwinference with ww, wwinference w/o ww, glmm w/ww, glmm w/o and null1 and null2
  # Color order is not bar order - needs to be in Sort order above to match to the bars
  key.fig = ggplot(data = bar, aes(x = reorder(Model, Sort), y = Mean_CRPS))+
    geom_bar(stat = 'identity',
             #fill = c('dodgerblue3', 'skyblue', 'gray80', 'gray60', 'firebrick4', 'chartreuse4')) +
             fill = c(cbbPalette[4], cbbPalette[3], cbbPalette[7], cbbPalette[5], cbbPalette[6], cbbPalette[2], cbbPalette[1])) + 
    geom_errorbar(aes(ymin = Mean_CRPS - SE_CRPS, ymax = Mean_CRPS + SE_CRPS),
                  width = 0.4) +
    xlab("Model") + 
    ylab("Mean CRPS") + 
    labs(tag = in.letter, title = my.title) + 
    theme(text = element_text(size = 20),
          axis.text.x = element_text(angle = 90, vjust = 0.3),
          plot.tag = element_text()) #, hjust = 1
  return(key.fig)
}


plot.ww_vs_not = function(data.long, out.pdf){
  data.long = data.long[order(data.long$forecast_date), ]

  pdf(out.pdf)
  regions = unique(data.long$region)
  for (i in 1:length(regions)){
    subset = data.long[data.long$region == regions[i], ]
    dl1 = subset[subset$model == 'wwinference' & subset$has_ww == TRUE, ]
    dl2 = subset[subset$model == 'wwinference' & subset$has_ww == FALSE, ]
    dl3 = subset[subset$model == 'glmm' & subset$has_ww == TRUE, ]
    dl4 = subset[subset$model == 'glmm' & subset$has_ww == FALSE, ]
    
    par(mfrow = (c(2,1)))
    par(mar = c(0,4,0,4))
    par(oma = c(4,0,2,0))
    
    # Panel 1
    plot(as.Date(dl1$forecast_date), dl1$CRPS, col = 'white',
         xlim = c(18530, 19835), ylim = c(0,max(subset$CRPS)),
         xaxt = 'n', xlab = "", ylab = "CRPS")
    lines(as.Date(dl1$forecast_date), dl1$CRPS, col = 'chartreuse4', lty = 1)
    lines(as.Date(dl2$forecast_date), dl2$CRPS, col = 'firebrick4', lty = 2)
    mtext(regions[i], line = -2)
    
    # Panel 2
    plot(as.Date(dl3$forecast_date), dl3$CRPS, col = 'white', 
         xlim = c(18530, 19835), ylim = c(0,max(subset$CRPS)),
         xlab = "Date", ylab = "CRPS")
    lines(as.Date(dl3$forecast_date), dl3$CRPS, col = 'skyblue', lty = 1)
    lines(as.Date(dl4$forecast_date), dl4$CRPS, col = 'dodgerblue4', lty = 2)

  }
  dev.off()
}

#' Original version
#' 
#' Converted to ggplot format to make it compatible with gridArrange for
#' improved data layout.
#' 
plot.ww_vs_not.by.region.date.original = function(data.long, out.tif){
  data.long = data.long[order(data.long$forecast_date), ]
  col.vec = c('chartreuse4', 'firebrick4', 'skyblue', 'dodgerblue4')
  sort.vec = c(4,2,3,1)
  
  tiff(filename = out.tif,
       height = 1800, width = 3600, res = c(300), compression = c('lzw'))
  par(mfrow = c(1,2))
  par(oma = c(0,0,2,2))
  par(mar = c(8,4,0,0))
  
  # Panel 1
  crps.mean = aggregate(data.long$CRPS, by = list(data.long$region, data.long$model, data.long$has_ww),
                        mean)
  crps.sd = aggregate(data.long$CRPS, by = list(data.long$region, data.long$model, data.long$has_ww),
                        sd)
  # Get count for calculating standard error
  data.long$count = 1
  crps.n = aggregate(data.long$count, by = list(data.long$region, data.long$model, data.long$has_ww),
                     sum)
  
  colnames(crps.mean) = c('region', 'model', 'ww', 'CRPS_mean')
  colnames(crps.sd) = c('region', 'model', 'ww', 'CRPS_sd')
  colnames(crps.n) = c('region', 'model', 'ww', 'CRPS_N')
  crps.mean$model_ww = sprintf("%s_%s", crps.mean$model, crps.mean$ww)
  crps.sd$model_ww = sprintf("%s_%s", crps.sd$model, crps.sd$ww)
  crps.mean$model = NULL; crps.mean$ww = NULL; crps.sd$model = NULL; crps.sd$ww = NULL
  
  crps.mean.wide = tidyr::pivot_wider(crps.mean, names_from = region, values_from = CRPS_mean)
  crps.mean.wide = crps.mean.wide[!crps.mean.wide$model_ww %in% c("null1_FALSE", "null2_FALSE"), ]
  # Control plot order
  crps.mean.wide$sort = sort.vec
  crps.mean.wide = crps.mean.wide[order(crps.mean.wide$sort), ]
  crps.mean.wide$sort = NULL
  crps.sd.wide = tidyr::pivot_wider(crps.sd, names_from = region, values_from = CRPS_sd)
  crps.sd.wide = crps.sd.wide[!crps.sd.wide$model_ww %in% c("null1_FALSE", "null2_FALSE"), ]
  crps.sd.wide$sort = sort.vec #c(4,2,3,1)
  crps.sd.wide = crps.sd.wide[order(crps.sd.wide$sort), ]
  crps.sd.wide$sort = NULL
  
  crps.n$model_ww = sprintf("%s_%s", crps.n$model, crps.n$ww)
  crps.n$model = NULL; crps.n$ww = NULL
  crps.n.wide = tidyr::pivot_wider(crps.n, names_from = region, values_from = CRPS_N)
  crps.n.wide = crps.n.wide[!crps.n.wide$model_ww %in% c("null1_FALSE", "null2_FALSE"), ]
  crps.n.wide$sort = sort.vec #c(4,2,3,1)
  crps.n.wide = crps.n.wide[order(crps.n.wide$sort), ]
  crps.n.wide$sort = NULL
  
  crps.se.wide = as.matrix(crps.sd.wide[ ,2:ncol(crps.sd.wide)]) /
    sqrt(as.matrix(crps.n.wide[ ,2:ncol(crps.n.wide)]))
  
  # Calculate error bars before plotting, to fix upper y-lim
  y1 = as.matrix(crps.mean.wide[ ,2:ncol(crps.mean.wide)])
  y2 = as.matrix(crps.mean.wide[ ,2:ncol(crps.mean.wide)]) + crps.se.wide
  y3 = as.matrix(crps.mean.wide[ ,2:ncol(crps.mean.wide)]) - crps.se.wide
  y.limits = c(min(y3,0), max(y2))
  
  # warning("Double-check plotted results for accuracy") # Plot spot-checked for accuracy on 2025-06-24
  x = barplot(as.matrix(crps.mean.wide[ ,2:ncol(crps.mean.wide)]), beside = TRUE,
              las = 2, col = col.vec, ylab = "CRPS",
              ylim = y.limits)
  # Convert TRUE/FALSE to ww+/ww- for clarity
  legend.label = gsub("_", " ", crps.mean.wide$model_ww)
  legend.label = gsub("TRUE", "ww+", legend.label)
  legend.label = gsub("FALSE", "ww-", legend.label)
  legend(par('usr')[1], par('usr')[4], legend = legend.label,
            fill = col.vec, xpd = NA) # + 0.02
  
  # Add error bars
  arrows(x, y1, x, y2, angle = 90, length = 0.05)
  arrows(x, y1, x, y3, angle = 90, length = 0.05)
  
  # Panel 2
  subset = data.long[data.long$region == "Long Island", ]
  subset = subset[subset$model %in% c('wwinference', 'glmm'), ]
  dl1 = subset[subset$model == 'wwinference' & subset$has_ww == TRUE, ]
  dl2 = subset[subset$model == 'wwinference' & subset$has_ww == FALSE, ]
  dl3 = subset[subset$model == 'glmm' & subset$has_ww == TRUE, ]
  dl4 = subset[subset$model == 'glmm' & subset$has_ww == FALSE, ]

  plot(as.Date(dl1$forecast_date), dl1$CRPS, col = 'white',
       xlim = c(18530, 19835), ylim = c(min(subset$CRPS),max(subset$CRPS)),
       xlab = "Date", ylab = "CRPS")
  lines(as.Date(dl1$forecast_date), dl1$CRPS, col = 'chartreuse4', lty = 1, lwd = 6)
  lines(as.Date(dl2$forecast_date), dl2$CRPS, col = 'firebrick4', lty = 2, lwd = 4)
  lines(as.Date(dl3$forecast_date), dl3$CRPS, col = 'skyblue', lty = 5, lwd = 4)
  lines(as.Date(dl4$forecast_date), dl4$CRPS, col = 'dodgerblue4', lty = 3, lwd = 4)
  legend(19310, par('usr')[4], legend = c("wwinference +ww", "wwinference -ww", "glmm +ww", "glmm -ww"),
         lty = c(1,2,5,3), col = col.vec,
         lwd = c(6,4,4,4))
  mtext("Long Island", line = 0.5)
  
  dev.off()
}

#' Plot model CRPS vs Region with error bars
plot.ww_vs_not.by.region = function(data.long){
  data.long = data.long[order(data.long$forecast_date), ]
  col.vec = c('chartreuse4', 'firebrick4', 'skyblue', 'dodgerblue4')
  sort.vec = c(4,2,3,1)
  
  # Panel 1
  crps.mean = aggregate(data.long$CRPS, by = list(data.long$region, data.long$model, data.long$has_ww),
                        mean)
  crps.sd = aggregate(data.long$CRPS, by = list(data.long$region, data.long$model, data.long$has_ww),
                      sd)
  # Get count for calculating standard error
  data.long$count = 1
  crps.n = aggregate(data.long$count, by = list(data.long$region, data.long$model, data.long$has_ww),
                     sum)
  
  colnames(crps.mean) = c('region', 'model', 'ww', 'CRPS_mean')
  colnames(crps.sd) = c('region', 'model', 'ww', 'CRPS_sd')
  colnames(crps.n) = c('region', 'model', 'ww', 'CRPS_N')
  crps.mean$model_ww = sprintf("%s_%s", crps.mean$model, crps.mean$ww)
  crps.sd$model_ww = sprintf("%s_%s", crps.sd$model, crps.sd$ww)
  crps.mean$model = NULL; crps.mean$ww = NULL; crps.sd$model = NULL; crps.sd$ww = NULL
  
  crps.mean.wide = tidyr::pivot_wider(crps.mean, names_from = region, values_from = CRPS_mean)
  crps.mean.wide = crps.mean.wide[!crps.mean.wide$model_ww %in% c("null1_FALSE", "null2_FALSE"), ]
  # Control plot order
  crps.mean.wide$sort = sort.vec
  crps.mean.wide = crps.mean.wide[order(crps.mean.wide$sort), ]
  crps.mean.wide$sort = NULL
  crps.sd.wide = tidyr::pivot_wider(crps.sd, names_from = region, values_from = CRPS_sd)
  crps.sd.wide = crps.sd.wide[!crps.sd.wide$model_ww %in% c("null1_FALSE", "null2_FALSE"), ]
  crps.sd.wide$sort = sort.vec #c(4,2,3,1)
  crps.sd.wide = crps.sd.wide[order(crps.sd.wide$sort), ]
  crps.sd.wide$sort = NULL
  
  crps.n$model_ww = sprintf("%s_%s", crps.n$model, crps.n$ww)
  crps.n$model = NULL; crps.n$ww = NULL
  crps.n.wide = tidyr::pivot_wider(crps.n, names_from = region, values_from = CRPS_N)
  crps.n.wide = crps.n.wide[!crps.n.wide$model_ww %in% c("null1_FALSE", "null2_FALSE"), ]
  crps.n.wide$sort = sort.vec #c(4,2,3,1)
  crps.n.wide = crps.n.wide[order(crps.n.wide$sort), ]
  crps.n.wide$sort = NULL
  
  crps.se.wide = as.matrix(crps.sd.wide[ ,2:ncol(crps.sd.wide)]) /
    sqrt(as.matrix(crps.n.wide[ ,2:ncol(crps.n.wide)]))
  
  # Calculate error bars before plotting, to fix upper y-lim
  y1 = as.matrix(crps.mean.wide[ ,2:ncol(crps.mean.wide)])
  y2 = as.matrix(crps.mean.wide[ ,2:ncol(crps.mean.wide)]) + crps.se.wide
  y3 = as.matrix(crps.mean.wide[ ,2:ncol(crps.mean.wide)]) - crps.se.wide
  y.limits = c(min(y3,0), max(y2))
  
  # warning("Double-check plotted results for accuracy") # Plot spot-checked for accuracy on 2025-06-24
  x = barplot(as.matrix(crps.mean.wide[ ,2:ncol(crps.mean.wide)]), beside = TRUE,
              las = 2, col = col.vec, ylab = "CRPS",
              ylim = y.limits)
  # Convert TRUE/FALSE to ww+/ww- for clarity
  legend.label = gsub("_", " ", crps.mean.wide$model_ww)
  legend.label = gsub("TRUE", "ww+", legend.label)
  legend.label = gsub("FALSE", "ww-", legend.label)
  legend(par('usr')[1], par('usr')[4], legend = legend.label,
         fill = col.vec, xpd = NA) # + 0.02
  
  # Add error bars
  arrows(x, y1, x, y2, angle = 90, length = 0.05)
  arrows(x, y1, x, y3, angle = 90, length = 0.05)
  return(out.plot) 
}

#' Plot model CRPS vs Region with error bars
plot.ww_vs_not.by.region.ggplot = function(data.long, cbbPalette, tag.letter){ #scale = 'ln'
  data.long = data.long[order(data.long$forecast_date), ]
  #col.vec = cbbPalette[1:4] # c('chartreuse4', 'firebrick4', 'skyblue', 'dodgerblue4')
  sort.vec = c(4,2,3,1)
  
  crps.mean = aggregate(data.long$CRPS, by = list(data.long$region, data.long$model, data.long$has_ww),
                        mean)
  crps.sd = aggregate(data.long$CRPS, by = list(data.long$region, data.long$model, data.long$has_ww),
                      sd)
  # Get count for calculating standard error
  data.long$count = 1
  crps.n = aggregate(data.long$count, by = list(data.long$region, data.long$model, data.long$has_ww),
                     sum)
  
  colnames(crps.mean) = c('region', 'model', 'ww', 'CRPS_mean')
  colnames(crps.sd) = c('region', 'model', 'ww', 'CRPS_sd')
  colnames(crps.n) = c('region', 'model', 'ww', 'CRPS_N')
  crps.mean$model_ww = sprintf("%s %s", crps.mean$model, crps.mean$ww)
  crps.sd$model_ww = sprintf("%s %s", crps.sd$model, crps.sd$ww)
  crps.n$model_ww = sprintf("%s %s", crps.n$model, crps.n$ww)
  
  crps.mean$model = NULL; crps.mean$ww = NULL; crps.sd$model = NULL; crps.sd$ww = NULL
  crps.n$model = NULL; crps.n$ww = NULL
  
  crps.agg = merge(crps.mean, crps.sd, by = c('region', 'model_ww'), all.x = TRUE)
  crps.agg = merge(crps.agg, crps.n, by = c('region', 'model_ww'), all.x = TRUE)
  crps.agg$lower_se = crps.agg$CRPS_mean - (crps.agg$CRPS_sd / sqrt(crps.agg$CRPS_N)) #*1.96
  crps.agg$upper_se = crps.agg$CRPS_mean + (crps.agg$CRPS_sd / sqrt(crps.agg$CRPS_N)) #*1.96
  
  # Drop null models
  crps.agg = crps.agg[crps.agg$model_ww %in% c("glmm FALSE", "glmm TRUE", "wwinference FALSE", "wwinference TRUE"), ]
  
  # Rename TRUE / FALSE as ww+ and ww- to be consistent with other plots
  crps.agg$model_ww = gsub("TRUE", "ww+", crps.agg$model_ww)
  crps.agg$model_ww = gsub("FALSE", "ww-", crps.agg$model_ww)
  
  crps.agg$model_ww = factor(crps.agg$model_ww, levels = c('wwinference ww+',
                                                           "wwinference ww-",
                                                           "glmm ww+",
                                                           'glmm ww-'))
  
  out.plot = ggplot(data =crps.agg, aes(x = region, y = CRPS_mean, fill = model_ww)) +
    geom_bar(stat = 'identity', position = 'dodge') + 
    scale_fill_manual(values = c('wwinference ww+' = cbbPalette[1], # "chartreuse4",
                                  "wwinference ww-" = cbbPalette[2], #  'firebrick4',
                                  "glmm ww+" = cbbPalette[3], # 'skyblue',
                                  'glmm ww-' = cbbPalette[4])) + # 'dodgerblue4')) + 
    geom_errorbar(aes(min = lower_se, max = upper_se), stat = 'identity', position = 'dodge') +
    theme(axis.text.x = element_text(angle=45, vjust = 1, hjust = 1)) + 
    ylab("mean CRPS") +
    theme(legend.position = 'top')  # Moved to top to match other plots stylistically
    out.plot$labels$fill = "Model"
    
    #if (scale == 'ln'){
    out.plot = out.plot + 
      labs(tag = sprintf("%s.", tag.letter)) + 
        theme(plot.tag = element_text())
    #}
  
  #out.plot

  # warning("Double-check plotted results for accuracy") # Checked against prior plot on 2025-07-10
  
  return(out.plot) 
}

  
#' Plot model CRPS vs Time with error bars
plot.ww_vs_not.example = function(data.long, focal.region, cbbPalette,
                                  font.size){
  data.long = data.long[order(data.long$forecast_date), ]
  data.long$forecast_date_df = as.Date(data.long$forecast_date)
  #col.vec = cbbPalette[1:4] # c('chartreuse4', 'firebrick4', 'skyblue', 'dodgerblue4')
  sort.vec = c(4,2,3,1)
  
  
  subset = data.long[data.long$region == focal.region, ]
  subset = subset[subset$model %in% c('wwinference', 'glmm'), ]
  subset$model_set = sprintf("%s %s", subset$model, subset$has_ww)
  #dl1 = subset[subset$model == 'wwinference' & subset$has_ww == TRUE, ]
  #dl2 = subset[subset$model == 'wwinference' & subset$has_ww == FALSE, ]
  #dl3 = subset[subset$model == 'glmm' & subset$has_ww == TRUE, ]
  #dl4 = subset[subset$model == 'glmm' & subset$has_ww == FALSE, ]
  
  # Adjust to switch to ww+ and ww- instead of TRUE and FALSE
  subset$model_set = gsub('TRUE', "ww+", subset$model_set)
  subset$model_set = gsub('FALSE', "ww-", subset$model_set)
  subset$has_ww = gsub("TRUE", "ww+", subset$has_ww)
  subset$has_ww = gsub("FALSE", "ww-", subset$has_ww)
  
  subset$model_set = factor(subset$model_set,
                            levels = c("wwinference ww+", "wwinference ww-",
                                       "glmm ww+", "glmm ww-"))
  subset$has_ww = factor(subset$has_ww, levels = c("ww+", "ww-"))
  out.plot = ggplot(data = subset, aes(x = forecast_date_df, y = CRPS, color = model_set,
                                       linetype = model_set)) + # Trying changing has_ww to model_set for line type to see if it is more grayscale friendly
    geom_line(linewidth = 2) + 
    scale_color_manual(values = c('wwinference ww+' = cbbPalette[1], # 'chartreuse4',
                                  'wwinference ww-' = cbbPalette[2], # 'firebrick4',
                                  'glmm ww+' = cbbPalette[3], # 'skyblue',
                                  'glmm ww-' = cbbPalette[4])) + # 'dodgerblue4')) +
    scale_linetype_manual(values = c('wwinference ww+' = 'longdash',
                                     'wwinference ww-' = 'dotted',
                                     'glmm ww+' = 'solid',
                                     'glmm ww-' = 'twodash')) +
    xlab("Date") +
    labs(title = focal.region) + 
    labs(tag = sprintf("%s.", letters[1])) + 
    theme(plot.tag = element_text()) + 
    theme(axis.text = element_text(size = font.size), axis.title = element_text(size = font.size)) +
    theme(plot.title = element_text(hjust = 0.5)) + 
    theme(legend.position = 'top')  # Needs to not be right/left to get the x-axis to match the hospitalization plot
  out.plot$labels$colour = "Model"
  out.plot$labels$linetype = "Model"
  
  out.plot

  return(out.plot)
}


#' Explore patterns of CRPS relative to predictor variables using x-y scatter plots
#' 
#' 
xy.scatter.explore = function(data.long.ns, cbbPalette, out.file, label){
  
  subset = data.long.ns[data.long.ns$model %in% c('glmm', 'wwinference'), ]
  
  tiff(filename = out.file,
       height = 2400, width = 2400, res = c(300), compression = c('lzw'))

  par(mfrow = c(2,1))
  par(mar = c(4,4,1,0))
  par(oma = c(0,0,1,2))
  
  # Jitter population size for plotting. Also color code, as above
  subset$log_pop_size = log(subset$pop_size, 10)
  subset$log_pop_size_jitter = subset$log_pop_size 
  # wwinference has_ww FALSE is un-adjusted
  
  # set wwinference ww+ as left most
  subset$log_pop_size_jitter[subset$model == "wwinference" & subset$has_ww == TRUE] = 
    subset$log_pop_size_jitter[subset$model == "wwinference" & subset$has_ww == TRUE] - 0.01
  
  subset$log_pop_size_jitter[subset$model == "glmm" & subset$has_ww == TRUE] = 
    subset$log_pop_size_jitter[subset$model == "glmm" & subset$has_ww == TRUE] + 0.01
  subset$log_pop_size_jitter[subset$model == "glmm" & subset$has_ww == FALSE] = 
    subset$log_pop_size_jitter[subset$model == "glmm" & subset$has_ww == FALSE] + 0.02
  
  subset$color = cbbPalette[4] #'dodgerblue4' 
  subset$color[subset$model == "glmm" & subset$has_ww == TRUE] = cbbPalette[3] #'skyblue'
  subset$color[subset$model == "wwinference" & subset$has_ww == FALSE] = cbbPalette[2] # 'firebrick4'
  subset$color[subset$model == "wwinference" & subset$has_ww == TRUE] = cbbPalette[1] # 'chartreuse4'
  # For matching up colors with code above.
  #c('chartreuse4', 'firebrick4', 'skyblue', 'dodgerblue4')
  # 'wwinference', TRUE
  # 'wwinference', FALSE
  # 'glmm', TRUE
  # 'glmm', FALSE
  
  # Could add an indicator for region to the plots
  plot(subset$log_pop_size_jitter, subset$CRPS,
       xlab = "Log10(Population Size)", ylab = "CRPS",
       col = subset$color, xpd = NA)
  
  # Put legend on left for natural scale, right for log scale - need to avoid the high points
  if (label == "_NS"){
    legend(par('usr')[1], par('usr')[4], legend = c("wwinference +ww", "wwinference -ww", "glmm +ww", "glmm -ww"),
           pch = 1, col = cbbPalette[1:4]) # c('chartreuse4', 'firebrick4', 'skyblue', 'dodgerblue4')
    text(5.45, 25, labels = c("a."),  xpd = NA)
  }
  if (label == "_LN"){
    legend(6.67, par('usr')[4], legend = c("wwinference +ww", "wwinference -ww", "glmm +ww", "glmm -ww"),
           pch = 1, col = cbbPalette[1:4]) # c('chartreuse4', 'firebrick4', 'skyblue', 'dodgerblue4')
    text(5.45, 1.5, labels = c("a."),  xpd = NA)
  }
  
  # Panel 2: Variability  
  plot(subset$hospitalization_variability_sd_12wk, subset$CRPS,
       xlab = "SD of Hospitalization Incidence", ylab = "CRPS",
       col = subset$color) 
  if (label == "_NS"){
    text(-3.6, 25, labels = c("b."),  xpd = NA)
  }
  if (label == "_LN"){
    text(-3.6, 1.5, labels = c("b."),  xpd = NA)
  }
  
  dev.off()
}

#' Function to generate a plot of regression coefficients
#' 
#' Goal is to produce a figure similar to Figure 2 from
#' www.medrxiv.org/content/10.1101/2025.04.10.25325611v1.full
#' 
plot.regression.se = function(model.object, regression.plot, scale){
  coefs = summary(model.object)$coefficients
  coefs = as.data.frame(coefs)
  coefs$variable = rownames(coefs)
  coefs$Estimate = as.numeric(coefs$Estimate)
  
  coefs2 = coefs
  
  # Not doing this for now
  # Drop numeric variables, because their parameter estimates will be on a different scale
  # (because an effect of 0.0009 might be large if multiplied against 100000!)
  # In this case, the numeric variables were specified using as.numeric in the
  # function call, so it's part of their name
  #numerics = grep("as.numeric", coefs2$variable)
  #coefs2 = coefs2[-numerics, ]

  # Drop intercept
  intercept = grep("Intercept", coefs2$variable)
  coefs2 = coefs2[-intercept, ]

  # Drop grouped variables
  grouped = grep("Grouped", coefs2$variable)
  if (length(grouped) > 0){
    # If length is 0, this step drops everything!
    coefs2 = coefs2[-grouped, ]
  }
    
  # Change plot labels to be prettier for plotting
  coefs2$variable = gsub("as\\.factor\\(region\\)", "", coefs2$variable)
  coefs2$variable = gsub("as\\.factor\\(year\\)", "", coefs2$variable)
  coefs2$variable = gsub("as\\.factor\\(model\\)", "model ", coefs2$variable)
  coefs2$variable = gsub("as\\.factor\\(has_ww\\)TRUE", "wastewater", coefs2$variable)
  coefs2$variable = gsub("as\\.factor\\(Month_Index_Grouped\\)", "Grouped Month Index ", coefs2$variable)
  coefs2$variable = gsub("\\:", " x ", coefs2$variable)
  coefs2$variable = gsub("as\\.numeric\\(hospitalization_variability_sd_12wk\\)", 
                         "hospitalization variability", coefs2$variable)
  coefs2$variable = gsub("hospitalization_variability_sd_12wk", 
                         "hospitalization variability", coefs2$variable)
  coefs2$variable = gsub("forecast_date", 
                         "forecast date", coefs2$variable)
  coefs2$variable = gsub("Sinusoidal_Index", 
                         "Sinusoidal Index", coefs2$variable)
  coefs2$variable = gsub("as\\.factor\\(trend\\)", "trend ", coefs2$variable)
  
  if (scale == "ln"){
    coefs2$variable = gsub("trend 2", "decreasing trend", coefs2$variable)
    coefs2$variable = gsub("trend 3", "unclear trend", coefs2$variable)
  }
  # Do not relabel trend for Natural scale results - too hard to give compact labels

  # Rename forced model objects
  coefs2$variable = gsub("modelwwinference", "wwinference", coefs2$variable)
  coefs2$variable = gsub("model wwinference", "wwinference", coefs2$variable) # Why is it named differently on a natural scale?
  coefs2$variable = gsub("has_wwTRUE", "wastewater", coefs2$variable)

  coefs2$variable = gsub("pop_size", "population", coefs2$variable)
  coefs2$variable = gsub("as\\.numeric\\(population\\)", "population", coefs2$variable)
  
  coefs2$variable = gsub("ln_pop_size", "ln(population)", coefs2$variable)
  coefs2$variable = gsub("ln_population", "ln(population)", coefs2$variable)
  
  # Clean up dummy variable names
  coefs2$variable = gsub("NYC_wwinf_dummy", "NYC x wwinference", coefs2$variable)
  coefs2$variable = gsub("WNY_wwinf_dummy", "Western NY x wwinference", coefs2$variable)
  
  # Control the plot order. Note that as.factor is wrong!
  #coefs2$variable = factor(coefs2$variable, levels = rev(coefs2$variable))
  
  # Manually adjust the plot order, because the variables were not entered
  # into the model in the same order
  #'hospitalization variability', 'ln(population)', "population", 
  adjust.vec = c("wwinference x wastewater", "wastewater", "wwinference")
  new.levels = rev(coefs2$variable)
  new.levels = new.levels[!new.levels %in% adjust.vec]
  # Add pop, ln pop and hosp var at the front for both plots
  new.levels = c(new.levels, adjust.vec)
  coefs2$variable = factor(coefs2$variable, levels = new.levels)

  # Create variables for adding the SE
  coefs2$Lower = coefs2$Estimate - coefs2$`Std. Error`
  coefs2$Upper = coefs2$Estimate + coefs2$`Std. Error`
  
  my.plot = ggplot(coefs2, aes(x = Estimate, y = variable)) +
    geom_point() + 
    # Add SE
    geom_errorbarh(aes(xmin = Lower, xmax = Upper))
  tiff(regression.plot, height = 1800, width = 1800,
       res = c(300), compression = c('lzw'))
  print(my.plot)
  dev.off()
}
  
#' Relative difference plot
#' 
#' Plot relative difference for each model w/wo wastewater, with number of
#' hospitalizations also plotted for context
#' For relative differences, we used no wastewater - wastewater, so that positive
#' values indicate improved performance of wastewater, and negative values indicate
#' decreased performance of adding wastewater.
#' 
relative.diff.plot = function(data.wide){
  
  # Calculate relative difference for wwinference & glmm
  data.wide = data.wide[order(data.wide$forecast_date), ]
  data.li = data.wide[data.wide$region == "Long Island", ]
  data.li$wwinference_rel_diff = data.li$cdc_noww_crps - data.li$cdc_ww_crps
  data.li$glmm_rel_diff = data.li$syr_noww_crps - data.li$syr_crps

  # Plot everything, with relative hospitalizations as a line
  #ggplot(data.li, aes(x = forecast_date, y = wwinference_rel_diff)) + 
  #  geom_point()
  data.li$forecast_date_df = as.Date(data.li$forecast_date_df)
  xlimits = c(min(data.li$forecast_date_df), max(data.li$forecast_date_df))
  ylimits = c(min(c(data.li$glmm_rel_diff,data.li$wwinference_rel_diff)),
              max(c(data.li$glmm_rel_diff, data.li$wwinference_rel_diff)))

  par(mar = c(4,4,2,4))  
  plot(data.li$forecast_date_df, data.li$wwinference_rel_diff,
       col = 'chartreuse4', xlim = xlimits, ylim = ylimits,
       xlab = "Forecast Date", ylab = "Difference in CRPS")
  points(data.li$forecast_date_df, data.li$glmm_rel_diff,
          col = 'skyblue', pch = 2, xpd = NA)
  segments(0,0, 20000,0, lty = 2)
  par(new = TRUE)
  # Add hospitalizations
  plot(data.li$forecast_date_df, data.li$cdc_ww_obs, cex = 0.1,
       yaxt = 'n', xaxt = 'n', xlab = "", ylab = "")
  lines(data.li$forecast_date_df, data.li$cdc_ww_obs, col = 'blue')
  axis(side = 4)
  mtext("Weekly Hospitalization Incidence", side = 4, line = 2)
  legend(par('usr')[2]-355, par('usr')[4], col = c('chartreuse4', 'skyblue'),
         pch = c(1,2), legend = c('wwinference', 'glmm'))  
  
}

#' Relative difference plot
#' 
#' Plot relative difference for each model w/wo wastewater, with number of
#' hospitalizations also plotted for context
#' For relative differences, we used no wastewater - wastewater, so that positive
#' values indicate improved performance of wastewater, and negative values indicate
#' decreased performance of adding wastewater.
#' 
#' Cut inputs: fig.file, hosp.fig.file - turned off individual plot generation
#' 
relative.diff.plot.R2 = function(data.wide, region, cbbPalette,
                                 rd.plot.y.limits, model.plot.y.limits,
                                 font.size){
  
  # Calculate relative difference for wwinference & glmm
  data.wide = data.wide[order(data.wide$forecast_date), ]
  data.li = data.wide[data.wide$region == region, ]
  data.li$forecast_date = as.Date(data.li$forecast_date)
  data.li$wwinference_rel_diff = data.li$cdc_noww_crps - data.li$cdc_ww_crps
  data.li$glmm_rel_diff = data.li$syr_noww_crps - data.li$syr_crps
  
  # Reformat so that we can get a legend out of ggplot
  data.part1 = data.li[ , c('forecast_date', 'glmm_rel_diff')]
  data.part1$model = 'glmm'
  data.part1$color = cbbPalette[3] #'dodgerblue4'
  data.part2 = data.li[ , c('forecast_date', 'wwinference_rel_diff')]
  data.part2$model = 'wwinference'
  data.part2$color = cbbPalette[1] # 'chartreuse4'
  colnames(data.part1)= c('forecast_date', 'relative_difference', 'model', 'color')
  colnames(data.part2) = c('forecast_date', 'relative_difference', 'model', 'color')
  data.new = rbind(data.part1, data.part2)
  color = data.new$color
  data.new$forecast_date = as.Date(data.new$forecast_date)
  
  # Plot everything, with relative hospitalizations as a line
  rd.plot = ggplot(data.new, aes(x = forecast_date, y = relative_difference,
                                 color = model, shape = model)) + 
    geom_point() +
    #scale_color_manual(values = c('wwinference' = 'chartreuse4', 'glmm' = 'dodgerblue4'))+
    scale_color_manual(values = c('wwinference' = cbbPalette[1], 'glmm' = cbbPalette[3]))+
    geom_hline(yintercept = 0, lty = 'dashed') + 
    xlab("Forecast Date") + 
    ylab("ww- Better      |     ww+ Better") +
    ylim(rd.plot.y.limits) +
    theme(legend.position = 'top') + # Needs to not be right/left to get the x-axis to match the hospitalization plot
    theme(plot.margin = unit(c(0, 0.1, 0, 0), "cm")) + 
    theme(axis.text = element_text(size = font.size), axis.title = element_text(size = font.size)) +
    labs(tag = sprintf("%s.", letters[3])) + 
    theme(plot.tag = element_text()) 

  ## Now to compare among models
  data.li$ww_rel_diff = data.li$cdc_ww_crps - data.li$syr_crps
  data.li$noww_rel_diff = data.li$cdc_noww_crps - data.li$syr_noww_crps
  
  # Reformat so that we can get a legend out of ggplot
  data.part3 = data.li[ , c('forecast_date', 'ww_rel_diff')]
  data.part3$wastewater = 'ww+'
  data.part3$color = cbbPalette[3] 
  data.part4 = data.li[ , c('forecast_date', 'noww_rel_diff')]
  data.part4$wastewater = 'ww-'
  data.part4$color = cbbPalette[1] 
  colnames(data.part3)= c('forecast_date', 'relative_difference', 'wastewater', 'color')
  colnames(data.part4) = c('forecast_date', 'relative_difference', 'wastewater', 'color')
  data.new2 = rbind(data.part3, data.part4)
  color = data.new2$color
  data.new2$forecast_date = as.Date(data.new2$forecast_date)
  
  
  # Plot everything, with relative hospitalizations as a line
  rd.model.plot = ggplot(data.new2, aes(x = forecast_date, y = relative_difference,
                                 color = wastewater, shape = wastewater)) + 
    geom_point() +
    #scale_color_manual(values = c('wwinference' = 'chartreuse4', 'glmm' = 'dodgerblue4'))+
    scale_color_manual(values = c('ww+' = cbbPalette[1], 'ww-' = cbbPalette[3]))+
    geom_hline(yintercept = 0, lty = 'dashed') + 
    xlab("Forecast Date") + 
    ylab("wwinf Better   |   GLMM Better") +
    ylim(model.plot.y.limits) +
    theme(legend.position = 'top') + # Needs to not be right/left to get the x-axis to match the hospitalization plot
    theme(plot.margin = unit(c(0, 0.1, 0, 0), "cm")) + 
    theme(axis.text = element_text(size = font.size), axis.title = element_text(size = font.size)) +
    labs(tag = sprintf("%s.", letters[2])) + 
    theme(plot.tag = element_text()) 
  
  
  #theme(legend.position = c(19725, -0.11)) # in theory, this should allow me to position the legend, but ggplot2 is just supressing the legend instead. May be an issue with the date format of the x axis.
    
  #tiff(filename = fig.file, width = 2400, heigh = 1200, res = c(300),
  #     compression = c('lzw'))
  #print(rd.plot)
  #dev.off()

  hosp.plot = ggplot(data.li, aes(x = forecast_date, y = cdc_ww_obs)) + 
    geom_line(color = 'blue') +
    xlab("Forecast Date") + ylab("Weekly Hospitalization\nIncidence per 100K") + 
    theme(plot.margin = unit(c(0.1, 0.1, 0, 0.3), "cm")) +
    labs(tag = sprintf("%s.", letters[4])) + 
    theme(axis.text = element_text(size = font.size), axis.title = element_text(size = font.size)) +
    theme(plot.tag = element_text()) 
    
  #+
    #theme(plot.margin = margin(l = 10)) 
  #tiff(filename = hosp.fig.file, width = 2400, heigh = 1200, res = c(300),
  #     compression = c('lzw'))
  #hosp.plot
  #dev.off()
    
  return(list(rd.plot, rd.model.plot, hosp.plot, data.li))
}

#' Create the relative difference plot, but with classification
#' 
#' 
relative.diff.plot.R3 = function(region.with.diffs, hosp.plot, R3.file){
  # Calculate sd for region.with.diffs for each of the models
  glmm.mean = mean(region.with.diffs$glmm_rel_diff)
  glmm.sd = sd(region.with.diffs$glmm_rel_diff)
  wwinf.mean = mean(region.with.diffs$wwinference_rel_diff)
  wwinf.sd = sd(region.with.diffs$wwinference_rel_diff)
  
  # Categorize as >2 SD above, within 2 SD, and <2 SD Below for each model
  region.with.diffs$glmm_cat = NA
  region.with.diffs$glmm_cat[region.with.diffs$glmm_rel_diff < (glmm.mean - 2*glmm.sd)]  = 0.5
  region.with.diffs$glmm_cat[region.with.diffs$glmm_rel_diff > (2*glmm.sd + glmm.mean)] = 4.5

  region.with.diffs$wwinf_cat = NA
  region.with.diffs$wwinf_cat[region.with.diffs$wwinference_rel_diff < (wwinf.mean - 2*wwinf.sd)]  = 0.5
  region.with.diffs$wwinf_cat[region.with.diffs$wwinference_rel_diff > (2*wwinf.sd + wwinf.mean)] = 4.5
  
  # Check that numbers are coming out right
  #plot(region.with.diffs$forecast_date, region.with.diffs$glmm_cat)
  #plot(region.with.diffs$forecast_date, region.with.diffs$wwinf_cat)
  
  # Add this to the hosp.plot object 
  hosp.plot2 = hosp.plot +
    geom_point(data = region.with.diffs,
               aes(x = forecast_date, y = glmm_cat),
               color = 'dodgerblue4') + 
    geom_point(data = region.with.diffs,
               aes(x = forecast_date, y = wwinf_cat),
               color = 'chartreuse4')
  tiff(filename = R3.file, width = 2400, height = 1800,
       res = c(300), compression = c('lzw'))
  print(hosp.plot2)
  dev.off()

  # Alternative would be to put them ON the hospitalization figure. 
  # Then you can see exactly where the events are,
  # but not their magnitude so this could be confusing.
  return(hosp.plot2)
}

#' Create a plot that looks at when CRPS scores are different for with/without
#' wastewater
#' 
with.without.scatter = function(data.wide.ln, out.scatter.comparison, cbbPalette,
                                xmax, ymax){
  # Plot CRPS with WW vs. CRPS without WW for both models
  
  tiff(filename = out.scatter.comparison, height = 1800, width = 3600,
       res = c(300), compression = c('lzw'))

  ww.compare1 = ggplot(data = data.wide.ln, aes(x = cdc_noww_crps, y = cdc_ww_crps)) +
    geom_point(color = cbbPalette[1]) + 
    geom_abline(slope = 1, intercept = 0, lty = 'dashed') +
    xlab("CRPS Without Wastewater") + 
    ylab("CRPS With Wastewater") + 
    #annotate(geom = 'text', x = 1.37, y = 0.14, label = "Wastewater\nImproves\nModel") +
    #annotate(geom = 'text', x = 0.12, y = 1.35, label = "Wastewater\nDegrades\nModel") +
    annotate(geom = 'text', x = 5.5, y = 0.5, label = "Wastewater\nImproves\nModel") +
    annotate(geom = 'text', x = 0.5, y = 5.5, label = "Wastewater\nDegrades\nModel") +
    xlim(min = 0, max = xmax) +
    ylim(min = 0, max = ymax) +
    labs(title = "wwinference")
  
  ww.compare2 = ggplot(data = data.wide.ln, aes(x = syr_noww_crps, y = syr_crps)) + 
    geom_point(color = cbbPalette[3]) + 
    #geom_point(aes(x = cdc_noww_crps, y = cdc_ww_crps), color = 'chartreuse4') + 
    geom_abline(slope = 1, intercept = 0, lty = 'dashed') +
    xlab("CRPS Without Wastewater") + 
    ylab("CRPS With Wastewater") + 
    #annotate(geom = 'text', x = 1.37, y = 0.14, label = "Wastewater\nImproves\nModel") +
    #annotate(geom = 'text', x = 0.12, y = 1.35, label = "Wastewater\nDegrades\nModel") +
    annotate(geom = 'text', x = 5.5, y = 0.5, label = "Wastewater\nImproves\nModel") +
    annotate(geom = 'text', x = 0.5, y = 5.5, label = "Wastewater\nDegrades\nModel") +
    xlim(min = 0, max = xmax) +
    ylim(min = 0, max = ymax) + 
    labs(title = 'glmm')
  
  
  grid.arrange(ww.compare1, ww.compare2, nrow = 1)
  dev.off()
}

#' Look at CRPS vs. hospitalizations for each of the models
#' 
crps.vs.hospitalizations = function(data.wide.ln, out.tif){
  # Plot CRPS vs. hospitalizations
  x.label = "ln(Hospitalization Incidence)"
  y.label = "CRPS %s"
  m1 = ggplot(data = data.wide.ln, aes(x = syr_obs, y =cdc_ww_crps)) + 
    geom_point(color = 'chartreuse4') + 
    xlab(x.label) + 
    ylab(sprintf(y.label, 'wwinference\nw/wastewater')) +
    ylim(ymin = 0, ymax = 1.5) + 
    labs(tag = sprintf("%s.", letters[1])) + 
    theme(plot.tag = element_text())
  
  m2 = ggplot(data = data.wide.ln, aes(x = syr_obs, y = cdc_noww_crps)) + 
    geom_point(color = 'firebrick4') + 
    xlab(x.label) + 
    ylab(sprintf(y.label, 'wwinference\nno wastewater')) + 
    ylim(ymin = 0, ymax = 1.5) + 
    labs(tag = sprintf("%s.", letters[2])) + 
    theme(plot.tag = element_text())
  
  m3 = ggplot(data = data.wide.ln, aes(x = syr_obs, y =  syr_crps)) + 
    geom_point(color = 'skyblue') + 
    xlab(x.label) + 
    ylab(sprintf(y.label, 'glmm\nw/wastewater')) + 
    ylim(ymin = 0, ymax = 1.5) + 
    labs(tag = sprintf("%s.", letters[3])) + 
    theme(plot.tag = element_text())
  
  m4 = ggplot(data = data.wide.ln, aes(x = syr_obs, y = syr_noww_crps)) + 
    geom_point(color = 'dodgerblue4') + 
    xlab(x.label) + 
    ylab(sprintf(y.label, 'glmm\nno wastewater')) + 
    labs(tag = sprintf("%s.", letters[4])) + 
    ylim(ymin = 0, ymax = 1.5) + 
    theme(plot.tag = element_text())
  
  tiff(out.tif, width = 2400, height = 2400, compression = c('lzw'), res = c(300))
  gridExtra::grid.arrange(m1, m2, m3, m4, nrow = 2)
  #ww.compare
  dev.off()
  #return(ww.compare)
}


#' Calculate the difference between two observations
#' 
#' This requires data to be all from one group, and to be sorted in observation order.
#' 
calculate.delta.obs = function(subset, model, ww){
  stop("This approach is fatally flawed - needs to look at change in hospitalizations, not change from one forecast to next")
  # There is a tidyverse way to do this really quickly, but I'm blanking on it, so doing it the slow way
  subset2 = subset[subset$model == model & subset$has_ww == ww, ]
  subset2$delta_obs = NA
  for (j in 2:nrow(subset2)){
    subset2$delta_obs[j] = subset2$obs[j] - subset2$obs[j - 1]
  }
  subset2 = subset2[order(subset2$delta_obs), ]
  return(subset2)  
}

#' add change in hospitalization observations to the data object
add.delta.obs = function(data.long, week.df, analysis.scale){
  require(dplyr)
  #week.df$delta_obs = diff(week.df$Incidence) #but need to group first
  # Check that sorted in date order
  week.df = week.df[order(week.df$NumDate), ]
  
  if (analysis.scale == 'natural'){
    week.df2 = week.df %>%
      group_by(region) %>%
      mutate(delta_obs = c(NA, diff(Incidence))) # Need to pad the difference to give a NA for the first entry
  }
  
  if (analysis.scale == 'ln'){
    week.df$ln_Incidence = log(week.df$Incidence)
    week.df2 = week.df %>%
      group_by(region) %>%
      mutate(delta_obs = c(NA, diff(ln_Incidence))) # Need to pad the difference to give a NA for the first entry
  }
  
  # forecast_date needs a -6 to scale it to the beginning of the forecast week,
  # because NumDate is the end of the week
  # and the forecast_date was the beginning of the week to be predicted
  week.df2$forecast_date = week.df2$NumDate - 6
  data.long.v2 = merge(data.long, week.df2, by = c('region', 'forecast_date'))
  
  if (analysis.scale == 'natural'){
    # Check that obs match up; round is to allow slight differences due to rounding at 5 decimal places.
    check.value = max(round(data.long.v2$obs - data.long.v2$Incidence, 5), na.rm = TRUE)
    if (check.value != 0) stop("observations do not match up following merge")
  }
  
  if (analysis.scale == 'ln'){
    # Check that obs match up; round is to allow slight differences due to rounding at 5 decimal places.
    check.value = max(round(data.long.v2$obs - data.long.v2$ln_Incidence, 5), na.rm = TRUE)
    if (check.value != 0) stop("observations do not match up following merge")
  }

  return(data.long.v2)  
}


plot.by.obs.change = function(data.long, obs.change.file){
  data.long = data.long[order(data.long$forecast_date), ]
  
  pdf(obs.change.file)
  regions = unique(data.long$region)
  for (i in 1:length(regions)){
    subset = data.long[data.long$region == regions[i], ]
    
    dl1 = subset[subset$model == 'wwinference' & subset$has_ww == TRUE, ]  # calculate.delta.obs(subset, 'wwinference', TRUE)
    dl2 = subset[subset$model == 'wwinference' & subset$has_ww == FALSE, ] # calculate.delta.obs(subset, 'wwinference', FALSE)
    dl3 = subset[subset$model == 'glmm' & subset$has_ww == TRUE, ]         # calculate.delta.obs(subset, 'glmm', TRUE)
    dl4 = subset[subset$model == 'glmm' & subset$has_ww == FALSE, ]        # calculate.delta.obs(subset, 'glmm', FALSE)
    
    par(mfrow = (c(2,1)))
    par(mar = c(0,4,0,4))
    par(oma = c(4,0,2,0))
    
    #xmin = min(dl1$delta_obs, na.rm = TRUE) # should be the same for all four within a region
    #xmax = max(dl1$delta_obs, na.rm = TRUE)
    # Fix manually across all regions (post-hoc limits)
    xmin = -2 # -3.2
    xmax = 2  #  3.2
    ymax = 1.5 # max(subset$CRPS)
    
    # Panel 1
    plot(dl1$delta_obs, dl1$CRPS, col = 'white',
         xlim = c(xmin, xmax), ylim = c(0, ymax),
         xaxt = 'n', xlab = "", ylab = "CRPS")
    #lines(dl1$delta_obs, dl1$CRPS, col = 'chartreuse4', lty = 1)
    #lines(dl2$delta_obs, dl2$CRPS, col = 'firebrick4', lty = 2)
    points(dl1$delta_obs, dl1$CRPS, col = 'chartreuse4')
    points(dl2$delta_obs, dl2$CRPS, col = 'firebrick4')
    segments(0,-1, 0, 1.2, lty = 2)
    
    mtext(regions[i], line = -2)
    
    # Add legend
    legend(x = 'topleft', legend = c('wwinference ww+', 'wwinference ww-',
                                       'glmm ww+', 'glmm ww-'), pch = 1,
           col = c('chartreuse4', 'firebrick4', 'skyblue','dodgerblue4'))
    
    
    # Panel 2
    plot(dl3$delta_obs, dl3$CRPS, col = 'white', 
         xlim = c(xmin, xmax), ylim = c(0, ymax),
         xlab = "Decreasing Hospitalizations         Increasing Hospitalizations",
         ylab = "CRPS", xpd = NA)
    #lines(dl3$delta_obs, dl3$CRPS, col = 'skyblue', lty = 1)
    #lines(dl4$delta_obs, dl4$CRPS, col = 'dodgerblue4', lty = 2)
    points(dl3$delta_obs, dl3$CRPS, col = 'skyblue')
    points(dl4$delta_obs, dl4$CRPS, col = 'dodgerblue4')
    segments(0,-1, 0, 2, lty = 2)
  }
  dev.off()
}

#' Helper function to save space in creating output
#' 
run.poly = function(dl, poly.order){
  
  pred1 = lm(dl$CRPS ~ poly(dl$delta_obs, poly.order))
  pred1.out = predict(pred1, se.fit = TRUE)
  pred1.lower.PI = pred1.out$fit - pred1.out$se.fit * sqrt(pred1.out$df) * 1.96
  # sqrt(pred1.out$df) is to change from se to sd, to get a prediction interval
  # instead of a confidence interval around the mean
  pred1.upper.PI = pred1.out$fit + pred1.out$se.fit * sqrt(pred1.out$df) * 1.96
  
  out.df = data.frame(delta_obs = dl$delta_obs, CRPS = dl$CRPS, 
                      fit = pred1.out$fit, lower = pred1.lower.PI, upper = pred1.upper.PI)
  return(list(out.df, pred1))
}

plot.by.obs.change.v2 = function(data.long, obs.change.file, out.fit.file, poly.order = 2){
  data.long = data.long[order(data.long$delta_obs), ]
  
  tiff(filename = obs.change.file, width = 2400, height = 2400,
       compression = c('lzw'), res = 300)

  par(mfrow = c(3,4))
  par(mar = c(0,0,0,0))
  par(oma = c(5,4,2,2))
  
  regions = unique(data.long$region)
  for (i in 1:length(regions)){
    subset = data.long[data.long$region == regions[i], ]
    
    dl1 = subset[subset$model == 'wwinference' & subset$has_ww == TRUE, ]  
    dl2 = subset[subset$model == 'wwinference' & subset$has_ww == FALSE, ] 
    dl3 = subset[subset$model == 'glmm' & subset$has_ww == TRUE, ]         
    dl4 = subset[subset$model == 'glmm' & subset$has_ww == FALSE, ]      
    
    # Drop first obs, which will be NA
    dl1 = dl1[2:(nrow(dl1)), ]
    dl2 = dl2[2:(nrow(dl2)), ]
    dl3 = dl3[2:(nrow(dl3)), ]
    dl4 = dl4[2:(nrow(dl4)), ]
    
    # Fix manually across all regions (post-hoc limits)
    xmin = -2 
    xmax = 2 
    ymax = 1.5 
    
    df1.out = run.poly(dl1, poly.order)
    df2.out = run.poly(dl2, poly.order)
    df3.out = run.poly(dl3, poly.order)
    df4.out = run.poly(dl4, poly.order)
    df1 = df1.out[[1]]
    fit1 = df1.out[[2]]
    df2 = df2.out[[1]]
    fit2 = df2.out[[2]]
    df3 = df3.out[[1]]
    fit3 = df3.out[[2]]
    df4 = df4.out[[1]]
    fit4 = df4.out[[2]]
    
    # Pull out fit information
    if (i == 1){
      poly.fit.df = as.data.frame(summary(fit1)$coefficients)
      poly.fit.df$model = "wwinference_wwTRUE"
      poly.fit.df$region = regions[i]
    }else{
      first.fit = as.data.frame(summary(fit1)$coefficients)
      first.fit$model = "wwinference_wwTRUE"
      first.fit$region = regions[i]
      poly.fit.df = rbind(poly.fit.df, first.fit)
    }
    fits = list(fit2, fit3, fit4)
    models = c("wwinference_wwFALSE", "glmm_wwTRUE", "glmm_wwFALSE")
    for (j in 1:length(fits)){
      fit = fits[[j]]
      model = models[j]
      this.fit = as.data.frame(summary(fit)$coefficients)
      this.fit$model = model
      this.fit$region = regions[i]
      poly.fit.df = rbind(poly.fit.df, this.fit)
    }
    
    x.axis = y.axis = 'n'
    xlab = ylab = ""
    if (i %in% c(1,5,9)){
      ylab = "CRPS"
      y.axis = 's'
    }
    if (i %in% seq(7,10)){
      #xlab = sprintf("%sIncidence", expression(delta))
      # this isn't working, but it works in mtext
      x.axis = 's'
    }
    
    # Plot for region
    plot(df1$delta_obs, df1$CRPS, col = 'white',
         xlim = c(xmin, xmax), ylim = c(0, ymax),
         xaxt = x.axis, xlab = xlab, yaxt = y.axis, ylab = ylab, xpd = NA)
    lines(df1$delta_obs, df1$fit, col = 'chartreuse4')
    lines(df1$delta_obs, df1$upper, col = 'chartreuse4', lty = 2)
    
    lines(df2$delta_obs, df2$fit, col = 'firebrick4')
    lines(df2$delta_obs, df2$upper, col = 'firebrick4', lty = 2)

    lines(df3$delta_obs, df3$fit, col = 'skyblue')
    lines(df3$delta_obs, df3$upper, col = 'skyblue', lty = 2)
    
    lines(df4$delta_obs, df4$fit, col = 'dodgerblue4')
    lines(df4$delta_obs, df4$upper, col = 'dodgerblue4', lty = 2)
    mtext(regions[i], line = -1.2, side = 2)
      
    # Add x axis label with delta  
    if (i %in% seq(7,10)){
      mtext(expression(paste(Delta, "Incidence")), side = 1, line = 3.4)
      mtext("Decreasing  Increasing", side = 1, line = 2.2)
    }
    
    segments(0,-1, 0, 2, lty = 2)
    
    # Add legend
    if (i == 10){
      legend(x = 3.4, y = (par('usr')[4] + par('usr')[3])/2, legend = c('wwinference ww+', 'wwinference ww-',
                                       'glmm ww+', 'glmm ww-',
                                       'wwinference ww+ upper', 'wwinference ww- upper',
                                       'glmm ww+ upper', 'glmm ww- upper'), lty = c(rep(1,4), rep(2,4)),
             col = rep(c('chartreuse4', 'firebrick4', 'skyblue','dodgerblue4'), 2),
             xpd = NA)
    }
  }
  dev.off()
  
  write.csv(poly.fit.df, file = out.fit.file, row.names = TRUE)
  #return(poly.fit.df)
}

#' Helper function to streamline linear fitting process
#' 
run.linear = function(dl, model, region){
  
  # Split into two linear regressions - below 0 and above 0
  dl.increasing = dl[dl$delta_obs > 0, ]
  increasing.pred = lm(CRPS ~ delta_obs, data = dl.increasing)
  dl.decreasing = dl[dl$delta_obs < 0, ]
  decreasing.pred = lm(CRPS ~ delta_obs, data = dl.decreasing)
  increasing = predict(increasing.pred)
  decreasing = predict(decreasing.pred)
  
  # Skipping CI/PI for now - I'm concerned that the property of increasing with
  # distance from mean of regression will make the interval difficult to interpret.
  
  # Merge predictions from two regressions
  plot.df = data.frame(delta_obs = c(dl.increasing$delta_obs, dl.decreasing$delta_obs),
                       CRPS = c(dl.increasing$CRPS, dl.decreasing$CRPS), 
                       fit = c(increasing, decreasing))
  
  # Move output from model objects into a data frame for export
  i.df = as.data.frame(summary(increasing.pred)$coefficients)
  i.df$label = 'increasing'
  i.df$model = model
  i.df$region = region
  d.df = as.data.frame(summary(decreasing.pred)$coefficients)
  d.df$label = 'decreasing'
  d.df$model = model
  d.df$region = region
  pred.df = rbind(i.df, d.df)
  
  # Order plot.df to be in increasing order for plotting
  plot.df = plot.df[order(plot.df$delta_obs), ]
  
  # Return out predictions, observations, CRPS for plotting
  return(list(plot.df, pred.df))
}




analyze.obs.change.v2 = function(data.long, out.fit.obj, regression.coefficients,
                                 out.rep.plot, cbbPalette){
  
  # Drop null models
  data.long = data.long[data.long$model %in% c('wwinference', 'glmm'),  ]
  
  stat1 = glm(CRPS ~ poly(delta_obs, degree = 2) * region * model * has_ww,
              data = data.long) # -5961
  nrow(summary(stat1)$coefficients) # 120 parameter estimates
  save(stat1, file = out.fit.obj)
  write.csv(summary(stat1)$coefficients, file = regression.coefficients, row.names = TRUE)
  
  # Evaluate linear and cubic fits with AIC
  #stat2 = glm(CRPS ~ poly(delta_obs, degree = 1) * region * model * has_ww,
  #            data = data.long) # -3184.1
  #nrow(summary(stat2)$coefficients) # 80 parameter estimates, so 2*K = 2*(120 - 80) = 80
  # So quadratic fit is better than linear fit, even when considering the extra number of parameters
  
  #stat3 = glm(CRPS ~ poly(delta_obs, degree = 3) * region * model * has_ww,
  #            data = data.long) # -6076.9
  #nrow(summary(stat3)$coefficients) # 160. Cubic fit is better on the basis of AIC than quadratic.
  # even accounting for the extra parameters used. But visual inspection of parameter
  # estimates raises concerns of model over-fitting.

  # Get an R2 for each model
  #stat4 = lm(CRPS ~ poly(delta_obs, degree = 2) * region * model * has_ww,
  #           data = data.long)
  #summary(stat4)
  #stat5 = lm(CRPS ~ poly(delta_obs, degree = 3) * region * model * has_ww,
  #            data = data.long)
  #summary(stat5)
    
  # However, reveiwing the model fits, the quadratic fits seem more intuitive -
  # there is a cubic term interaction with just about every single region.
  # So continuing with quadratic fit, but will acknowledge that cubic fit may
  # be worth further consideration.
  
  # Sig. differences for Long Island, North Country, Western New York
  data.long$fit = predict(stat1) 
  
  # Make a plot of all sig. effects relative to reference condition
  # Set One: Reference conditions
  set1 = data.long[data.long$region == "Capital Region" &
                     data.long$model == "glmm" &
                     data.long$has_ww == FALSE, ]
  set1$Set = "Reference"
  # Set Two: Long Island
  set2 = data.long[data.long$region == "Long Island" &
                     data.long$model == "glmm" &
                     data.long$has_ww == FALSE, ]
  set2$Set = "Long Island"
  
  # Set Three: North Country
  set3 = data.long[data.long$region == "North Country" &
                     data.long$model == "glmm" &
                     data.long$has_ww == FALSE, ]
  set3$Set = "North Country"
  
  # Set Four: Mid-Hudson
  set4 = data.long[data.long$region == "Mid-Hudson" &
                     data.long$model == "glmm" &
                     data.long$has_ww == FALSE, ]
  set4$Set = "Mid-Hudson"
  
  # Set Five: NYC glmm
  set5 = data.long[data.long$region == "New York City" &
                     data.long$model == "glmm" &
                     data.long$has_ww == FALSE, ]
  set5$Set = "NYC"
  
  # Set Six: NYC wwinference
  set6 = data.long[data.long$region == "New York City" &
                     data.long$model == "wwinference" &
                     data.long$has_ww == FALSE, ]
  set6$Set = "NYC"
  
  # Set Seven: WNY glmm
  set7 = data.long[data.long$region == "Western New York" &
                     data.long$model == "glmm" &
                     data.long$has_ww == FALSE, ]
  set7$Set = "Western NY"
  
  # Set Eight: WNY wwinference
  set8 = data.long[data.long$region == "Western New York" &
                     data.long$model == "wwinference" &
                     data.long$has_ww == FALSE, ]
  set8$Set = "Western NY"
  
  # Mash all the representative sets together, to get cleaner plotting commands for ggplot
  rep.set = rbind(set1, set2, set3, set4, set5, set6, set7, set8)
  
  rep.set$Set = factor(rep.set$Set, levels = c('Reference', 'Long Island', "North Country",
                                               "Mid-Hudson", "NYC", "Western NY"))
  
  
  # Plot the reference condition by itself for comparison
  rep.set.A = rep.set[rep.set$Set == "Reference", ]
  rep.plot.A = ggplot(data = rep.set.A, aes(x = delta_obs, y = fit, lty = Set)) + 
    geom_line(linewidth = 1.5) + 
    xlab("Change in Hospitalization Incidence") + 
    ylab("Predicted CRPS") + 
    geom_vline(aes(xintercept = 0), lty = 'dashed') + 
    xlim(-1.5,1.1) + 
    ylim(0,1) + 
    labs(tag = 'a.') + 
    theme(plot.tag = element_text()) + 
    theme(legend.position = 'top') 
  
  # Plot 3 regions where there were just a sig. region effect
  rep.set.B = rep.set[rep.set$Set %in% c('Long Island', "North Country",
                                         "Mid-Hudson"), ]
  rep.plot.B = ggplot(data = rep.set.B, aes(x = delta_obs, y = fit, color = Set)) + 
    geom_line(linewidth = 1.5) + 
    xlab("Change in Hospitalization Incidence") + 
    ylab("Predicted CRPS") + 
    geom_vline(aes(xintercept = 0), lty = 'dashed') +
    scale_color_manual(values = c('Long Island' = cbbPalette[7],
                                  'North Country' = cbbPalette[8],
                                  'Mid-Hudson' = 'gray50')) +
    xlim(-1.5,1.1) + 
    ylim(0,1) + 
    labs(tag = 'b.') + 
    theme(plot.tag = element_text()) + 
    theme(legend.position = 'top')
  
  
  # Plot 2 regions with sig. region and model effect
  rep.set.C = rep.set[rep.set$Set %in% c('NYC', "Western NY"), ]
  rep.plot.C = ggplot(data = rep.set.C, aes(x = delta_obs, y = fit, color = Set, lty = model)) + 
    geom_line(linewidth = 1.5) + 
    xlab("Change in Hospitalization Incidence") + 
    ylab("Predicted CRPS") + 
    geom_vline(aes(xintercept = 0), lty = 'dashed') +
    scale_color_manual(values = c('NYC' = 'cyan',
                                  'Western NY' = cbbPalette[6])) +
    xlim(-1.5,1.1) + 
    ylim(0,1) + 
    labs(tag = 'c.') + 
    theme(plot.tag = element_text()) + 
    theme(legend.position = 'top') 
  
    
  tiff(out.rep.plot, height = 1400, width = 4800, compression = c('lzw'),
       res = c(300))
  grid.arrange(rep.plot.A, rep.plot.B, rep.plot.C, nrow = 1)
  dev.off()
}

#' Function to generate pdfs comparing model results that are going into the 
#' aggregate results to ensure that the predictions are looking reasonable.
#' 
#' Derived from examine.scores.by.month from 12X_Cut_from_Figures.R where we
#' created plots for every region and every year.
#' 
ForecastPlot = function(plot.data2, start.date, end.date, cbbPalette){
  # Subset to selected region # done prior to entering data into the new function

  # Subset to selected date range
  subset = plot.data2[plot.data2$forecast_date_df >= as.Date(start.date) & plot.data2$forecast_date_df <= as.Date(end.date), ]
  subset$forecast_date_df = as.Date(subset$forecast_date_df)
  
  jitter.width = 2
  subset$fd_wwinf_jitter = subset$forecast_date_df - jitter.width
  subset$fd_glmm_jitter = subset$forecast_date_df + jitter.width
  
  # RECONSTRUCT THE PLOT
  font.size = 14
  fp = ggplot(data = subset, aes(x = forecast_date_df, y = cdc_ww_obs)) + 
    labs(x = "Date", y = "Hospitalization Incidence per 100K population",
         title = "Long Island") +
    theme_light() + 
    theme(axis.text = element_text(size = font.size), axis.title = element_text(size = font.size)) +
    geom_point(aes(x = fd_glmm_jitter, y = fit), shape = 16, size = 3, color = cbbPalette[3]) +
    geom_errorbar(aes(x = fd_glmm_jitter, 
                      ymin = LL,         # Lower bound
                      ymax = UL), linewidth = 1, width = 3.5, color = cbbPalette[3]) +
    geom_point(aes(x = fd_wwinf_jitter, y = wwinference_median), shape = 17, size = 3, color = cbbPalette[1]) +
    geom_errorbar(aes(x = fd_wwinf_jitter,
                      ymin = wwinference_lower,         # Lower bound
                    ymax = wwinference_upper), linewidth = 1, width = 3.5, color = cbbPalette[1]) +  #+ 
    geom_point(shape = 15, color = cbbPalette[7], size = 3) 
    
  #fp
  return(fp)
}


#' Update full data set
#' 
update.full.set = function(updated.full.file, initial.full.file, analysis.scale){
  
  # If the file doesn't exist, create it
  if (!file.exists(updated.full.file)){
    full.df = read.csv(initial.full.file)
    full.df = full.df[!is.na(full.df$hospital_incidence), ]
    
    # Natural scale calculations
    if (analysis.scale == 'natural'){
      warning("Currently this repeats the analysis in 9A, but saves results separately")
      # Repeat analysis from 9A
      #n = 24 
      #full.df$sd  = full.df$se.fit * sqrt(n)
      require(scoringRules)
      full.df$CRPS = crps(y = full.df$hospital_incidence, family = 'normal', mean = full.df$fit, sd = full.df$se.fit)
    }
    
    # Log scale calculations
    if (analysis.scale == 'ln'){
      warning("Currently this repeats the analysis in 9B, but saves results separately")
      n.draws = 1000
      set.seed(20241030)
      full.sample = rnorm(nrow(full.df) * n.draws, mean = full.df$fit, sd = full.df$se.fit)
      full.mat = matrix(full.sample, ncol = n.draws)
      min(full.df$hospital_incidence, na.rm = TRUE) 
      
      # Replace 0 and negative values with a semi-arbitrary lower limit (half of minimum observed value)
      full.mat[full.mat < 0.1] = 0.1
      ln.full.mat = log(full.mat)
      full.df$ln_incidence = log(full.df$hospital_incidence)
      
      # Use scoringRules to calculate CRPS scores
      full.df$CRPS = crps_sample(y = full.df$ln_incidence, dat = ln.full.mat)
    }
    # Add year field and save file
    full.df$year = sapply(full.df$forecast_week_start, substr, 1, 4)
    write.csv(full.df, file = updated.full.file, row.names = FALSE)  
    
    # If the file exists, just read in the existing file
  }else{
    full.df = read.csv(updated.full.file)
  }
  full.df$forecast_week_start = as.Date(full.df$forecast_week_start)
  full.df$fit = as.numeric(full.df$fit)
  full.df$se.fit = as.numeric(full.df$se.fit)
  
  return(full.df)
}

#' Get individual CRPS scores for wwinference model
#' 
#' 
update.combined.data = function(combined.data, updated.combined.data.file, is.ww){
  if (!file.exists(updated.combined.data.file)){
    # Repeat, but for all combined dates, to allow a more comprehensive comparison
    cdc.median = c()
    cdc.lower = c()
    cdc.upper = c()
    for (i in 1:nrow(combined.data)){
      date = as.Date(combined.data$Date[i])
      region = combined.data$region[i]
      draw.file = sprintf("draws/draws_%s_%s_%s.rda", region, date, is.ww)
      load(draw.file) # Loads the draws_df object
      
      # Sum up first 7 days for week's prediction (See note above about dates)
      week1 = draws_df$predicted_counts[draws_df$predicted_counts$date >= date & draws_df$predicted_counts$date <= (date + 6), ]
      
      week1.sum = aggregate(week1$pred_value, by = list(week1$draw), sum)
      colnames(week1.sum) = c('draw', 'week_pred')
      
      # Calculate 0.025, 0.5, and 0.975 quantiles - should capture 95% of observations  
      my.quantiles = quantile(week1.sum$week_pred, c(0.025, 0.5, 0.975))
      
      # Need to convert to incidence
      region.pop = mean(draws_df$predicted_counts$total_pop, na.rm = TRUE)
      
      cdc.lower = c(cdc.lower, ((my.quantiles[1] / region.pop) * 100000))
      cdc.median = c(cdc.median, ((my.quantiles[2] / region.pop) * 100000))
      cdc.upper = c(cdc.upper, ((my.quantiles[3] / region.pop) * 100000))
      
    }
    combined.data$wwinference_median = cdc.median
    combined.data$wwinference_lower = cdc.lower
    combined.data$wwinference_upper = cdc.upper
    
    write.csv(combined.data, updated.combined.data.file,
              row.names = FALSE)
  }else{
    # Read in the updated data file
    combined.data = read.csv(updated.combined.data.file)
  }
  combined.data$Date = as.Date(combined.data$Date)
  return(combined.data)  
}


