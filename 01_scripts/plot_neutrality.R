# ===== Neutrality Plot: Overall Regression with Grouped Scatter Points =====

# Required packages
if (!require("ggplot2")) install.packages("ggplot2", dependencies = TRUE)
if (!require("dplyr")) install.packages("dplyr", dependencies = TRUE)
if (!require("readxl")) install.packages("readxl", dependencies = TRUE)
if (!require("gridExtra")) install.packages("gridExtra", dependencies = TRUE)
if (!require("scales")) install.packages("scales", dependencies = TRUE)

library(ggplot2)
library(dplyr)
library(readxl)
library(gridExtra)
library(grid)
library(scales)

# ===== Parameter Settings =====

input_dir  <- "input_data"
output_dir <- "neutrality_plot_results"

plot_title   <- "Neutrality Plot"
eq_font_size <- 6

# ---- Regression line display parameters ----

total_line_length <- 50
shorten_left_prop  <- 0.08
shorten_right_prop <- 0.50

if (!dir.exists(output_dir)) {
  dir.create(output_dir, recursive = TRUE)
}

# ===== Plotting Function =====

plot_neutrality_with_equations <- function(file_path, output_path) {
  
  # ---- Read input data ----
  
  data <- read_excel(file_path)
  
  if (ncol(data) < 3) {
    message("Warning: Insufficient columns. Skipping file: ", file_path)
    return()
  }
  
  colnames(data)[1:3] <- c("GC12", "GC3", "Group")
  
  data$GC12  <- as.numeric(data$GC12)
  data$GC3   <- as.numeric(data$GC3)
  data$Group <- as.factor(data$Group)
  
  groups <- levels(data$Group)
  ngrp   <- length(groups)
  
  # ---- Color settings ----
  
  if (ngrp == 1) {
    cols <- c("#2fa1dd")
  } else {
    cols <- hue_pal()(ngrp)
  }
  
  # ---- Fit a single overall linear regression across all groups ----
  
  fit_all <- lm(GC12 ~ GC3, data = data)
  
  slope     <- coef(fit_all)[2]
  intercept <- coef(fit_all)[1]
  r2        <- summary(fit_all)$r.squared
  
  eq_text <- paste0(
    "Overall: y = ",
    format(round(slope, 4), nsmall = 4), "x + ",
    format(round(intercept, 3), nsmall = 3),
    "   R\u00B2 = ", format(round(r2, 4), nsmall = 4)
  )
  
  # ---- Define the overall regression line segment ----
  
  mid_start <- total_line_length * shorten_left_prop
  mid_end   <- total_line_length * (1 - shorten_right_prop)
  
  seg_df <- data.frame(
    x1 = mid_start,
    x2 = mid_end,
    y1 = intercept + slope * mid_start,
    y2 = intercept + slope * mid_end
  )
  
  # ---- Generate the main plot ----
  
  p <- ggplot(
    data,
    aes(x = GC3, y = GC12, color = Group, shape = Group)
  ) +
    
    geom_point(size = 4.0, alpha = 0.9) +
    
    geom_segment(
      data = seg_df,
      aes(x = x1, y = y1, xend = x2, yend = y2),
      inherit.aes = FALSE,
      linewidth = 1.6,
      color = "black"
    ) +
    
    geom_abline(
      intercept = 0,
      slope = 1,
      color = "grey20",
      linewidth = 1.3
    ) +
    
    labs(
      x = "GC3 (%)",
      y = "GC12 (%)",
      title = plot_title
    ) +
    
    scale_x_continuous(
      limits = c(0, 60),
      breaks = seq(0, 60, 10)
    ) +
    
    scale_y_continuous(
      limits = c(0, 60),
      breaks = seq(0, 60, 10)
    ) +
    
    scale_color_manual(values = cols, drop = FALSE) +
    
    scale_shape_manual(
      values = rep(16, ngrp),
      drop = FALSE
    ) +
    
    theme_minimal() +
    
    theme(
      panel.grid = element_blank(),
      plot.title = element_text(
        hjust = 0.5,
        face = "bold",
        size = 14
      ),
      axis.line = element_line(
        color = "black",
        linewidth = 1.6
      )
    )
  
  # ---- Create a single-row regression equation table ----
  
  eq_df <- data.frame(
    Equation = eq_text,
    stringsAsFactors = FALSE
  )
  
  eq_table <- tableGrob(
    eq_df,
    rows = NULL,
    theme = ttheme_minimal(
      core = list(
        fg_params = list(
          col = "black",
          cex = 0.9
        )
      )
    )
  )
  
  # ---- Combine the plot and regression equation table ----
  
  combined <- arrangeGrob(
    p,
    eq_table,
    ncol = 1,
    heights = unit.c(
      unit(1, "npc") - unit(0.18, "npc"),
      unit(0.18, "npc")
    )
  )
  
  # ---- Export the plot ----
  
  ggsave(
    output_path,
    combined,
    width = 7,
    height = 6,
    dpi = 300,
    limitsize = FALSE
  )
  
  message("Output completed: ", output_path)
}

# ===== Batch Processing =====

xlsx_files <- list.files(
  input_dir,
  pattern = "\\.xlsx$",
  full.names = TRUE
)

if (length(xlsx_files) == 0) {
  
  message("Warning: No .xlsx files found in: ", input_dir)
  
} else {
  
  for (f in xlsx_files) {
    
    fn <- tools::file_path_sans_ext(basename(f))
    
    out <- file.path(
      output_dir,
      paste0(fn, ".pdf")
    )
    
    message("Processing: ", fn)
    
    plot_neutrality_with_equations(f, out)
  }
}
