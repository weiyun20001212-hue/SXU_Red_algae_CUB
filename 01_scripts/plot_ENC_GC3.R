library(ggplot2)
library(dplyr)

# Read input data (replace the filename with the actual input file)
data <- read.csv("ENC_GC3_data.csv")

# Check whether the input data contain at least three columns
if (ncol(data) < 3) {
  stop("Insufficient columns. The CSV file must contain GC3, ENC, and grouping information.")
}

# Rename the first three columns, assuming the third column contains grouping information
colnames(data)[1:3] <- c("GC3", "ENC", "Group")

# Convert the grouping column to character type
data$Group <- as.character(data$Group)

# Generate data for the expected ENC curve
gc3 <- seq(0, 1, length.out = 1000)

enc_expected <- 2 + gc3 + 29 / (gc3^2 + (1 - gc3)^2)

# Assign the expected curve to a separate group
curve_data <- data.frame(
  GC3 = gc3,
  ENC = enc_expected,
  Group = "Expected"
)

# Combine observed data with the expected curve data
plot_data <- bind_rows(data, curve_data)

# Generate the ENC-GC3 plot
ggplot(plot_data) +
  
  # Plot observed ENC values
  geom_point(
    data = subset(plot_data, Group != "Expected"),
    aes(x = GC3, y = ENC, color = Group),
    alpha = 0.7,
    shape = 16,  # Circular points
    size = 1.0
  ) +
  
  # Plot the expected ENC curve
  geom_line(
    data = subset(plot_data, Group == "Expected"),
    aes(x = GC3, y = ENC),
    color = "black",
    linewidth = 0.6
  ) +
  
  # Manually specify group colors
  scale_color_manual(
    values = c(
      "#98D352",
      "#f87669",
      "#2fa1dd",
      "#CCFF00",
      "#FFFF40"
    )
  ) +
  
  # Set axis labels, plot title, and legend title
  labs(
    x = "GC3",
    y = "ENC",
    title = "ENC-GC3 Plot",
    color = "Group"
  ) +
  
  # Set axis limits
  xlim(0, 1) +
  ylim(0, 80) +
  
  # Customize the plot theme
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
      linewidth = 0.5
    )
  )
