library(ggplot2)

# Read input data (replace the filename with the actual input file)
data <- read.csv("PR2_data_Nitellopsis_obtusa.csv")

# Generate the PR2 bias plot
p <- ggplot(data, aes(x = G3_ratio, y = A3_ratio, color = Species)) +
  
  # Scatter plot
  geom_point(size = 1.8, alpha = 0.8) +
  
  # Dashed concentric circles with radii of 0.2 and 0.4
  annotate("path",
           x = 0.5 + 0.2 * cos(seq(0, 2*pi, length.out = 200)),
           y = 0.5 + 0.2 * sin(seq(0, 2*pi, length.out = 200)),
           color = "gray50", linetype = "dashed", linewidth = 0.6) +
  
  annotate("path",
           x = 0.5 + 0.4 * cos(seq(0, 2*pi, length.out = 200)),
           y = 0.5 + 0.4 * sin(seq(0, 2*pi, length.out = 200)),
           color = "gray30", linetype = "dashed", linewidth = 0.6) +
  
  # Central reference lines
  geom_vline(xintercept = 0.5, color = "gray30",
             linetype = "solid", linewidth = 0.8) +
  
  geom_hline(yintercept = 0.5, color = "gray30",
             linetype = "solid", linewidth = 0.8) +
  
  # Axis labels and plot title
  labs(
    x = "G3 / (G3 + C3)",
    y = "A3 / (A3 + T3)",
    title = "PR2 Plot"
  ) +
  
  # Set axis limits and maintain an equal aspect ratio
  coord_fixed(ratio = 1, xlim = c(0, 1),
              ylim = c(0, 1), expand = FALSE) +
  
  # Customize the plot theme
  theme_minimal(base_size = 12) +
  theme(
    panel.grid = element_blank(),  # Remove grid lines
    axis.line = element_line(color = "black", linewidth = 0.8),
    axis.ticks = element_line(color = "black"),
    axis.ticks.length = unit(-0.15, "cm"),  # Inward-facing tick marks
    axis.text = element_text(color = "black"),
    plot.margin = margin(20, 20, 20, 20),  # Plot margins
    legend.position = "right"
  ) +
  
  # Display axis tick labels at intervals of 0.2
  scale_x_continuous(breaks = seq(0, 1, by = 0.2)) +
  
  scale_y_continuous(
    breaks = seq(0, 1, by = 0.2),
    labels = function(y) ifelse(y == 0, "", format(y, nsmall = 0))
  )


# Display the plot
print(p)

# Optional: Calculate the Euclidean distance from the center (0.5, 0.5)
data$D <- sqrt((data$G3_ratio - 0.5)^2 +
                 (data$A3_ratio - 0.5)^2)
