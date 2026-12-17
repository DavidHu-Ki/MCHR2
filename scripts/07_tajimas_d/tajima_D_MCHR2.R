# Load the data
library(ggplot2)

data <- read.table("chr6_AFR_5mb_Tajima.Tajima.D", header=TRUE)
# Filter to 1Mb region around your variant
region <- data[data$BIN_START >= 98420000 & data$BIN_START <= 101420000, ]

# Your variant position
variant_pos <- 99920992

# Plothttp://127.0.0.1:9071/graphics/plot_zoom_png?width=1200&height=900
ggplot(region, aes(x=BIN_START, y=TajimaD)) +
  
  # The main line
  geom_line(color="steelblue", linewidth=0.8) +
  
  # Neutral expectation line (D=0)
  geom_hline(yintercept=0, linetype="dashed", color="grey50") +
  
  # Significance threshold (D=-2)
  geom_hline(yintercept=-2, linetype="dashed", color="red") +
  
  # Mark your variant
  geom_vline(xintercept=variant_pos, linetype="dotted", color="darkred", linewidth=0.8) +
  
  # Label your variant
  annotate("text", 
           x=variant_pos + 15000, 
           y=max(region$TajimaD, na.rm=TRUE), 
           label="rs201718043", 
           color="darkred", 
           size=3.5,
           hjust=0) +
  
  # Labels
  labs(
    x="Position on Chromosome 6 (bp)",
    y="Tajima's D",
    title="Tajima's D across the MCHR2 Region"
  ) +
  
  # Clean theme
  theme_minimal() +
  theme(
    plot.title = element_text(hjust=0.5, face="bold"),
    panel.grid.minor = element_blank()
  ) +
  
  # Format x-axis to show Mb instead of raw bp
  scale_x_continuous(labels = function(x) paste0(round(x/1000000, 2), " Mb"))

