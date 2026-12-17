library(ggplot2)
library(readr)
library(dplyr)


# Read the combined data
data <- read.table("all_tajima.txt", sep ="\t", header=TRUE)
variant_pos <- 99920992
region <- data[data$BIN_START >= 98420000 & data$BIN_START <= 101420000, ]

# Plot using ggplot2
ggplot(region, aes(x = BIN_START)) +
  geom_smooth(aes(y = CEU, color = "CEU"), method = "loess", se = FALSE, linewidth = 0.8, span = 0.5) +
  geom_smooth(aes(y = YRI, color = "YRI"), method = "loess", se = FALSE, linewidth = 0.8, span = 0.5) +
  geom_smooth(aes(y = CHB, color = "CHB"), method = "loess", se = FALSE, linewidth = 0.8, span = 0.5) +
  geom_smooth(aes(y = PJL, color = "PJL"), method = "loess", se = FALSE, linewidth = 0.8, span = 0.5) +
  geom_smooth(aes(y = PEL, color = "PEL"), method = "loess", se = FALSE, linewidth = 0.8, span = 0.5) +
  labs(
    x = "Position on Chromosome 6 (Mb)",
    y = "Tajima's D",
    color = "Population",
    title = "Tajima's D across Chromosome 6 in Different Populations"
  ) +
  theme_minimal() +
  theme(plot.title = element_text(hjust = 0.5)) +
  scale_color_manual(values = c("CEU" = "steelblue", "YRI" = "firebrick", "CHB" = "forestgreen", "PJL" = "purple", "PEL" = "orange")) +
  geom_hline(yintercept = -2, linetype = "dashed", color = "red") +
  geom_vline(xintercept=variant_pos, linetype="dotted", color="darkred", linewidth=0.8) +
  annotate("text", 
           x=variant_pos + 15000, 
           y=max(region$CEU, na.rm=TRUE), 
           label="rs201718043", 
           color="darkred", 
           size=3.5,
           hjust=0) + 
  scale_x_continuous(labels = function(x) paste0(round(x/1000000, 2), " Mb"))


## Plot with windows 
window_size <- 250000  # 100kb windows
region$window <- floor(region$BIN_START / window_size) * window_size

# Calculate means for each window
window_averages <- region %>%
  group_by(window) %>%
  summarise(
    BIN_START = mean(BIN_START),
    CEU = mean(CEU, na.rm = TRUE),
    YRI = mean(YRI, na.rm = TRUE),
    CHB = mean(CHB, na.rm = TRUE),
    PJL = mean(PJL, na.rm = TRUE),
    PEL = mean(PEL, na.rm = TRUE),
    .groups = 'drop'
  )

# Plot with averaged data
ggplot(window_averages, aes(x = BIN_START)) +
  geom_line(aes(y = CEU, color = "CEU"), linewidth = 0.8) +
  geom_line(aes(y = YRI, color = "YRI"), linewidth = 0.8) +
  geom_line(aes(y = CHB, color = "CHB"), linewidth = 0.8) +
  geom_line(aes(y = PJL, color = "PJL"), linewidth = 0.8) +
  geom_line(aes(y = PEL, color = "PEL"), linewidth = 0.8) +
  labs(
    x = "Position on Chromosome 6 (Mb)",
    y = "Tajima's D",
    color = "Population",
    title = "Tajima's D across Chromosome 6 in Different Populations (Window Averaged)"
  ) +
  theme_minimal() +
  theme(plot.title = element_text(hjust = 0.5)) +
  scale_color_manual(values = c("CEU" = "steelblue", "YRI" = "firebrick", "CHB" = "forestgreen", "PJL" = "purple", "PEL" = "orange")) +
  geom_hline(yintercept = -2, linetype = "dashed", color = "red") +
  geom_vline(xintercept=variant_pos, linetype="dotted", color="darkred", linewidth=0.8) +
  annotate("text", 
           x=variant_pos + 15000, 
           y=max(window_averages$CEU, na.rm=TRUE), 
           label="rs201718043", 
           color="darkred", 
           size=3.5,
           hjust=0) + 
  scale_x_continuous(labels = function(x) paste0(round(x/1000000, 2), " Mb"))

