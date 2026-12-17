# Tajima's D across the MCHR2 region in five 1000 Genomes populations.
# Input: all_tajima.txt (tab-delimited, produced by Population_extraction.sh)

library(ggplot2)
library(dplyr)
library(tidyr)

VARIANT_POS  <- 99920992          # rs201718043, hg38
REGION_START <- 98420000
REGION_END   <- 101420000
WINDOW_SIZE  <- 250000            # bp, for averaging the 10 kb Tajima's D windows

data <- read.table("all_tajima.txt", sep = "\t", header = TRUE)
region <- data %>% filter(BIN_START >= REGION_START, BIN_START <= REGION_END)

pops <- c("CEU", "CHB", "PJL", "PEL", "YRI")
cols <- c(CEU = "steelblue", CHB = "forestgreen", PJL = "purple",
          PEL = "orange",    YRI = "firebrick")

# average the 10 kb windows into WINDOW_SIZE bins, then reshape to long form
averaged <- region %>%
  mutate(window = floor(BIN_START / WINDOW_SIZE) * WINDOW_SIZE) %>%
  group_by(window) %>%
  summarise(BIN_START = mean(BIN_START),
            across(all_of(pops), ~ mean(.x, na.rm = TRUE)),
            .groups = "drop") %>%
  pivot_longer(all_of(pops), names_to = "Population", values_to = "TajimaD")

p <- ggplot(averaged, aes(x = BIN_START, y = TajimaD, colour = Population)) +
  geom_line(linewidth = 0.8) +
  geom_hline(yintercept =  0, linetype = "dashed", colour = "grey50") +
  geom_hline(yintercept = -2, linetype = "dashed", colour = "red") +
  geom_vline(xintercept = VARIANT_POS, linetype = "dotted",
             colour = "darkred", linewidth = 0.8) +
  annotate("text", x = VARIANT_POS + 15000,
           y = max(averaged$TajimaD, na.rm = TRUE),
           label = "rs201718043", colour = "darkred", size = 3.5, hjust = 0) +
  scale_colour_manual(values = cols) +
  scale_x_continuous(labels = function(x) paste0(round(x / 1e6, 2), " Mb")) +
  labs(x = "Position on chromosome 6 (hg38)",
       y = "Tajima's D",
       colour = "Population",
       title = "Tajima's D across the MCHR2 region") +
  theme_minimal() +
  theme(plot.title = element_text(hjust = 0.5),
        panel.grid.minor = element_blank())

ggsave("tajimas_d_mchr2.pdf", p, width = 8, height = 4.5)
ggsave("tajimas_d_mchr2.png", p, width = 8, height = 4.5, dpi = 300)
print(p)
