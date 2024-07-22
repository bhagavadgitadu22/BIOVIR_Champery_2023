library(tidyverse)

### read inputs
input.coverages <- args[1]
input.grodon <- args[2]
output.df <- args[3]
output.plot_rock <- args[4]
output.plot_coupon <- args[5]

setwd(dir="C:/Users/boutroux/Documents/old_data_analysis/Champery_analysis_MG")

t_covs_bac <- read.csv(input.coverages, sep="\t")
grodon_MAG_temp10_raw <- read.csv(input.grodon, sep=",", header=TRUE) %>%
  rowwise()

### prepare time labels
updateT <- function(time){
  time = gsub("T1_", "T01_", time)
  time = gsub("T2_", "T02_", time)
  time = gsub("T3_", "T03_", time)
  time = gsub("T4_", "T04_", time)
  time = gsub("T5_", "T05_", time)
  time = gsub("T6_", "T06_", time)
  time = gsub("T7_", "T07_", time)
  time = gsub("T8_", "T08_", time)
  time = gsub("T9_", "T09_", time)
  return(time)
}

times_bio <- c(
  '1' = "-31",
  '2' = "-21",
  '3' = "-9",
  '4' = "+1",
  '5' = "+3",
  '6' = "+5",
  '7' = "+7",
  '8' = "+10",
  '9' = "+15",
  '10' = "+21",
  '11' = "+29"
)

times_cp <- c(
  '5' = "+2",
  '6' = "+4",
  '7' = "+6",
  '8' = "+9",
  '9' = "+14",
  '10' = "+20"
)

### prepare data
grodon_MAG_temp10 <- grodon_MAG_temp10_raw %>%
  mutate(X = updateT(X), category = cat(d, quantiles, quantiles_labels)) %>%
  dplyr::select(X, d, category) %>%
  left_join(t_covs_bac, by=join_by("X" == "Contig"))

wide_MAG <- grodon_MAG_temp10 %>%
  pivot_longer(!c(X, d, category)) %>%
  mutate(Timepoint = as.integer(sub('.', '', sapply(strsplit(name, "_"), `[`, 1))),
         Site = paste("S", sub('.', '', sapply(strsplit(name, "_"), `[`, 2)), sep=""),
         Type = sapply(strsplit(name, "_"), `[`, 3))
# plot average per sampling point
wide_MAG_avg <- wide_MAG %>%
  mutate(d_cov = d*value) %>%
  group_by(name) %>%
  mutate(total = sum(value), d_cov_avg = sum(d_cov)/sum(value)) %>%
  dplyr::select(name, Timepoint, Site, Type, d_cov_avg) %>%
  unique()
write.csv(wide_MAG_avg, output.df, row.names=FALSE, quote=FALSE)

### plots
pdf(output.plot_rock) 
ggplot(wide_MAG_avg %>% filter(Type == "Biofilm"), aes(x = factor(Timepoint), y = d_cov_avg, group = Timepoint )) +
  geom_boxplot() +  # Plot the average values
  labs(x = "Timepoint",
       y = "Doubling time (hours)") +
  scale_x_discrete(labels = times_bio) +
  theme_bw() +
  theme(text=element_text(size=20), 
        plot.title = element_text(hjust = 0.5, face = "bold", size=30),
        legend.text=element_text(size=20)) +
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust=1),
        panel.grid.minor = element_blank(), panel.grid.major = element_blank(), 
        strip.background = element_rect(fill="black"), strip.text = element_text(color = "white"))
dev.off()

pdf(output.plot_coupon) 
ggplot(wide_MAG_avg %>% filter(Type == "Coupon"), aes(x = factor(Timepoint), y = d_cov_avg, group = Timepoint )) +
  geom_boxplot() +  # Plot the average values
  labs(x = "Timepoint",
       y = "Doubling time (hours)") +
  scale_x_discrete(labels = times_cp) +
  theme_bw() +
  theme(text=element_text(size=20), 
        plot.title = element_text(hjust = 0.5, face = "bold", size=30),
        legend.text=element_text(size=20)) +
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust=1),
        panel.grid.minor = element_blank(), panel.grid.major = element_blank(), 
        strip.background = element_rect(fill="black"), strip.text = element_text(color = "white"))
dev.off()
