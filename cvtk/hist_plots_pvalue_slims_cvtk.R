library(ggplot2)
library(cowplot)
#SLIMS
real <- read.table("Documents/FIBR_temporal/cvtk/real_data/gw_covs_mean_unphased.tsv", header=T,  sep ="\t")

CA_time <-real[2, 1]
CA_time
TA_time <- real[4, 3]
TA_time
LL_time <- real[6, 5]
LL_time
UL_time <- real[8, 7]
UL_time

CA_time
#CA_time_slims <- read.table("Documents/FIBR_temporal/cvtk/slims_out_summary_multpops/CA_time.txt")
CA_time_slims <- read.table("Documents/FIBR_temporal/am_nat_revisions/cvtk/slims_sums_500/CA_time.txt")
CA_time_p <- mean(CA_time_slims$V2 >= CA_time) 
CA_time_p

#TA_time_slims <- read.table("Documents/FIBR_temporal/cvtk/slims_out_summary_multpops/TA_time.txt")
TA_time_slims <- read.table("Documents/FIBR_temporal/am_nat_revisions/cvtk/slims_sums_500/TA_time.txt")
#hist(TA_time_slims$V2)
TA_time_p <- mean(TA_time_slims$V2 >=TA_time)
TA_time_p

#LL_time_slims <- read.table("Documents/FIBR_temporal/cvtk/slims_out_summary_multpops/LL_time.txt")
LL_time_slims <- read.table("Documents/FIBR_temporal/am_nat_revisions/cvtk/slims_sums_500/LL_time.txt")
hist(LL_time_slims$V2)
LL_time_p <- mean(LL_time_slims$V2 >=LL_time)
LL_time_percentile
LL_time_p

#UL_time_slims <- read.table("Documents/FIBR_temporal/cvtk/slims_out_summary_multpops/UL_time.txt")
UL_time_slims <- read.table("Documents/FIBR_temporal/am_nat_revisions/cvtk/slims_sums_500/UL_time.txt")
hist(UL_time_slims$V2)
UL_time_p <- mean(UL_time_slims$V2 >=UL_time)
UL_time_p

##plot
all_time <- data.frame("covariance" = c(CA_time, TA_time, LL_time, UL_time), "p_value" = c(CA_time_p, TA_time_p, LL_time_p, UL_time_p), "pop" = c("CA", "TA", "LL", "UL"), "slims" = "NO")
all_time
CA_time_slims_df <- data.frame("covariance" = CA_time_slims$V2, "pop" = "CA", "slims" = "SLIM")
TA_time_slims_df <- data.frame("covariance" = TA_time_slims$V2, "pop" = "TA", "slims" = "SLIM")
LL_time_slims_df <- data.frame("covariance" = LL_time_slims$V2, "pop" = "LL", "slims" = "SLIM")
UL_time_slims_df <- data.frame("covariance" = UL_time_slims$V2, "pop" = "UL", "slims" = "SLIM")
all_time_slims <- data.frame(rbind(CA_time_slims_df, TA_time_slims_df, LL_time_slims_df, UL_time_slims_df))
summary(all_time_slims)
all_time_slims$pop <- factor(all_time_slims$pop, levels = c("CA", "TA", "LL", "UL"))
all_time$pop <- factor(all_time$pop, levels = c("CA", "TA", "LL", "UL"))
summary(all_time_slims)




all_time_plot <- ggplot() + # Flat histogram for each population 
  geom_histogram( data = all_time_slims, aes(x = covariance, y = after_stat(count) ), 
                  bins = 20, fill = "grey75", colour = "black", alpha = 0.7 ) +
  # Individual observations as vertical lines 
  geom_segment( data = all_time, aes( x = covariance, xend = covariance, y = 0, yend = 125, 
                                      colour = p_value ), linewidth = 0.8, alpha = 0.95 ) +
  scale_colour_gradientn( colours = c("#d7191c", "#fdae61", "#9e9e9e", "#2b2b2b"), 
                          values = c(0, 0.1, 0.4, 1), limits = c(0, 1), 
                          breaks = c(0, 0.01, 0.05, 0.1, 0.25, 0.5, 1), 
                          labels = c("", "0.01", "0.05", "0.1", "0.25", "0.5", "1"), 
                          name = "Empirical p-value" )+  
  facet_wrap(~pop, scales = "free_y") + 
 coord_cartesian(ylim = c(0, 120)) +
  labs( title = "Across Time", x = "Covariance", y = "Count" ) + 
  theme_bw() + theme( axis.text = element_text(size = 16), 
                      axis.title = element_text(size = 16), 
                      plot.title = element_text(size = 16),
                      legend.title = element_text(size = 16),
                      legend.text = element_text(size = 10),
                      legend.key.height = unit(1.2, "cm"),
                      legend.key.width = unit(0.6, "cm"))

all_time_plot


pdf("Documents/FIBR_temporal/am_nat_revisions/cvtk/all_time_plot_hist.pdf", width=10, height=5)
all_time_plot
dev.off()

##time 1
CA_TA_13 <- real[3, 1]
CA_TA_13
CA_LL_13 <- real[5, 1]
CA_LL_13
CA_UL_13 <- real[7, 1]
CA_UL_13
TA_LL_13 <- real[5, 3]
TA_LL_13
TA_UL_13 <- real[7, 3]
TA_UL_13
LL_UL_13 <- real[7, 5]
LL_UL_13

#CA_TA_13_slims <- read.table("Documents/FIBR_temporal/cvtk/slims_out_summary_multpops/CA_TA_1.txt")
CA_TA_13_slims <- read.table("Documents/FIBR_temporal/am_nat_revisions/cvtk/slims_sums_500/CA_TA_1.txt")
hist(CA_TA_13_slims$V2)
CA_TA_13_percentile <- mean(CA_TA_13_slims$V2 <= CA_TA_13)
CA_TA_13_p <- mean(CA_TA_13_slims$V2 >=CA_TA_13)
CA_TA_13_percentile
CA_TA_13_p

#CA_LL_13_slims <- read.table("Documents/FIBR_temporal/cvtk/slims_out_summary_multpops/CA_LL_1.txt")
CA_LL_13_slims <- read.table("Documents/FIBR_temporal/am_nat_revisions/cvtk/slims_sums_500/CA_LL_1.txt")
hist(CA_LL_13_slims$V2)
CA_LL_13_percentile <- mean(CA_LL_13_slims$V2 <= CA_LL_13)
CA_LL_13_p <- mean(CA_LL_13_slims$V2 >=CA_LL_13)
CA_LL_13_percentile
CA_LL_13_p

#CA_UL_13_slims <- read.table("Documents/FIBR_temporal/cvtk/slims_out_summary_multpops/CA_UL_1.txt")
CA_UL_13_slims <- read.table("Documents/FIBR_temporal/am_nat_revisions/cvtk/slims_sums_500/CA_UL_1.txt")
hist(CA_UL_13_slims$V2)
CA_UL_13_percentile <- mean(CA_UL_13_slims$V2 <= CA_UL_13)
CA_UL_13_p <- mean(CA_UL_13_slims$V2 >=CA_UL_13)
CA_UL_13_percentile
CA_UL_13_p

#TA_LL_13_slims <- read.table("Documents/FIBR_temporal/cvtk/slims_out_summary_multpops/TA_LL_1.txt")
TA_LL_13_slims <- read.table("Documents/FIBR_temporal/am_nat_revisions/cvtk/slims_sums_500/TA_LL_1.txt")
hist(TA_LL_13_slims$V2)
TA_LL_13_percentile <- mean(TA_LL_13_slims$V2 <= TA_LL_13)
TA_LL_13_p <- mean(TA_LL_13_slims$V2 >=TA_LL_13)
TA_LL_13_percentile
TA_LL_13_p

#TA_UL_13_slims <- read.table("Documents/FIBR_temporal/cvtk/slims_out_summary_multpops/TA_UL_1.txt")
TA_UL_13_slims <- read.table("Documents/FIBR_temporal/am_nat_revisions/cvtk/slims_sums_500/TA_UL_1.txt")
hist(TA_UL_13_slims$V2)
TA_UL_13_percentile <- mean(TA_UL_13_slims$V2 <= TA_UL_13)
TA_UL_13_p <- mean(TA_UL_13_slims$V2 >=TA_UL_13)
TA_UL_13_percentile
TA_UL_13_p

#LL_UL_13_slims <- read.table("Documents/FIBR_temporal/cvtk/slims_out_summary_multpops/LL_UL_1.txt")
LL_UL_13_slims <- read.table("Documents/FIBR_temporal/am_nat_revisions/cvtk/slims_sums_500/LL_UL_1.txt")
hist(LL_UL_13_slims$V2)
LL_UL_13_percentile <- mean(LL_UL_13_slims$V2 <= LL_UL_13)
LL_UL_13_p <- mean(LL_UL_13_slims$V2 >=LL_UL_13)
LL_UL_13_percentile
LL_UL_13_p

##plot
all_13 <- data.frame("covariance" = c(CA_TA_13, CA_LL_13, CA_UL_13, TA_LL_13, TA_UL_13, LL_UL_13), "p_value" = c(CA_TA_13_p, CA_LL_13_p, CA_UL_13_p, TA_LL_13_p, TA_UL_13_p, LL_UL_13_p), "comp" = c("CA_TA", "CA_LL", "CA_UL", "TA_LL", "TA_UL", "LL_UL"), "slims" = "NO")
all_13
CA_TA_13_slims_df <- data.frame("covariance" = CA_TA_13_slims$V2, "comp" = "CA_TA", "slims" = "SLIM")
CA_LL_13_slims_df <- data.frame("covariance" = CA_LL_13_slims$V2, "comp" = "CA_LL", "slims" = "SLIM")
CA_UL_13_slims_df <- data.frame("covariance" = CA_UL_13_slims$V2, "comp" = "CA_UL", "slims" = "SLIM")
TA_LL_13_slims_df <- data.frame("covariance" = TA_LL_13_slims$V2, "comp" = "TA_LL", "slims" = "SLIM")
TA_UL_13_slims_df <- data.frame("covariance" = TA_UL_13_slims$V2, "comp" = "TA_UL", "slims" = "SLIM")
LL_UL_13_slims_df <- data.frame("covariance" = LL_UL_13_slims$V2, "comp" = "LL_UL", "slims" = "SLIM")

all_13_slims <- data.frame(rbind(CA_TA_13_slims_df, CA_LL_13_slims_df, CA_UL_13_slims_df, TA_LL_13_slims_df, TA_UL_13_slims_df, LL_UL_13_slims_df))
summary(all_13_slims)
all_13_slims$comp <- factor(all_13_slims$comp, levels = c("CA_TA", "CA_LL", "CA_UL", "TA_LL", "TA_UL", "LL_UL"))
all_13$comp <- factor(all_13$comp, levels = c("CA_TA", "CA_LL", "CA_UL", "TA_LL", "TA_UL", "LL_UL"))



all_13_plot <- ggplot() + # Flat histogram for each population 
  geom_histogram( data = all_13_slims, aes(x = covariance, y = after_stat(count) ), 
                  bins = 20, fill = "grey75", colour = "black", alpha = 0.7 ) +
  # Individual observations as vertical lines 
  geom_segment( data = all_13, aes( x = covariance, xend = covariance, y = 0, yend = 135, 
                                    colour = p_value ), linewidth = 0.8, alpha = 0.95 ) +
  scale_colour_gradientn( colours = c("#d7191c", "#fdae61", "#9e9e9e", "#2b2b2b"), 
                          values = c(0, 0.1, 0.4, 1), limits = c(0, 1), 
                          breaks = c(0, 0.01, 0.05, 0.1, 0.25, 0.5, 1), 
                          labels = c("", "0.01", "0.05", "0.1", "0.25", "0.5", "1"), 
                          name = "Empirical p-value" )+
  facet_wrap(~comp, scales = "free_y") + 
  coord_cartesian(ylim = c(0, 120)) +
  labs( title = "1st Period", x = "Covariance", y = "Count" ) + 
  theme_bw() + theme( axis.text = element_text(size = 16), 
                      axis.title = element_text(size = 16), 
                      plot.title = element_text(size = 16),
                      legend.position = "none")
                      #legend.title = element_text(size = 16),
                      #legend.text = element_text(size = 10),
                      #legend.key.height = unit(1.2, "cm"),
                      #legend.key.width = unit(0.6, "cm"))

all_13_plot
summary(all_13$percentile)

pdf("Documents/FIBR_temporal/am_nat_revisions/cvtk/all_13_plot_hist.pdf", width=12, height=4)
all_13_plot
dev.off()

#timepoint2
CA_TA_18 <- real[4, 2]
CA_TA_18
CA_LL_18 <- real[6, 2]
CA_LL_18
CA_UL_18 <- real[8, 2]
CA_UL_18
TA_LL_18 <- real[6, 4]
TA_LL_18
TA_UL_18 <- real[8, 4]
TA_UL_18
LL_UL_18 <- real[8, 6]
LL_UL_18


###
#CA_TA_18_slims <- read.table("Documents/FIBR_temporal/cvtk/slims_out_summary_multpops/CA_TA_2.txt")
CA_TA_18_slims <- read.table("Documents/FIBR_temporal/am_nat_revisions/cvtk/slims_sums_500/CA_TA_2.txt")
hist(CA_TA_18_slims$V2)
CA_TA_18_percentile <- mean(CA_TA_18_slims$V2 <= CA_TA_18)
CA_TA_18_p <- mean(CA_TA_18_slims$V2 >=CA_TA_18)
CA_TA_18_percentile
CA_TA_18_p

#CA_LL_18_slims <- read.table("Documents/FIBR_temporal/cvtk/slims_out_summary_multpops/CA_LL_2.txt")
CA_LL_18_slims <- read.table("Documents/FIBR_temporal/am_nat_revisions/cvtk/slims_sums_500/CA_LL_2.txt")
hist(CA_LL_18_slims$V2)
CA_LL_18_percentile <- mean(CA_LL_18_slims$V2 <= CA_LL_18)
CA_LL_18_p <- mean(CA_LL_18_slims$V2 >=CA_LL_18)
CA_LL_18_percentile
CA_LL_18_p

#nrow(CA_LL_18_slims)

#CA_UL_18_slims <- read.table("Documents/FIBR_temporal/cvtk/slims_out_summary_multpops/CA_UL_2.txt")
CA_UL_18_slims <- read.table("Documents/FIBR_temporal/am_nat_revisions/cvtk/slims_sums_500/CA_UL_2.txt")
hist(CA_UL_18_slims$V2)
CA_UL_18_percentile <- mean(CA_UL_18_slims$V2 <= CA_UL_18)
CA_UL_18_p <- mean(CA_UL_18_slims$V2 >=CA_UL_18)
CA_UL_18_percentile
CA_UL_18_p

#TA_LL_18_slims <- read.table("Documents/FIBR_temporal/cvtk/slims_out_summary_multpops/TA_LL_2.txt")
TA_LL_18_slims <- read.table("Documents/FIBR_temporal/am_nat_revisions/cvtk/slims_sums_500/TA_LL_2.txt")
hist(TA_LL_18_slims$V2)
TA_LL_18_percentile <- mean(TA_LL_18_slims$V2 <= TA_LL_18)
TA_LL_18_p <- mean(TA_LL_18_slims$V2 >=TA_LL_18)
TA_LL_18_percentile
TA_LL_18_p

#TA_UL_18_slims <- read.table("Documents/FIBR_temporal/cvtk/slims_out_summary_multpops/TA_UL_2.txt")
TA_UL_18_slims <- read.table("Documents/FIBR_temporal/am_nat_revisions/cvtk/slims_sums_500/TA_UL_2.txt")
hist(TA_UL_18_slims$V2)
TA_UL_18_percentile <- mean(TA_UL_18_slims$V2 <= TA_UL_18)
TA_UL_18_p <- mean(TA_UL_18_slims$V2 >=TA_UL_18)
TA_UL_18_percentile
TA_UL_18_p

#LL_UL_18_slims <- read.table("Documents/FIBR_temporal/cvtk/slims_out_summary_multpops/LL_UL_2.txt")
LL_UL_18_slims <- read.table("Documents/FIBR_temporal/am_nat_revisions/cvtk/slims_sums_500/LL_UL_2.txt")
hist(LL_UL_18_slims$V2)
LL_UL_18_percentile <- mean(LL_UL_18_slims$V2 <= LL_UL_18)
LL_UL_18_p <- mean(LL_UL_18_slims$V2 >=LL_UL_18)
LL_UL_18_percentile
LL_UL_18_p

#plot
all_18 <- data.frame("covariance" = c(CA_TA_18, CA_LL_18, CA_UL_18, TA_LL_18, TA_UL_18, LL_UL_18), "p_value" = c(CA_TA_18_p, CA_LL_18_p, CA_UL_18_p, TA_LL_18_p, TA_UL_18_p, LL_UL_18_p), "comp" = c("CA_TA", "CA_LL", "CA_UL", "TA_LL", "TA_UL", "LL_UL"), "slims" = "NO")
all_18
CA_TA_18_slims_df <- data.frame("covariance" = CA_TA_18_slims$V2, "comp" = "CA_TA", "slims" = "SLIM")
CA_LL_18_slims_df <- data.frame("covariance" = CA_LL_18_slims$V2, "comp" = "CA_LL", "slims" = "SLIM")
CA_UL_18_slims_df <- data.frame("covariance" = CA_UL_18_slims$V2, "comp" = "CA_UL", "slims" = "SLIM")
TA_LL_18_slims_df <- data.frame("covariance" = TA_LL_18_slims$V2, "comp" = "TA_LL", "slims" = "SLIM")
TA_UL_18_slims_df <- data.frame("covariance" = TA_UL_18_slims$V2, "comp" = "TA_UL", "slims" = "SLIM")
LL_UL_18_slims_df <- data.frame("covariance" = LL_UL_18_slims$V2, "comp" = "LL_UL", "slims" = "SLIM")

all_18_slims <- data.frame(rbind(CA_TA_18_slims_df, CA_LL_18_slims_df, CA_UL_18_slims_df, TA_LL_18_slims_df, TA_UL_18_slims_df, LL_UL_18_slims_df))
summary(all_18_slims)
all_18_slims$comp <- factor(all_18_slims$comp, levels = c("CA_TA", "CA_LL", "CA_UL", "TA_LL", "TA_UL", "LL_UL"))
all_18$comp <- factor(all_18$comp, levels = c("CA_TA", "CA_LL", "CA_UL", "TA_LL", "TA_UL", "LL_UL"))



all_18_plot <- ggplot() + # Flat histogram for each population 
  geom_histogram( data = all_18_slims, aes(x = covariance, y = after_stat(count) ), 
                  bins = 20, fill = "grey75", colour = "black", alpha = 0.7 ) +
  # Individual observations as vertical lines 
  geom_segment( data = all_18, aes( x = covariance, xend = covariance, y = 0, yend = 122, 
                                    colour = p_value ), linewidth = 0.8, alpha = 0.95 ) +
  scale_colour_gradientn( colours = c("#d7191c", "#fdae61", "#9e9e9e", "#2b2b2b"), 
                          values = c(0, 0.1, 0.4, 1), limits = c(0, 1), 
                          breaks = c(0, 0.01, 0.05, 0.1, 0.25, 0.5, 1), 
                          labels = c("", "0.01", "0.05", "0.1", "0.25", "0.5", "1"), 
                          name = "Empirical p-value" ) + 
  facet_wrap(~comp, scales = "free_y") + 
  coord_cartesian(ylim = c(0, 122)) +
  labs( title = "2nd Period", x = "Covariance", y = "Count" ) + 
  theme_bw() + theme( axis.text = element_text(size = 16), 
                      axis.title = element_text(size = 16), 
                      plot.title = element_text(size = 16),
                      legend.position = "none")
                      #legend.title = element_text(size = 16),
                      #legend.text = element_text(size = 10),
                      #legend.key.height = unit(1.2, "cm"),
                      #legend.key.width = unit(0.6, "cm"))


all_18_plot

pdf("Documents/FIBR_temporal/am_nat_revisions/cvtk/all_18_plot_hist.pdf", width=12, height=4)
all_18_plot
dev.off()

