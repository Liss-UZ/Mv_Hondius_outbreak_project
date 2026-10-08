#!/usr/bin/env Rscript
# Estimate rodent-to-human incubation period from Vial et al., Emerg Infect Dis 2006;12(8):1271-3,

library(EpiLPS)
library(ggplot2)
library(fitdistrplus)

data <- "data/vial2006_incubation_periods.csv"
out_dir <- "plots/"

seed <- 1123
K <- 10
n_iter <- 5000
tgrid <- 1000
# Fit out to 100 d so the density overlaps with phylogeography estimates
tmax <- 130

dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

d <- read.csv(data)

# Fit model
x <- data.frame(tL = d$min_incubation_d, tR = d$max_incubation_d)

set.seed(seed)
fit <- estimIncub(x = x, K = K, niter = n_iter, tmax = tmax, tgridlen = tgrid, verbose = TRUE)

saveRDS(fit, file.path(out_dir, "epilps_fit.rds"))

# Lognormal fit by maximum likelihood
ln_fit <- fitdistcens(data.frame(left = x$tL, right = x$tR), "lnorm")

# MCMC trace for mean incubation period per draw.
draw_mean <- as.numeric(fit$ftgMCMC %*% fit$tg) / rowSums(fit$ftgMCMC)

p_trace <- ggplot(data.frame(iter = seq_along(draw_mean), mean = draw_mean), aes(iter, mean)) +
  geom_line(colour = "#2166AC", linewidth = 0.3) +
  labs(x = "MCMC iteration", y = "Mean incubation period (days)", title = "EpiLPS MCMC trace") +
  theme_bw(base_size = 11) +
  theme(panel.grid.minor = element_blank())

ggsave(file.path(out_dir, "epilps_trace.png"), p_trace, width = 7, height = 4)

# Plot fitted density over the density of the data.
band <- apply(fit$ftgMCMC, 2, quantile, c(0.025, 0.975))
dens <- data.frame(t = fit$tg, density = fit$ftg, lower = band[1, ], upper = band[2, ])
dens$data <- rowMeans(sapply(seq_len(nrow(x)), function(i) dunif(dens$t, x$tL[i], x$tR[i])))
dens$lognormal <- dlnorm(dens$t, ln_fit$estimate["meanlog"], ln_fit$estimate["sdlog"])

p <- ggplot(dens, aes(t)) +
  geom_area(aes(y = data, fill = "Data (uniform over each patient's interval)"), alpha = 0.6) +
  geom_ribbon(aes(ymin = lower, ymax = upper, fill = "EpiLPS fit, 95% CrI"), alpha = 0.25) +
  geom_line(aes(y = density, colour = "EpiLPS fit"), linewidth = 0.8) +
  geom_line(aes(y = lognormal, colour = "Lognormal (MLE)"), linewidth = 0.8) +
  scale_fill_manual(values = c("Data" = "grey75",
                               "EpiLPS fit, 95% CrI" = "#2166AC")) +
  scale_colour_manual(values = c("EpiLPS fit" = "#2166AC", "Lognormal (MLE)" = "#D6604D")) +
  coord_cartesian(xlim = c(0, max(fit$tg))) +
  labs(x = "Days from infection to symptom onset", y = "Density", fill = NULL, colour = NULL,
       title = "Andes virus rodent-to-human incubation period",
       subtitle = sprintf("n = %d (Vial et al. 2006)", nrow(x))) +
  theme_bw(base_size = 11) +
  theme(panel.grid.minor = element_blank(), legend.position = "bottom", legend.box = "vertical")

ggsave(file.path(out_dir, "epilps_fit.png"), p, width = 7, height = 5)
