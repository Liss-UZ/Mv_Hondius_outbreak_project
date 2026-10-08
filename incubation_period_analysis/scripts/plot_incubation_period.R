#!/usr/bin/env Rscript
# Overlap between the ANDV incubation period fitted from Vial et al. 2006 and the
# incubation period estimated using phylogeography.
# Requires plots/epilps_fit.rds (estimate_incubation_rodent_to_human.R) and
# plots/seq_location_probs.csv (get_location_probs.R).

library(ggplot2)
library(readr)
library(dplyr)

fit_rds <- "plots/epilps_fit.rds"
seq1_csv <- "plots/seq_location_probs.csv"
out_dir <- "plots"

onset <- as.Date("2026-04-03")

# Read in fit for incubation period
fit <- readRDS(fit_rds)

fit_n    <- nrow(fit$incubdat)
fit_tmax <- max(fit$tg)
fit_med  <- fit$stats["q0.5", "PE"]

band <- apply(fit$ftgMCMC, 2, quantile, c(0.025, 0.975))
dens <- data.frame(t = fit$tg, density = fit$ftg, lower = band[1, ], upper = band[2, ])

# Get PMF of incubation period from location probabilities
seq1 <- read_csv(seq1_csv, show_col_types = FALSE) %>%
  filter(!is.na(incubation_days)) %>%
  group_by(incubation_days) %>%
  summarise(p = sum(p), .groups = "drop") %>%
  arrange(incubation_days)

# Calculate overlap coefficient
DAYS  <- 0:max(fit_tmax, max(seq1$incubation_days))
edges <- pmin(pmax(0, c(DAYS - 0.5, max(DAYS) + 0.5)), fit_tmax)
dtg   <- fit$tg[2] - fit$tg[1]

p_seq1 <- rep(0, length(DAYS))
p_seq1[match(seq1$incubation_days, DAYS)] <- seq1$p

# Bin a density onto integer days, then take the shared area with the seq1 pmf.
# 1 = identical, 0 = disjoint.
overlap_of <- function(dens) {
  cdf <- cumsum(dens) * dtg
  cdf <- cdf / cdf[length(cdf)]
  p_fit <- diff(approx(fit$tg, cdf, xout = edges, rule = 2)$y)
  sum(pmin(p_seq1, p_fit))
}

# 95% CrI by recomputing the overlap on every MCMC draw.
overlap <- overlap_of(fit$ftg)
overlap_cri <- quantile(apply(fit$ftgMCMC, 1, overlap_of), c(0.025, 0.975), names = FALSE)

sci <- function(x) formatC(x, format = "e", digits = 2)
cat(sprintf("Overlap: %s (95%% CrI %s - %s)\n",
            sci(overlap), sci(overlap_cri[1]), sci(overlap_cri[2])))

# Plot
SCALE <- max(dens$density) / max(p_seq1)
seq1_med <- DAYS[which(cumsum(p_seq1) >= 0.5 * sum(p_seq1))[1]]

FITCOL <- "#2166AC"
SEQ1COL <- "#c0392b"

p <- ggplot() +
  geom_col(data = data.frame(day = DAYS, p = p_seq1),
           aes(day, p * SCALE), fill = SEQ1COL, width = 0.85) +
  geom_ribbon(data = dens, aes(t, ymin = lower, ymax = upper,
                               fill = "EpiLPS 95% CrI"), alpha = 0.3) +
  geom_line(data = dens, aes(t, density, colour = "EpiLPS incubation period"),
            linewidth = 0.5) +
  scale_colour_manual(values = c("EpiLPS incubation period" = FITCOL)) +
  scale_fill_manual(values = c("EpiLPS 95% CrI" = FITCOL,
                               "Posterior probability from phylogeography" = SEQ1COL)) +
  scale_y_continuous(
    name = "Probability density (EpiLPS fit)",
    sec.axis = sec_axis(~ . / SCALE, name = "Posterior probability from phylogeography")) +
  coord_cartesian(xlim = c(0, 130)) +
  labs(x = "Days from infection to symptom onset") +
  theme_bw(base_size = 11) +
  theme(legend.position = "bottom",
        axis.title.y.right = element_text(colour = SEQ1COL),
        axis.title.y.left  = element_text(colour = FITCOL))

ggsave(file.path(out_dir, "fig_incubation_vs_seq1.pdf"), p,
       width = 9, height = 5, dpi = 300, bg = "white")
