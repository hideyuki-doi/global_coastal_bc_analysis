#!/usr/bin/env Rscript
# Kelp: flow-regulation scenarios with long plume decay lengths, and where the
# top 1% of predicted kelp suitability lies.
#
# Why: under MaxEnt the exp(-D/L) profile (R/14) is best for kelp at the edge
# of the grid (L = 500 km; 200 km is within 3 deviance units), so the L = 150 km
# check in R/18 is no longer "kelp's best L". This adds L = 500 km with the same
# draws, bootstraps and RNG stream as R/10/R/18 (the L = 150 km numbers
# reproduce R/18 exactly), plus where the sand/mud coasts without kelp records
# (Río de la Plata, southern Buenos Aires, Jiangsu) rank in kelp suitability.
# They left the top 1% but stay in the top 10-20% (median percentile 83-89):
# the substrate caveat stands.
#
# Usage: Rscript R/19_onestage_kelp_L500.R [draw_root=output_maxent]
suppressPackageStartupMessages(library(dplyr))
source("R/onestage_lib.R")
args <- commandArgs(trailingOnly = TRUE)
root <- if (length(args) >= 1) args[1] else "output_maxent"
N_BOOT <- as.integer(Sys.getenv("BC_N_BOOT", "20"))
runs <- list_draws(root); grid0 <- load_grid(runs[1]); out <- list()
for (d in runs) {
  P <- prep(d); set.seed(P$seed)
  XL <- lapply(c(150, 500), function(L) {
    old <- L_PLUME; L_PLUME <<- L
    x <- scen_designs(grid0, P)[c("Baseline", "Combined_50", "Combined_70")]
    L_PLUME <<- old; x
  })
  for (tp in ECO) {
    df <- make_df(P, tp)
    for (b in 0:N_BOOT) {
      dd <- if (b == 0) df else boot_cells(df)   # draw for every group: keeps the RNG stream
      if (tp != "Kelp") next
      cf <- coef(fit(dd, FORM))[TERMS]
      for (k in 1:2) {
        m <- sapply(XL[[k]], function(x) mean(inv_link(eta_of(x, cf, dd))))
        out[[length(out) + 1]] <- data.frame(seed = P$seed, boot = b, L = c(150, 500)[k],
          s50 = 100 * (m[["Combined_50"]] / m[["Baseline"]] - 1),
          s70 = 100 * (m[["Combined_70"]] / m[["Baseline"]] - 1))
      }
    }
  }
}
o <- bind_rows(out)
write.csv(o, file.path(root, "onestage_kelp_L500.csv"), row.names = FALSE)
cat("kelp, % change in mean coastal suitability, median [95%]:\n")
print(as.data.frame(o |> group_by(L) |> summarise(
  s50 = sprintf("%.1f [%.1f, %.1f]", median(s50[boot == 0]), quantile(s50, .025), quantile(s50, .975)),
  s70 = sprintf("%.1f [%.1f, %.1f]", median(s70[boot == 0]), quantile(s70, .025), quantile(s70, .975)))))
m <- readRDS(file.path(root, "onestage_maps.rds")) |> filter(Type == "Kelp") |>
  mutate(pct = 100 * rank(base) / n())
cat("\nkelp suitability on sand/mud coasts without kelp records (percentile among coastal cells):\n")
reg <- list(`Rio de la Plata` = c(-59, -55, -36.5, -34), `southern Buenos Aires` = c(-62, -56, -41.5, -36.5),
            Jiangsu = c(119, 122.5, 31.5, 35))
for (r in names(reg)) {
  b <- reg[[r]]; d <- m |> filter(lon >= b[1], lon <= b[2], lat >= b[3], lat <= b[4])
  cat(sprintf("  %s: %d cells, median percentile %.0f, in top 10%% %d, in top 1%% %d\n",
              r, nrow(d), median(d$pct), sum(d$pct >= 90), sum(d$pct >= 99)))
}
