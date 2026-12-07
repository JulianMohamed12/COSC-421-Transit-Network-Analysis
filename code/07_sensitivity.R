# 07_sensitivity.R
# How much do our conclusions depend on the modelling choices?
# The milestone flagged three assumptions to test:
#   - the walking radius around rapid transit stations (0 / 200 / 400 / 600 / 800 m)
#   - the service day (Wednesday baseline vs Saturday vs Sunday)
#   - in-vehicle time only vs adding expected waiting time on transfers
# For every variant we rebuild the network and recompute:
#   - size, mean travel time
#   - agreement of weighted betweenness with the baseline (Spearman, top-15 overlap)
#   - efficiency after removing the 10 highest-betweenness stops vs 10 random stops
#   - efficiency without walking transfers and without rapid transit (RQ4)

if (!exists("ROOT")) source(if (file.exists("00_setup.R")) "00_setup.R" else file.path("code", "00_setup.R"))

VARIANTS <- list(
  list(label = "Baseline (Wed, 400 m, no wait)", date = SERVICE_DATE, radius = 400, wait = FALSE),
  list(label = "Walk radius 0 m",   date = SERVICE_DATE, radius = 0,   wait = FALSE),
  list(label = "Walk radius 200 m", date = SERVICE_DATE, radius = 200, wait = FALSE),
  list(label = "Walk radius 600 m", date = SERVICE_DATE, radius = 600, wait = FALSE),
  list(label = "Walk radius 800 m", date = SERVICE_DATE, radius = 800, wait = FALSE),
  list(label = "Saturday service",  date = as.Date("2026-11-21"), radius = 400, wait = FALSE),
  list(label = "Sunday service",    date = as.Date("2026-11-22"), radius = 400, wait = FALSE),
  list(label = "With waiting time", date = SERVICE_DATE, radius = 400, wait = TRUE)
)

analyse_variant <- function(v, base_btw = NULL) {
  cat(sprintf("  %s ...\n", v$label))
  net <- build_transit_network(ZIP_PATH, v$date, v$radius, add_wait = v$wait, verbose = FALSE)
  g <- net$g; N0 <- vcount(g)
  set.seed(421)
  src <- sample(V(g)$name, N_EFFICIENCY_SOURCES)
  E0 <- sampled_efficiency(g, src, N0)
  btw <- setNames(betweenness(g, directed = TRUE, weights = E(g)$weight, normalized = TRUE), V(g)$name)
  top10 <- names(sort(btw, decreasing = TRUE))[1:10]
  rand10 <- mean(replicate(5, sampled_efficiency(delete_vertices(g, sample(V(g)$name, 10)), src, N0) / E0))
  agree <- if (is.null(base_btw)) c(spearman = 1, top_overlap = 1) else rank_agreement(btw, base_btw)
  list(btw = btw, row = data.table(
    variant = v$label, trips = net$info$trips, nodes = N0, edges = ecount(g),
    transfer_edges = sum(E(g)$mode == "Transfer"),
    mean_travel_min = round(mean_distance(g, weights = E(g)$weight, directed = TRUE), 1),
    betweenness_spearman = round(agree[["spearman"]], 3),
    top15_overlap_pct = round(100 * agree[["top_overlap"]]),
    top_stop = V(g)[top10[1]]$stop_name,
    eff_after_top10_pct = round(100 * sampled_efficiency(delete_vertices(g, top10), src, N0) / E0, 1),
    eff_after_random10_pct = round(100 * rand10, 1),
    eff_no_transfers_pct = round(100 * sampled_efficiency(delete_edges(g, E(g)[mode_group == "Transfer"]), src, N0) / E0, 1),
    eff_no_rapid_pct = round(100 * sampled_efficiency(delete_edges(g, E(g)[mode_group == "Rapid transit"]), src, N0) / E0, 1)
  ))
}

cat("Running sensitivity variants...\n")
t0 <- Sys.time()
base <- analyse_variant(VARIANTS[[1]])
rows <- list(base$row)
for (v in VARIANTS[-1]) rows[[length(rows) + 1]] <- analyse_variant(v, base$btw)$row
sens <- rbindlist(rows)
cat(sprintf("Done in %.0f s\n", as.numeric(difftime(Sys.time(), t0, units = "secs"))))
cat("\n--- SENSITIVITY ANALYSIS ---\n"); print(sens)
save_table(sens, "sensitivity")

long <- melt(sens, id.vars = "variant",
             measure.vars = c("eff_after_top10_pct", "eff_after_random10_pct", "eff_no_transfers_pct", "eff_no_rapid_pct"),
             variable.name = "test", value.name = "efficiency")
long[, test := factor(test, levels = c("eff_after_random10_pct", "eff_after_top10_pct", "eff_no_rapid_pct", "eff_no_transfers_pct"),
                      labels = c("10 random stops removed", "10 top-betweenness stops removed",
                                 "No rapid transit", "No walking transfers"))]
long[, variant := factor(variant, levels = rev(sens$variant))]
p_sens <- ggplot(long, aes(efficiency, variant, colour = test)) +
  geom_point(size = 3) +
  scale_colour_manual(values = c("#2b6cb0", "#d53f3f", "#0033a0", "#dd8a1f")) +
  scale_x_continuous(limits = c(0, 100), labels = function(x) paste0(x, "%")) +
  theme_minimal(base_size = 12) + theme(legend.position = "bottom") +
  guides(colour = guide_legend(nrow = 2)) +
  labs(title = "Sensitivity: do the conclusions survive different modelling choices?",
       x = "Efficiency remaining (% of the same variant's intact network)", y = NULL, colour = NULL)
save_plot(p_sens, "sensitivity", 8.5, 5)
