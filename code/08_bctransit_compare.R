# 08_bctransit_compare.R
# Comparison network from BC Transit: the Victoria Regional Transit System.
# Victoria is a bus-only network built around one downtown core, so it lets us
# ask how a different network design changes how travel is spread over stops
# (our topic question about network design) and how resilient it is.
#
# Fair comparison: the Victoria feed has no transfers.txt, so its walking
# links come from the 150 m stop-to-stop rule. We therefore also build a
# "like-for-like" TransLink network with the same rule (ignoring TransLink's
# transfers.txt), and compare Victoria against that.
# Removal is expressed as a share of stops, because the networks differ in size.

if (!exists("ROOT")) source(if (file.exists("00_setup.R")) "00_setup.R" else file.path("code", "00_setup.R"))

gini <- function(x) { x <- sort(x); n <- length(x); sum((2 * seq_len(n) - n - 1) * x) / (n * sum(x)) }

cat("Building networks...\n")
NETS <- list(
  "Metro Vancouver (TransLink)" = build_transit_network(ZIP_PATH, SERVICE_DATE, WALK_RADIUS_M,
                                                         use_feed_transfers = FALSE, verbose = FALSE)$g,
  "Victoria (BC Transit)"       = build_transit_network(VIC_ZIP_PATH, VIC_SERVICE_DATE, WALK_RADIUS_M, verbose = FALSE)$g
)
NETS[["Metro Vancouver, buses only"]] <- {
  gv <- NETS[["Metro Vancouver (TransLink)"]]
  gb <- delete_edges(gv, E(gv)[mode_group == "Rapid transit"])
  delete_vertices(gb, V(gb)[degree(gb) == 0])
}

describe_city <- function(g, label) {
  set.seed(421)
  btw <- betweenness(g, directed = TRUE, weights = E(g)$weight, normalized = TRUE)
  V(g)$btw <- btw
  src <- sample(V(g)$name, min(N_EFFICIENCY_SOURCES, vcount(g)))
  top1 <- sort(btw, decreasing = TRUE)[seq_len(ceiling(0.01 * vcount(g)))]
  list(g = g, src = src, row = data.table(
    network = label, stops = vcount(g), edges = ecount(g),
    routes = length(unique(unlist(strsplit(E(g)$routes[E(g)$routes != ""], ";", fixed = TRUE)))),
    avg_degree = round(mean(degree(g, mode = "all")), 2),
    density = signif(edge_density(g), 3),
    clustering = round(transitivity(as_undirected(g, mode = "collapse"), type = "global"), 3),
    avg_path_hops = round(mean_distance(g, weights = NA, directed = TRUE), 1),
    avg_travel_min = round(mean_distance(g, weights = E(g)$weight, directed = TRUE), 1),
    largest_scc_pct = round(100 * max(components(g, "strong")$csize) / vcount(g), 1),
    betweenness_gini = round(gini(btw), 3),
    top1pct_share_of_betweenness = round(100 * sum(top1) / sum(btw), 1),
    top_stop = V(g)$stop_name[which.max(btw)],
    max_betweenness = round(max(btw), 3)
  ))
}
cities <- lapply(names(NETS), function(n) describe_city(NETS[[n]], n))
names(cities) <- names(NETS)
comp <- rbindlist(lapply(cities, `[[`, "row"))
cat("\n--- NETWORK DESIGN COMPARISON ---\n"); print(comp)
save_table(comp, "comparison_victoria")

# Removal curves on a share-of-stops scale
FRACS <- c(0, 0.001, 0.0025, 0.005, 0.01, 0.02, 0.03)
curve <- rbindlist(lapply(names(cities), function(n) {
  g <- cities[[n]]$g; src <- cities[[n]]$src; N0 <- vcount(g)
  E0 <- sampled_efficiency(g, src, N0)
  ord <- V(g)$name[order(V(g)$btw, decreasing = TRUE)]
  rbindlist(lapply(FRACS, function(f) {
    k <- round(f * N0)
    tg <- if (k == 0) g else delete_vertices(g, ord[seq_len(k)])
    rnd <- if (k == 0) 1 else mean(replicate(10, sampled_efficiency(delete_vertices(g, sample(V(g)$name, k)), src, N0))) / E0
    data.table(network = n, pct_removed = 100 * f, stops_removed = k,
               Targeted = sampled_efficiency(tg, src, N0) / E0, Random = rnd)
  }))
}))
curve_long <- melt(curve, id.vars = c("network", "pct_removed", "stops_removed"), variable.name = "strategy", value.name = "efficiency")
cat("\n--- REMOVAL CURVES (share of stops removed) ---\n"); print(dcast(curve_long, network + pct_removed ~ strategy, value.var = "efficiency"))
save_table(curve_long, "comparison_removal_curves")

top_vic <- as.data.table(as_data_frame(cities[["Victoria (BC Transit)"]]$g, what = "vertices"))[order(-btw)][1:10,
             .(stop_name, routes_served, betweenness = round(btw, 4))]
cat("\n--- VICTORIA: TOP 10 BY BETWEENNESS ---\n"); print(top_vic)
save_table(top_vic, "victoria_top_betweenness")

# Figures
CITY_COLOURS <- c("Metro Vancouver (TransLink)" = "#d53f3f", "Metro Vancouver, buses only" = "#f2a7a7",
                  "Victoria (BC Transit)" = "#2b6cb0")
p_cmp <- ggplot(curve_long, aes(pct_removed, efficiency, colour = network, linetype = strategy)) +
  geom_line(linewidth = 1) + geom_point(size = 1.6) +
  scale_colour_manual(values = CITY_COLOURS) +
  scale_y_continuous(labels = scales::percent) +
  theme_minimal(base_size = 13) + theme(legend.position = "bottom", legend.box = "vertical") +
  guides(colour = guide_legend(nrow = 2)) +
  labs(title = "Vancouver vs Victoria: efficiency as stops are removed",
       subtitle = "Targeted = highest betweenness first; random = mean of 10 runs",
       x = "Stops removed (% of network)", y = "Efficiency (% of intact network)", colour = NULL, linetype = NULL)
save_plot(p_cmp, "comparison_removal", 7, 5.6)

lorenz <- rbindlist(lapply(names(cities), function(n) {
  b <- sort(V(cities[[n]]$g)$btw, decreasing = TRUE)
  data.table(network = n, stop_share = seq_along(b) / length(b), btw_share = cumsum(b) / sum(b))
}))
lorenz <- lorenz[, .SD[unique(c(seq(1, .N, by = max(1, .N %/% 400)), .N))], by = network]
p_lor <- ggplot(lorenz, aes(100 * stop_share, 100 * btw_share, colour = network)) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", colour = "grey60") +
  geom_line(linewidth = 1.1) +
  scale_colour_manual(values = CITY_COLOURS) +
  coord_cartesian(xlim = c(0, 30)) +
  theme_minimal(base_size = 13) + theme(legend.position = "bottom") +
  guides(colour = guide_legend(nrow = 2)) +
  labs(title = "How concentrated is through-traffic?",
       subtitle = "Cumulative share of all betweenness held by the top x% of stops",
       x = "Top stops (% of network, ranked by betweenness)", y = "Share of total betweenness (%)", colour = NULL)
save_plot(p_lor, "comparison_concentration", 7, 5.6)
