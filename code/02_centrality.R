# 02_centrality.R
# Network-level summary + node centrality.
#   RQ1: Which stations are the biggest bottlenecks / points of failure?
#   RQ3: Which stations have many routes but are poor for getting across town?

if (!exists("ROOT")) source(if (file.exists("00_setup.R")) "00_setup.R" else file.path("code", "00_setup.R"))
g <- load_graph()

# Network-level summary
ride_g <- subgraph_from_edges(g, E(g)[mode != "Transfer"], delete.vertices = FALSE)
deg_all <- degree(g, mode = "all")
scc <- components(g, mode = "strong")
wcc <- components(g, mode = "weak")

network_summary <- data.table(
  metric = c("Nodes", "Edges (all)", "Edges (rides only)", "Density",
             "Average in-degree (= out-degree)", "Average total degree",
             "Max total degree", "Weak components", "Largest weak component (% nodes)",
             "Strong components", "Largest strong component (% nodes)",
             "Average shortest path (hops)", "Average shortest path (minutes)",
             "Global clustering coefficient"),
  value = c(vcount(g), ecount(g), ecount(ride_g), edge_density(g),
            mean(degree(g, mode = "in")), mean(deg_all), max(deg_all),
            wcc$no, 100 * max(wcc$csize) / vcount(g),
            scc$no, 100 * max(scc$csize) / vcount(g),
            mean_distance(g, weights = NA, directed = TRUE, unconnected = TRUE),  # NA = ignore weights (hops)
            mean_distance(g, weights = E(g)$weight, directed = TRUE, unconnected = TRUE),
            transitivity(as_undirected(g, mode = "collapse"), type = "global"))
)
# Random-graph baseline: an Erdos-Renyi graph with the same number of nodes and
# edges. Shows whether the transit graph is more clustered / has longer paths
# than chance (it is spatial, so paths should be much longer).
set.seed(421)
g_er <- sample_gnm(vcount(g), ecount(g), directed = TRUE)
network_summary <- rbind(network_summary, data.table(
  metric = c("Average ride-only degree", "Degree assortativity (undirected)",
             "ER random graph: average shortest path (hops)", "ER random graph: clustering coefficient",
             "Diameter (minutes, largest strong component)"),
  value = c(mean(degree(ride_g, mode = "all")),
            assortativity_degree(as_undirected(g, mode = "collapse"), directed = FALSE),
            mean_distance(g_er, directed = TRUE, unconnected = TRUE),
            transitivity(as_undirected(g_er, mode = "collapse"), type = "global"),
            diameter(induced_subgraph(g, which(scc$membership == which.max(scc$csize))),
                     directed = TRUE, weights = E(induced_subgraph(g, which(scc$membership == which.max(scc$csize))))$weight))
))
cat("\n--- NETWORK SUMMARY ---\n"); print(network_summary)
save_table(network_summary, "network_summary")

# Node centrality
cat("\nComputing betweenness and harmonic closeness (weighted by travel time)...\n")
t0 <- Sys.time()
V(g)$degree_in    <- degree(g, mode = "in")
V(g)$degree_out   <- degree(g, mode = "out")
V(g)$degree       <- deg_all
V(g)$ride_degree  <- degree(ride_g, mode = "all")
V(g)$betweenness  <- betweenness(g, directed = TRUE, weights = E(g)$weight, normalized = TRUE)
# Harmonic closeness instead of classic closeness: the directed graph is not
# strongly connected, and classic closeness is undefined/misleading there.
V(g)$closeness    <- harmonic_centrality(g, mode = "out", weights = E(g)$weight, normalized = TRUE)
cat(sprintf("Done in %.1f s\n", as.numeric(difftime(Sys.time(), t0, units = "secs"))))

# Articulation points (on the undirected version): stops whose loss splits the network
art <- articulation_points(as_undirected(g, mode = "collapse"))
V(g)$articulation <- V(g)$name %in% art$name

metrics <- as.data.table(as_data_frame(g, what = "vertices"))
setorder(metrics, -betweenness)
save_table(metrics, "node_metrics")
saveRDS(g, GRAPH_RDS)   # keep the centrality scores on the graph for later scripts

# RQ1: bottlenecks
top_betweenness <- metrics[1:15, .(stop_name, node_mode, routes_served, degree,
                                   betweenness = round(betweenness, 4), articulation)]
cat("\n--- RQ1: TOP 15 BOTTLENECKS (weighted betweenness) ---\n"); print(top_betweenness)
save_table(top_betweenness, "rq1_top_betweenness")

top_total_degree <- metrics[order(-degree)][1:15, .(stop_name, node_mode, degree, ride_degree, routes_served,
                                                    betweenness = round(betweenness, 4))]
cat("\n--- RQ1: TOP 15 STOPS BY TOTAL DEGREE ---\n"); print(top_total_degree)
save_table(top_total_degree, "rq1_top_degree")

top_degree <- metrics[order(-routes_served)][1:15, .(stop_name, node_mode, routes_served, degree,
                                                     betweenness = round(betweenness, 4))]
cat("\n--- RQ1: TOP 15 STOPS BY ROUTES SERVED ---\n"); print(top_degree)
save_table(top_degree, "rq1_top_routes_served")

cat(sprintf("\nArticulation points (single stops whose loss splits the network): %d of %d\n",
            length(art), vcount(g)))
save_table(metrics[articulation == TRUE][1:min(.N, 25),
                   .(stop_name, node_mode, routes_served, betweenness)], "rq1_top_articulation_points")

# RQ3: hidden bottlenecks
# Degree in a stop-level GTFS graph is almost always 2-4, so "number of routes
# serving the stop" is the better measure of how connected a stop looks.
# A hidden bottleneck is a stop in the top 5% for routes served whose
# closeness is still below the network median. Score = z(routes) - z(closeness).
# Stops with closeness 0 are sinks (end-of-line stops with no outgoing ride);
# they are excluded here and reported separately as a data artefact.
sinks <- metrics[closeness == 0]
cat(sprintf("\nSink stops (no outgoing edges, closeness = 0): %d\n", nrow(sinks)))
save_table(sinks[, .(stop_name, node_mode, routes_served)], "sink_stops")

metrics[, z_routes := as.numeric(scale(routes_served))]
metrics[, z_close  := as.numeric(scale(closeness))]
metrics[, hidden_score := z_routes - z_close]
route_cut <- quantile(metrics$routes_served, 0.95)
close_median <- median(metrics$closeness)

hidden <- metrics[routes_served >= route_cut & closeness > 0 & closeness < close_median][order(-hidden_score)][1:min(.N, 15),
            .(stop_name, node_mode, routes_served, closeness = round(closeness, 4),
              closeness_pct = round(100 * ecdf(metrics$closeness)(closeness)),
              hidden_score = round(hidden_score, 2))]
cat(sprintf("\n--- RQ3: HIDDEN BOTTLENECKS (top 5%% by routes served, i.e. >= %d routes, closeness below median) ---\n", route_cut))
print(hidden)
save_table(hidden, "rq3_hidden_bottlenecks")

rho <- cor(metrics$routes_served, metrics$closeness, method = "spearman")
cat(sprintf("Spearman correlation, routes served vs closeness: %.3f\n", rho))

# How strongly do the different centrality measures agree? (Spearman)
cent_cols <- c("degree", "ride_degree", "routes_served", "betweenness", "closeness")
cent_cor <- as.data.table(round(cor(metrics[, ..cent_cols], method = "spearman"), 3), keep.rownames = "metric")
cat("\n--- SPEARMAN CORRELATION BETWEEN CENTRALITY MEASURES ---\n"); print(cent_cor)
save_table(cent_cor, "centrality_correlations")

# Figures
p_deg <- ggplot(metrics, aes(degree)) +
  geom_bar(fill = "#2b6cb0") +
  scale_y_log10() +
  theme_minimal(base_size = 13) +
  labs(title = "Degree distribution (all edges)", x = "Total degree", y = "Number of stops (log scale)")
save_plot(p_deg, "degree_distribution", 7, 4.5)

p_rq3 <- ggplot(metrics, aes(routes_served, closeness, colour = node_mode)) +
  geom_jitter(alpha = 0.35, size = 0.8, width = 0.25, height = 0) +
  geom_point(data = metrics[stop_name %in% hidden$stop_name], colour = "black", shape = 21, size = 2.5) +
  scale_colour_manual(values = c("Bus" = "#8aa1b1", "Rapid transit" = "#d53f3f", "Transfer only" = "grey70")) +
  theme_minimal(base_size = 12) + theme(legend.position = "bottom") +
  guides(colour = guide_legend(override.aes = list(size = 3, alpha = 1))) +
  labs(title = "RQ3: Routes served vs. harmonic closeness",
       subtitle = "Circled = top hidden bottlenecks (many routes, low closeness)",
       x = "Routes serving the stop", y = "Harmonic closeness (travel-time weighted)", colour = NULL)
save_plot(p_rq3, "rq3_routes_vs_closeness", 8, 4.6)

# Geographic network map, rapid transit coloured by line, nodes sized by betweenness
LINE_COLOURS <- c("Bus" = "#b8c4d0", "Expo Line" = "#0033a0", "Millennium Line" = "#e0a800",
                  "Canada Line" = "#007c9f", "West Coast Express" = "#87189d", "SeaBus" = "#746661")
line_of <- function(mode, routes) fcase(mode == "Bus", "Bus",
                                        grepl("Expo", routes), "Expo Line",
                                        grepl("Millennium", routes), "Millennium Line",
                                        grepl("Canada", routes), "Canada Line",
                                        mode == "West Coast Express", "West Coast Express",
                                        mode == "SeaBus", "SeaBus", default = "Bus")
el <- as.data.table(as_data_frame(g, what = "edges"))
coords <- metrics[, .(name, lat, lon)]
el <- merge(el, coords[, .(from = name, x = lon, y = lat)], by = "from")
el <- merge(el, coords[, .(to = name, xend = lon, yend = lat)], by = "to")
el <- el[mode != "Transfer"]
el[, line := factor(line_of(mode, routes), levels = names(LINE_COLOURS))]
setorder(el, line)

top_b <- metrics[1:15]
top_b[, label := sub(" Station$", "", stop_name)]
top_b[, vj := fifelse(label %in% c("Columbia", "Coquitlam Central"), 1.7, -0.7)]   # avoid overlapping labels
p_map <- ggplot() +
  geom_segment(data = el, aes(x, y, xend = xend, yend = yend, colour = line,
                              linewidth = line == "Bus"), lineend = "round") +
  geom_point(data = top_b, aes(lon, lat, size = betweenness), shape = 21, fill = "#d53f3f",
             colour = "black", alpha = 0.9) +
  geom_label(data = top_b[1:8], aes(lon, lat, label = label, vjust = vj), size = 2.6,
             label.size = 0, fill = alpha("white", 0.75), label.padding = unit(0.1, "lines")) +
  scale_colour_manual(values = LINE_COLOURS, drop = FALSE) +
  scale_linewidth_manual(values = c("TRUE" = 0.2, "FALSE" = 1.1), guide = "none") +
  scale_size_continuous(range = c(2, 6)) +
  coord_quickmap(xlim = c(-123.28, -122.55), ylim = c(49.00, 49.37)) +
  theme_void(base_size = 12) +
  theme(legend.position = "right") +
  labs(title = "Metro Vancouver transit network (TransLink GTFS, 18 Nov 2026)",
       subtitle = "Red points = 15 stops with the highest travel-time betweenness",
       colour = NULL, size = "Betweenness")
save_plot(p_map, "network_map_betweenness", 9.5, 6.6)
