# 05_hubs_and_lines.R
# Extends RQ1-RQ3 from single stops to the level people experience:
#
# Part A - hubs. In GTFS a station and the bus bays of its exchange are separate
#          stops, so "Surrey Central Station" (rail only) and "Surrey Central
#          Station @ Bay 14" look unrelated. A hub = one rapid transit station
#          plus every stop within HUB_RADIUS_M (each stop joins its nearest
#          station). We contract each hub to one node and recompute centrality.
# Part B - hub closures: delete a whole hub (station + its bays) from the
#          stop-level graph and measure the loss, versus closing only the
#          station node as in 03_resilience.R.
# Part C - line shutdowns: remove every ride edge served only by one line
#          (Expo, Millennium, Canada, WCE, SeaBus and the six RapidBus R-lines)
#          and measure what is lost.

if (!exists("ROOT")) source(if (file.exists("00_setup.R")) "00_setup.R" else file.path("code", "00_setup.R"))
g <- load_graph()
if (is.null(V(g)$betweenness)) { source(file.path(ROOT, "code", "02_centrality.R")); g <- readRDS(GRAPH_RDS) }

N0      <- vcount(g)
set.seed(421)
SOURCES <- sample(V(g)$name, N_EFFICIENCY_SOURCES)
E0      <- sampled_efficiency(g, SOURCES, N0)
nodes   <- as.data.table(as_data_frame(g, what = "vertices"))

# Part A: hub assignment
stations <- nodes[node_mode == "Rapid transit", .(station = name, hub_name = sub(" Station$", "", stop_name),
                                                  slat = lat, slon = lon)]
others <- nodes[node_mode != "Rapid transit", .(name, lat, lon)]
nearest <- rbindlist(lapply(seq_len(nrow(others)), function(i) {
  d <- haversine_m(others$lat[i], others$lon[i], stations$slat, stations$slon)
  j <- which.min(d)
  if (d[j] <= HUB_RADIUS_M) data.table(name = others$name[i], station = stations$station[j], dist_m = d[j]) else NULL
}))
hub_map <- rbind(stations[, .(name = station, station, dist_m = 0)], nearest)
hub_map <- merge(hub_map, stations[, .(station, hub_name)], by = "station")
nodes[, hub := name]
nodes[hub_map, hub := i.station, on = "name"]
cat(sprintf("Hubs: %d rapid transit stations absorb %d nearby bus stops (radius %d m)\n",
            nrow(stations), nrow(nearest), HUB_RADIUS_M))
save_table(hub_map[, .(hub = hub_name, stop_id = name, stop_name = nodes[.(hub_map$name), on = "name", stop_name],
                       dist_m = round(dist_m))][order(hub, dist_m)], "hub_membership")

# Routes served by each hub = distinct route labels on ride edges touching any member
el <- as.data.table(as_data_frame(g, what = "edges"))
ride <- el[mode != "Transfer", .(node = c(from, to), routes = c(routes, routes))]
ride <- ride[, .(route = unlist(strsplit(routes, ";", fixed = TRUE))), by = node]
ride[nodes, hub := i.hub, on = .(node = name)]
hub_routes <- ride[, .(routes_served = uniqueN(route)), by = hub]

# Contract: every member maps to its hub id; drop edges inside a hub
el[nodes, hf := i.hub, on = .(from = name)]
el[nodes, ht := i.hub, on = .(to = name)]
hel <- el[hf != ht, .(weight = min(weight), mode_group = mode_group[which.min(weight)]), by = .(from = hf, to = ht)]
hv <- nodes[, .(stops_in_hub = .N, lat = lat[name == hub][1], lon = lon[name == hub][1]), by = .(name = hub)]
hv[nodes, stop_name := i.stop_name, on = "name"]
hv[stations, stop_name := paste(i.hub_name, "(hub)"), on = .(name = station)]
hv[hub_routes, routes_served := i.routes_served, on = .(name = hub)]
hv[is.na(routes_served), routes_served := 0L]
hv[, is_hub := name %in% stations$station]
gh <- graph_from_data_frame(hel, directed = TRUE, vertices = hv[, .(name, stop_name, lat, lon, routes_served, stops_in_hub, is_hub)])
cat(sprintf("Hub-level graph: %d nodes, %d edges\n", vcount(gh), ecount(gh)))

V(gh)$betweenness <- betweenness(gh, directed = TRUE, weights = E(gh)$weight, normalized = TRUE)
V(gh)$closeness   <- harmonic_centrality(gh, mode = "out", weights = E(gh)$weight, normalized = TRUE)
hm <- as.data.table(as_data_frame(gh, what = "vertices"))

# Compare rankings: station node alone vs whole hub
stop_rank <- nodes[node_mode == "Rapid transit", .(name, stop_betweenness = betweenness,
                                                    stop_rank = frank(-betweenness, ties.method = "min"))]
hub_tab <- hm[is_hub == TRUE][order(-betweenness)]
hub_tab[, hub_rank := .I]
hub_tab <- merge(hub_tab, stop_rank, by = "name")[order(hub_rank)]
top_hubs <- hub_tab[1:15, .(hub = sub(" \\(hub\\)$", "", stop_name), stops_in_hub, routes_served,
                            hub_betweenness = round(betweenness, 4), hub_rank,
                            station_only_rank = stop_rank)]
cat("\n--- HUB LEVEL: TOP 15 HUBS BY BETWEENNESS ---\n"); print(top_hubs)
save_table(top_hubs, "rq1_top_hubs")

top_hub_routes <- hm[order(-routes_served)][1:15, .(stop_name, stops_in_hub, routes_served,
                                                    betweenness = round(betweenness, 4),
                                                    closeness = round(closeness, 4))]
cat("\n--- HUB LEVEL: TOP 15 BY ROUTES SERVED ---\n"); print(top_hub_routes)
save_table(top_hub_routes, "rq1_top_hubs_by_routes")

# Hidden bottlenecks at hub level (same rule as RQ3)
hm[, hidden_score := as.numeric(scale(routes_served)) - as.numeric(scale(closeness))]
rc <- quantile(hm$routes_served, 0.95); cm <- median(hm$closeness)
hub_hidden <- hm[routes_served >= rc & closeness > 0 & closeness < cm][order(-hidden_score)][1:min(.N, 10),
                 .(stop_name, routes_served, closeness = round(closeness, 4),
                   closeness_pct = round(100 * ecdf(hm$closeness)(closeness)), hidden_score = round(hidden_score, 2))]
cat("\n--- HUB LEVEL: HIDDEN BOTTLENECKS ---\n"); print(hub_hidden)
save_table(hub_hidden, "rq3_hidden_bottlenecks_hubs")
hub_rho <- cor(hm$routes_served, hm$closeness, method = "spearman")
cat(sprintf("Hub level Spearman (routes served vs closeness): %.3f\n", hub_rho))
save_table(data.table(level = c("stop", "hub"),
                      spearman_routes_vs_closeness = c(cor(nodes$routes_served, nodes$closeness, method = "spearman"), hub_rho)),
           "rq3_spearman_by_level")
saveRDS(list(gh = gh, hub_map = hub_map, nodes = nodes), file.path(OUT_DIR, "hubs.rds"))

# Part B: hub closures vs station-only closures
hub_members <- split(nodes$name, nodes$hub)
base_lcc <- max(components(g, mode = "weak")$csize)
closure <- rbindlist(lapply(stations$station, function(s) {
  members <- hub_members[[s]]
  g_station <- delete_vertices(g, s)
  g_hub     <- delete_vertices(g, members)
  data.table(hub = stations[station == s, hub_name], stops_closed = length(members),
             station_only_loss_pct = round(100 * (1 - sampled_efficiency(g_station, SOURCES, N0) / E0), 2),
             whole_hub_loss_pct    = round(100 * (1 - sampled_efficiency(g_hub, SOURCES, N0) / E0), 2),
             stops_cut_off = base_lcc - length(members) - max(components(g_hub, mode = "weak")$csize))
}))
setorder(closure, -whole_hub_loss_pct)
cat("\n--- HUB CLOSURES (station + bus bays) ---\n"); print(closure[1:15])
save_table(closure, "rq2_hub_closures")

# Targeted hub removal (by hub betweenness) vs targeted station removal
STEPS <- c(0, 1, 2, 3, 5, 10, 15, 20)
hub_order <- hub_tab$name
station_order <- stop_rank[order(stop_rank)]$name
hub_curve <- rbindlist(lapply(STEPS, function(k) {
  gs <- if (k == 0) g else delete_vertices(g, station_order[seq_len(k)])
  gh_ <- if (k == 0) g else delete_vertices(g, unlist(hub_members[hub_order[seq_len(k)]]))
  data.table(removed = k,
             `Station nodes only` = sampled_efficiency(gs, SOURCES, N0) / E0,
             `Whole hubs (station + bays)` = sampled_efficiency(gh_, SOURCES, N0) / E0)
}))
cat("\n--- TARGETED REMOVAL: STATIONS VS WHOLE HUBS ---\n"); print(hub_curve)
save_table(hub_curve, "rq2_hub_vs_station_removal")

# Part C: line shutdowns
LINES <- c("Expo Line", "Millennium Line", "Canada Line", "WCE", "SeaBus",
           "R1", "R2", "R3", "R4", "R5", "R6")
line_scenario <- function(line) {
  only_this <- vapply(strsplit(E(g)$routes, ";", fixed = TRUE), function(r) length(r) > 0 && all(r == line), logical(1))
  gr <- delete_edges(g, E(g)[only_this])
  data.table(line = line, edges_removed = sum(only_this),
             efficiency_pct = round(100 * sampled_efficiency(gr, SOURCES, N0) / E0, 2),
             largest_component_pct = round(100 * largest_component_share(gr, N0, "weak"), 2))
}
lines_tab <- rbindlist(lapply(LINES, line_scenario))
lines_tab[, efficiency_loss_pct := round(100 - efficiency_pct, 2)]
setorder(lines_tab, -efficiency_loss_pct)
lines_tab[line == "WCE", line := "West Coast Express"]
lines_tab[, type := fifelse(line %in% c("Expo Line", "Millennium Line", "Canada Line"), "SkyTrain",
                     fifelse(line %in% c("West Coast Express", "SeaBus"), line, "RapidBus"))]
cat("\n--- LINE SHUTDOWNS ---\n"); print(lines_tab)
save_table(lines_tab, "rq2_line_shutdowns")

# Figures
p_lines <- ggplot(lines_tab, aes(reorder(line, efficiency_loss_pct), efficiency_loss_pct, fill = type)) +
  geom_col(width = 0.7) +
  geom_text(aes(label = sprintf("%.1f%%", efficiency_loss_pct)), hjust = -0.15, size = 3.4) +
  coord_flip() +
  scale_fill_manual(values = c("SkyTrain" = "#0033a0", "West Coast Express" = "#87189d", "SeaBus" = "#746661",
                               "RapidBus" = "#008522")) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.15))) +
  theme_minimal(base_size = 13) + theme(legend.position = "bottom") +
  labs(title = "RQ2: Efficiency lost when a whole line shuts down",
       x = NULL, y = "Network efficiency lost (%)", fill = NULL)
save_plot(p_lines, "rq2_line_shutdowns", 7.5, 5.5)

top_closure <- closure[1:12]
cl_long <- melt(top_closure, id.vars = "hub", measure.vars = c("station_only_loss_pct", "whole_hub_loss_pct"),
                variable.name = "what", value.name = "loss")
cl_long[, what := factor(what, levels = c("station_only_loss_pct", "whole_hub_loss_pct"),
                         labels = c("Station node only", "Whole hub (station + bus bays)"))]
cl_long[, hub := factor(hub, levels = rev(top_closure$hub))]
p_closure <- ggplot(cl_long, aes(hub, loss, fill = what)) +
  geom_col(position = position_dodge(width = 0.75), width = 0.7) +
  coord_flip() +
  scale_fill_manual(values = c("Station node only" = "#f2a7a7", "Whole hub (station + bus bays)" = "#d53f3f")) +
  theme_minimal(base_size = 13) + theme(legend.position = "bottom") +
  labs(title = "RQ2: Closing a station vs closing the whole hub",
       subtitle = "Twelve hubs whose closure costs the most efficiency",
       x = NULL, y = "Network efficiency lost (%)", fill = NULL)
save_plot(p_closure, "rq2_hub_closures", 7.5, 5.5)
