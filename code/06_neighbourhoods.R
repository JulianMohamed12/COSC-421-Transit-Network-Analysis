# 06_neighbourhoods.R
# Which neighbourhoods lose the most when a hub closes or a line shuts down?
#
# 1. "Neighbourhoods" are found from the network itself with Louvain community
#    detection on the undirected graph, using 1 / travel time as the edge
#    weight (stops that are quick to travel between end up together).
#    Each community is named after its busiest stop (most routes served).
# 2. Stop accessibility = mean of 1 / travel time from the stop to a fixed
#    sample of destination stops (a local version of network efficiency).
# 3. For each disruption scenario we compute every stop's accessibility loss,
#    then summarise it by community and map it.

if (!exists("ROOT")) source(if (file.exists("00_setup.R")) "00_setup.R" else file.path("code", "00_setup.R"))
g <- load_graph()
hub_file <- file.path(OUT_DIR, "hubs.rds")
if (!file.exists(hub_file)) source(file.path(ROOT, "code", "05_hubs_and_lines.R"))
hubs <- readRDS(hub_file)
hub_members <- split(hubs$nodes$name, hubs$nodes$hub)
station_id  <- function(nm) V(g)$name[V(g)$stop_name == paste(nm, "Station")][1]

# 1. Communities
set.seed(421)
gu <- as_undirected(g, mode = "collapse", edge.attr.comb = list(weight = "min", "ignore"))
comm <- cluster_louvain(gu, weights = 1 / E(gu)$weight, resolution = 1)
V(g)$community <- membership(comm)[V(g)$name]
nodes <- as.data.table(as_data_frame(g, what = "vertices"))
# Name = main rapid transit station in the community; otherwise its main bus
# exchange / town centre stop; otherwise its busiest street, without the direction.
clean_name <- function(x) {
  x <- sub("^(Eastbound|Westbound|Northbound|Southbound) ", "", x)
  x <- sub(" @ .*$", "", x)
  trimws(sub(" (Station|Exchange|Loop)$", "", x))
}
nodes[, name_pref := fifelse(node_mode == "Rapid transit", 1L,
                     fifelse(grepl("Exchange|Station|Centre|Loop|Quay|Place", stop_name), 2L, 3L))]
comm_names <- nodes[order(name_pref, -betweenness, -routes_served), .(area = clean_name(stop_name[1]), stops = .N), by = community]
comm_names[, area := fifelse(duplicated(area) | duplicated(area, fromLast = TRUE),
                             paste0(area, " (", seq_len(.N), ")"), area), by = area]
nodes[comm_names, area := i.area, on = "community"]
cat(sprintf("Louvain: %d communities, modularity %.3f, median size %d stops\n",
            length(comm), modularity(comm), as.integer(median(sizes(comm)))))
save_table(data.table(communities = length(comm), modularity = modularity(comm),
                      median_size = median(sizes(comm)), largest = max(sizes(comm))), "community_summary")
save_table(comm_names[order(-stops)], "communities")

# 2. Accessibility to a fixed sample of destinations
set.seed(421)
TARGETS <- sample(V(g)$name, N_EFFICIENCY_SOURCES)
accessibility <- function(gr) {
  D <- distances(gr, v = intersect(TARGETS, V(gr)$name), to = V(gr), mode = "in", weights = E(gr)$weight)
  inv <- 1 / D; inv[!is.finite(inv)] <- 0
  reach <- colSums(is.finite(D) & D > 0)
  data.table(name = V(gr)$name, acc = colSums(inv) / length(TARGETS), reach = reach)
}
base <- accessibility(g)

drop_line <- function(gr, line) {
  only <- vapply(strsplit(E(gr)$routes, ";", fixed = TRUE), function(r) length(r) > 0 && all(r == line), logical(1))
  delete_edges(gr, E(gr)[only])
}
SCENARIOS <- list(
  "Commercial-Broadway hub closed" = function() delete_vertices(g, hub_members[[station_id("Commercial-Broadway")]]),
  "Columbia station closed"        = function() delete_vertices(g, station_id("Columbia")),
  "Expo Line shut down"            = function() drop_line(g, "Expo Line"),
  "Canada Line shut down"          = function() drop_line(g, "Canada Line")
)

impacts <- rbindlist(lapply(names(SCENARIOS), function(sc) {
  after <- accessibility(SCENARIOS[[sc]]())
  out <- merge(base, after, by = "name", all.x = TRUE, suffixes = c("_before", "_after"))
  out[, scenario := sc]
}))
impacts[, loss_pct := 100 * (1 - acc_after / acc_before)]
impacts[is.na(acc_after), loss_pct := NA_real_]               # the closed stops themselves
impacts[, cut_off := !is.na(reach_after) & reach_after < 0.5 * reach_before]
impacts <- merge(impacts, nodes[, .(name, stop_name, lat, lon, community, area)], by = "name")
impacts[, scenario := factor(scenario, levels = names(SCENARIOS))]

scenario_summary <- impacts[!is.na(loss_pct), .(
  mean_loss_pct   = round(mean(loss_pct), 2),
  stops_loss_10   = sum(loss_pct >= 10),
  stops_loss_25   = sum(loss_pct >= 25),
  stops_cut_off   = sum(cut_off)), by = scenario]
cat("\n--- ACCESSIBILITY LOSS BY SCENARIO ---\n"); print(scenario_summary)
save_table(scenario_summary, "rq2_scenario_accessibility")

by_area <- impacts[!is.na(loss_pct), .(stops = .N, mean_loss_pct = round(mean(loss_pct), 1),
                                       share_over_10 = round(100 * mean(loss_pct >= 10))),
                   by = .(scenario, area)]
top_areas <- by_area[stops >= 30][order(scenario, -mean_loss_pct)][, head(.SD, 5), by = scenario]
cat("\n--- MOST AFFECTED NEIGHBOURHOODS (communities with 30+ stops) ---\n"); print(top_areas)
save_table(top_areas, "rq2_most_affected_neighbourhoods")

# Figures
el <- as.data.table(as_data_frame(g, what = "edges"))[mode_group == "Rapid transit"]
el <- merge(el, nodes[, .(from = name, x = lon, y = lat)], by = "from")
el <- merge(el, nodes[, .(to = name, xend = lon, yend = lat)], by = "to")
XL <- c(-123.28, -122.62); YL <- c(49.02, 49.35)

plot_dt <- impacts[!is.na(loss_pct)]
plot_dt[, loss_cap := pmin(loss_pct, 30)]
setorder(plot_dt, loss_cap)
p_imp <- ggplot() +
  geom_point(data = plot_dt, aes(lon, lat, colour = loss_cap), size = 0.45) +
  geom_segment(data = el, aes(x, y, xend = xend, yend = yend), colour = "black", linewidth = 0.4) +
  scale_colour_gradientn(colours = c("#e8eef3", "#fdd49e", "#fc8d59", "#d7301f", "#7f0000"),
                         limits = c(0, 30), breaks = c(0, 10, 20, 30), labels = c("0", "10", "20", "30+")) +
  facet_wrap(~scenario, ncol = 2) +
  coord_quickmap(xlim = XL, ylim = YL) +
  theme_void(base_size = 12) +
  theme(strip.text = element_text(face = "bold", margin = margin(b = 4)), legend.position = "right") +
  labs(title = "Which neighbourhoods lose access when part of the network fails?",
       subtitle = "Each dot is a stop, coloured by % loss in accessibility (mean 1 / travel time to 300 sampled stops)",
       colour = "Loss (%)")
save_plot(p_imp, "rq2_neighbourhood_impact", 10, 7.4)

set.seed(7)
pal <- sample(grDevices::hcl.colors(length(comm), "Dark 3"))
lab <- nodes[, .(lon = median(lon), lat = median(lat), n = .N), by = .(community, area)][n >= 150]
p_comm <- ggplot(nodes, aes(lon, lat)) +
  geom_point(aes(colour = factor(community)), size = 0.5, show.legend = FALSE) +
  geom_label(data = lab, aes(label = area), size = 2.4, label.size = 0, fill = alpha("white", 0.8),
             label.padding = unit(0.1, "lines")) +
  scale_colour_manual(values = pal) +
  coord_quickmap(xlim = XL, ylim = YL) +
  theme_void(base_size = 12) +
  labs(title = sprintf("Network neighbourhoods: %d Louvain communities (modularity %.2f)", length(comm), modularity(comm)),
       subtitle = "Stops coloured by community; each large community is named after its main station or exchange")
save_plot(p_comm, "communities_map", 10, 7.5)
