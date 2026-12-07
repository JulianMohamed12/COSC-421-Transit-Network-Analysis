# gtfs_network.R
# build_transit_network(): turns a GTFS zip into the directed, travel-time
# weighted, multimodal stop graph used throughout the project.
#
# It is a function so the same rules can be re-run with different settings:
#   - 01_build_network.R   : TransLink baseline (the main network)
#   - 06_sensitivity.R     : other walking radii, service days, waiting time
#   - 07_bctransit_compare.R: BC Transit Victoria, for a design comparison
#
# Nodes : stops. Platforms with a parent station are merged into it, and
#         West Coast Express platforms are matched to their SkyTrain station
#         by name, so a station is a single node.
# Edges : (1) ride edges: a direct ride between two consecutive stops on any
#             trip that runs on service_date. Weight = median scheduled travel
#             time in minutes. Tagged by mode.
#         (2) walking transfer edges from transfers.txt.
#         (3) extra walking edges between each rapid transit station and every
#             stop within walk_radius_m (transfers.txt misses many of these).
#         (4) only when the feed has no transfers.txt (BC Transit), or when
#             use_feed_transfers = FALSE: walking edges between any two stops
#             within fallback_walk_m, so that the two sides of a street and the
#             bays of an exchange are joined. Setting use_feed_transfers = FALSE
#             on TransLink gives a like-for-like comparison with Victoria.
# Optional waiting time: when add_wait = TRUE every walking edge into stop v
# also costs half the average headway of the service leaving v (capped).

build_transit_network <- function(zip_path,
                                  service_date   = SERVICE_DATE,
                                  walk_radius_m  = WALK_RADIUS_M,
                                  add_wait       = FALSE,
                                  fallback_walk_m = FALLBACK_WALK_M,
                                  use_feed_transfers = TRUE,
                                  verbose        = TRUE) {
  say <- function(...) if (verbose) cat(sprintf(...), "\n", sep = "")

  # 1. Read GTFS
  gtfs_dir <- file.path(tempdir(), paste0("gtfs_", tools::file_path_sans_ext(basename(zip_path))))
  if (!dir.exists(gtfs_dir)) {
    dir.create(gtfs_dir, showWarnings = FALSE)
    unzip(zip_path, exdir = gtfs_dir)
  }
  has <- function(f) file.exists(file.path(gtfs_dir, f))
  read_gtfs_file <- function(f) {
    dt <- fread(file.path(gtfs_dir, f), colClasses = "character", na.strings = "", encoding = "UTF-8")
    setnames(dt, sub("^﻿", "", names(dt)))      # BC Transit files start with a byte-order mark
    dt
  }

  stops      <- read_gtfs_file("stops.txt")
  routes     <- read_gtfs_file("routes.txt")
  trips      <- read_gtfs_file("trips.txt")
  stop_times <- read_gtfs_file("stop_times.txt")
  calendar   <- if (has("calendar.txt"))       read_gtfs_file("calendar.txt")       else NULL
  cal_dates  <- if (has("calendar_dates.txt")) read_gtfs_file("calendar_dates.txt") else NULL
  transfers  <- if (has("transfers.txt"))      read_gtfs_file("transfers.txt")      else NULL
  for (col in c("parent_station", "location_type")) if (!col %in% names(stops)) stops[, (col) := NA_character_]

  raw_counts <- c(stops = nrow(stops), routes = nrow(routes), trips = nrow(trips), stop_times = nrow(stop_times))
  say("Raw feed: %d stops, %d routes, %d trips, %d stop_times",
      nrow(stops), nrow(routes), nrow(trips), nrow(stop_times))

  # 2. Keep only service running on service_date
  day_col  <- tolower(weekdays(service_date))
  date_str <- format(service_date, "%Y%m%d")
  active <- character(0)
  if (!is.null(calendar))
    active <- calendar[get(day_col) == "1" & start_date <= date_str & end_date >= date_str, service_id]
  if (!is.null(cal_dates)) {
    added   <- cal_dates[date == date_str & exception_type == "1", service_id]
    removed <- cal_dates[date == date_str & exception_type == "2", service_id]
    active  <- setdiff(union(active, added), removed)
  }

  routes[, route_type := as.integer(route_type)]
  routes[, mode := mode_from_route_type(route_type)]

  # HandyDART (route_type 715) is on-demand, not a fixed route network, so it is dropped
  trips <- trips[service_id %in% active]
  trips <- merge(trips[, .(trip_id, route_id)],
                 routes[mode != "Other", .(route_id, mode, route_short_name, route_long_name)],
                 by = "route_id")
  trips[, route_label := fifelse(is.na(route_short_name), route_long_name, route_short_name)]
  say("Service on %s (%s): %d trips on %d routes", service_date, day_col, nrow(trips), uniqueN(trips$route_id))

  # 3. Map platforms to stations (node ids)
  stops[, node_id := fifelse(!is.na(parent_station), parent_station, stop_id)]
  stations <- stops[location_type == "1", .(station_name = stop_name, station_id = stop_id)]
  wce <- stops[is.na(parent_station) & grepl(" @ West Coast Express$", stop_name)]
  n_wce <- 0L
  if (nrow(wce) > 0) {
    wce[, station_name := sub(" @ West Coast Express$", "", stop_name)]
    wce <- merge(wce, stations, by = "station_name")
    stops[wce, node_id := i.station_id, on = "stop_id"]
    n_wce <- nrow(wce)
    say("Merged %d West Coast Express platforms into SkyTrain stations", n_wce)
  }
  stop_to_node <- stops[, .(stop_id, node_id)]

  # 4. Ride edges from consecutive stop_times
  st <- stop_times[trip_id %in% trips$trip_id,
                   .(trip_id, stop_id, stop_sequence = as.integer(stop_sequence),
                     arr = gtfs_time_to_sec(arrival_time),
                     dep = gtfs_time_to_sec(departure_time))]
  rm(stop_times)
  setorder(st, trip_id, stop_sequence)
  st[, `:=`(next_trip = shift(trip_id, -1L), next_stop = shift(stop_id, -1L), next_arr = shift(arr, -1L))]
  hops <- st[next_trip == trip_id, .(trip_id, from_stop = stop_id, to_stop = next_stop,
                                     dep, tt_min = (next_arr - dep) / 60)]
  rm(st); invisible(gc())

  hops <- merge(hops, trips[, .(trip_id, route_id, mode, route_label)], by = "trip_id")
  hops[, from := stop_to_node[.(hops$from_stop), on = "stop_id", node_id]]
  hops[, to   := stop_to_node[.(hops$to_stop),   on = "stop_id", node_id]]
  hops <- hops[from != to]                       # platform-to-platform inside one station
  n_negative <- hops[tt_min < 0, .N]
  hops <- hops[tt_min >= 0]

  ride_edges <- hops[, .(
    weight        = max(median(tt_min), MIN_EDGE_MIN),
    trips_per_day = .N,
    n_routes      = uniqueN(route_id),
    routes        = paste(sort(unique(route_label)), collapse = ";"),
    mode          = fifelse(any(mode != "Bus"), mode[mode != "Bus"][1], "Bus")
  ), by = .(from, to)]
  say("Ride edges: %d (dropped %d hops with negative times)", nrow(ride_edges), n_negative)

  coords    <- stops[, .(node_id = stop_id, lat = as.numeric(stop_lat), lon = as.numeric(stop_lon))]
  ride_node <- unique(c(hops$from, hops$to))
  all_nodes <- coords[node_id %in% ride_node]

  # Walking edges from point set A to every node within radius r
  walk_links <- function(from_ids, r) {
    if (length(from_ids) == 0 || r <= 0) return(data.table(from = character(), to = character(), weight = numeric()))
    rbindlist(lapply(from_ids, function(a) {
      ac <- coords[node_id == a][1]
      d  <- haversine_m(ac$lat, ac$lon, all_nodes$lat, all_nodes$lon)
      keep <- d <= r & all_nodes$node_id != a
      data.table(from = a, to = all_nodes$node_id[keep], weight = d[keep] / WALK_SPEED_M_PER_MIN)
    }))
  }

  # 5a. Transfers listed in the feed
  # transfer_type 4 rows are trip-specific (in-seat) transfers, not walks between stops.
  transfer_edges <- data.table(from = character(), to = character(), weight = numeric())
  if (use_feed_transfers && !is.null(transfers) && nrow(transfers) > 0) {
    if (!"from_trip_id" %in% names(transfers)) transfers[, from_trip_id := NA_character_]
    if (!"min_transfer_time" %in% names(transfers)) transfers[, min_transfer_time := NA_character_]
    walk <- transfers[is.na(from_trip_id) & from_stop_id != to_stop_id & transfer_type != "3",
                      .(from_stop = from_stop_id, to_stop = to_stop_id, w = as.numeric(min_transfer_time) / 60)]
    walk[is.na(w), w := DEFAULT_TRANSFER_MIN]
    walk[, from := stop_to_node[.(walk$from_stop), on = "stop_id", node_id]]
    walk[, to   := stop_to_node[.(walk$to_stop),   on = "stop_id", node_id]]
    walk <- walk[from != to & !is.na(from) & !is.na(to)]
    transfer_edges <- walk[, .(weight = max(min(w), MIN_EDGE_MIN)), by = .(from, to)]
  } else if (fallback_walk_m > 0) {
    # 5b. No transfers.txt: join every pair of stops within fallback_walk_m
    transfer_edges <- walk_links(ride_node, fallback_walk_m)
    transfer_edges[, weight := pmax(weight, MIN_EDGE_MIN)]
    say("Stop-to-stop walking rule: added %d walking links between stops within %d m", nrow(transfer_edges), fallback_walk_m)
  }
  transfer_edges <- transfer_edges[!ride_edges, on = .(from, to)]
  n_feed_transfers <- nrow(transfer_edges)

  # 5c. Proximity walking links around rapid transit stations
  rapid_nodes <- unique(hops[mode != "Bus", c(from, to)])
  near <- walk_links(rapid_nodes, walk_radius_m)
  near <- rbind(near, near[, .(from = to, to = from, weight)])
  near[, weight := pmax(weight, MIN_EDGE_MIN)]
  near <- unique(near, by = c("from", "to"))
  near <- near[!ride_edges, on = .(from, to)][!transfer_edges, on = .(from, to)]
  transfer_edges <- rbind(transfer_edges, near)
  transfer_edges[, `:=`(trips_per_day = NA_integer_, n_routes = 0L, routes = "", mode = "Transfer")]
  say("Transfer edges: %d (incl. %d added by %d m rapid transit proximity rule)",
      nrow(transfer_edges), nrow(near), walk_radius_m)

  # 6. Optional waiting time on walking edges: half the average headway at the
  #    stop you walk to, measured over the core service day (06:00-22:00).
  if (add_wait) {
    window_min <- (WAIT_WINDOW[2] - WAIT_WINDOW[1]) * 60
    deps <- hops[dep >= WAIT_WINDOW[1] * 3600 & dep < WAIT_WINDOW[2] * 3600, .(departures = .N), by = .(node = from)]
    deps[, wait_min := pmin(0.5 * window_min / departures, WAIT_CAP_MIN)]
    transfer_edges[deps, weight := weight + i.wait_min, on = .(to = node)]
    transfer_edges[!to %in% deps$node, weight := weight + WAIT_CAP_MIN]
    say("Waiting time added to transfer edges (median wait %.1f min)", median(deps$wait_min))
  }

  edges <- rbind(ride_edges, transfer_edges, use.names = TRUE)

  # 7. Node table
  used_nodes <- unique(c(edges$from, edges$to))
  node_info <- stops[stop_id %in% used_nodes,
                     .(name = stop_id, stop_name, lat = as.numeric(stop_lat), lon = as.numeric(stop_lon))]
  served <- rbind(hops[, .(node = from, route_id, mode)], hops[, .(node = to, route_id, mode)])
  node_routes <- served[, .(routes_served = uniqueN(route_id),
                            node_mode = fifelse(any(mode != "Bus"), "Rapid transit", "Bus")),
                        by = .(name = node)]
  node_info <- merge(node_info, node_routes, by = "name", all.x = TRUE)
  node_info[is.na(routes_served), `:=`(routes_served = 0L, node_mode = "Transfer only")]
  setcolorder(node_info, "name")

  # 8. Graph
  edges[, mode_group := fifelse(mode == "Bus", "Bus", fifelse(mode == "Transfer", "Transfer", "Rapid transit"))]
  g <- graph_from_data_frame(edges, directed = TRUE, vertices = node_info)
  say("Graph built: %d nodes, %d edges (%s)", vcount(g), ecount(g),
      paste(names(table(E(g)$mode)), table(E(g)$mode), sep = "=", collapse = ", "))

  list(g = g, edges = edges, nodes = node_info,
       info = list(raw = raw_counts, trips = nrow(trips), routes = uniqueN(trips$route_id),
                   n_wce = n_wce, n_feed_transfers = n_feed_transfers, n_proximity = nrow(near)))
}
