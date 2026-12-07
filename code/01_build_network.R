# 01_build_network.R
# Builds the baseline TransLink network (Wednesday 18 Nov 2026, 400 m
# walking radius around rapid transit, in-vehicle travel time only) with
# build_transit_network() from gtfs_network.R, and saves it for the
# later scripts.

if (!exists("ROOT")) source(if (file.exists("00_setup.R")) "00_setup.R" else file.path("code", "00_setup.R"))

net <- build_transit_network(ZIP_PATH, SERVICE_DATE, WALK_RADIUS_M)
g   <- net$g

saveRDS(g, GRAPH_RDS)
save_table(net$nodes, "nodes")
save_table(net$edges, "edges")
