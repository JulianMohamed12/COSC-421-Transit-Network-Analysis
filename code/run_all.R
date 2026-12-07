# run_all.R - runs the full analysis pipeline in order.
# From the repo root:  Rscript code/run_all.R
# Outputs: output/tables/*.csv, output/figures/*.png
# Takes about 10 minutes (the adaptive attack in 03 and the rebuilds in 07/08 are the slow parts).

source(if (file.exists("00_setup.R")) "00_setup.R" else file.path("code", "00_setup.R"))

SCRIPTS <- c("01_build_network.R",      # TransLink graph
             "02_centrality.R",         # summary, RQ1 bottlenecks, RQ3 hidden bottlenecks
             "03_resilience.R",         # RQ2 station removal (static, adaptive, random)
             "04_mode_comparison.R",    # RQ4 bus vs rapid transit
             "05_hubs_and_lines.R",     # hubs (station + bus bays), hub closures, line shutdowns
             "06_neighbourhoods.R",     # communities and which neighbourhoods lose access
             "07_sensitivity.R",        # walking radius, service day, waiting time
             "08_bctransit_compare.R")  # BC Transit Victoria comparison

for (s in SCRIPTS) {
  cat("\n==========", s, "==========\n")
  set.seed(421)
  source(file.path(ROOT, "code", s), echo = FALSE)
}
cat("\nAll done. Tables in", TAB_DIR, "| figures in", FIG_DIR, "\n")
