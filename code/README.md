# Code

All analysis is in R (igraph, data.table, ggplot2, scales). Tested with R 4.3.2 and igraph 2.1.4.

Run everything from the repo root (about 10 minutes):

```
Rscript code/run_all.R
```

Each numbered script can also be run on its own; it builds whatever earlier output it needs.

| Script | What it does |
|---|---|
| `00_setup.R` | Packages, paths, settings (service dates, walking radius, hub radius) and helper functions |
| `gtfs_network.R` | `build_transit_network()`: turns a GTFS zip into the directed, travel-time weighted multimodal stop graph |
| `01_build_network.R` | Builds the baseline TransLink graph (Wednesday 18 Nov 2026) |
| `02_centrality.R` | Network summary, random-graph baseline, degree / betweenness / harmonic closeness, RQ1 bottlenecks, RQ3 hidden bottlenecks, network map |
| `03_resilience.R` | RQ2: static and adaptive betweenness attacks, routes-served attack and random removal; single-station shutdowns |
| `04_mode_comparison.R` | RQ4: bus vs rapid transit structure, mode removal, bus substitution ratio for each rail link |
| `05_hubs_and_lines.R` | Groups each station with its bus bays into a hub, hub-level centrality, hub closures, whole-line shutdowns |
| `06_neighbourhoods.R` | Louvain communities as network neighbourhoods; which neighbourhoods lose access in each disruption |
| `07_sensitivity.R` | Re-runs the key results with other walking radii, weekend service and waiting time |
| `08_bctransit_compare.R` | BC Transit Victoria comparison network (network design and resilience) |
| `main.R` | Earlier single-file draft (needs `tidytransit`); replaced by the numbered scripts |

## Data

| File | Source |
|---|---|
| `transit_data.zip` | TransLink GTFS static feed (TransLink Open API / Developer Resources), downloaded 29 Oct 2026, service 7 Sep 2026 - 3 Jan 2027 |
| `bctransit_victoria.zip` | BC Transit GTFS static feed for the Victoria Regional Transit System (operator 48), downloaded 5 Dec 2026 from `https://bct.tmix.se/Tmix.Cap.TdExport.WebApi/gtfs/?operatorIds=48`; `shapes.txt` removed to save space |

Outputs go to `output/tables/` (CSV) and `output/figures/` (PNG).
