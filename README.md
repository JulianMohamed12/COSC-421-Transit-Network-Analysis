# COSC-421-Transit-Network-Analysis

## Description
Network science analysis of the Metro Vancouver (TransLink) transit network, with BC Transit's Victoria system as a comparison network. COSC 421 final project.

We model the network as a directed graph of stops weighted by scheduled travel time, with bus, SkyTrain, West Coast Express, SeaBus and walking-transfer edges. We use it to answer four research questions:

1. **RQ1** Which stations are the biggest bottlenecks and points of failure?
2. **RQ2** How well does the network hold up when key stations, hubs or whole lines are removed?
3. **RQ3** Which stops have many routes but are poor for getting across town (hidden bottlenecks)?
4. **RQ4** Do buses and rapid transit play different roles, or do they duplicate each other?

## Reproducing the results
Requires R (4.3+) with `data.table`, `igraph`, `ggplot2` and `scales`.

```
Rscript code/run_all.R
```

All data are in `code/` (GTFS zip files). Results are written to `output/tables/` and `output/figures/`. See [code/README.md](code/README.md) for what each script does.

## Team
Julian Mohamed, Leo Cabral, Michael Montgomery, Vinay Dhillon
