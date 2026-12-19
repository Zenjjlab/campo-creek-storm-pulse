# Storm Pulse Through Campo Creek

This project models the movement of a storm pulse through the Campo Creek synthetic stream network.

## Project Components

- `index.qmd` — Quarto report source
- `index.html` — rendered HTML report
- `data/campo_creek_final_map.png` — final basin and network map
- `data/campo_creek_three_panel_static.png` — static storm-event summary
- `data/campo_creek_storm_animation.gif` — routed storm-pulse animation
- `data/campo_creek_network.gpkg` — validated stream network
- `data/event.csv` — event observations
- `data/event_with_effective_precipitation.csv` — calculated effective precipitation
- `data/event_runoff_coefficient_summary.csv` — event runoff summary
- `data/routing_model_summary.csv` — routing model summary

## Methods

The project uses one gage-delineated basin and one storm event. The stream network was prepared in ArcGIS Pro and analyzed in RStudio.

The animation uses:

- Observed hourly precipitation
- Observed discharge
- An event-derived runoff coefficient
- Effective precipitation
- Strahler stream order
- Length-based cumulative travel time

The effective pulse routing is a simplified modeling approach. It does not represent measured water velocity, reach-scale discharge, flood depth, or two-dimensional inundation.

## Software

- ArcGIS Pro
- RStudio
- R packages: `sf`, `terra`, `readr`, `lubridate`, and `dplyr`
- Quarto

## Reproduction

1. Open the project in RStudio.
2. Run the final Campo Creek animation script.
3. Render `index.qmd`.
4. Open the resulting `index.html`.

## Coordinate Reference System

NAD 1983 UTM Zone 11N, EPSG:26911.