# Campo Creek storm-event animation
#
# This script creates:
#   1. data/campo_creek_three_panel_static.png
#   2. data/campo_creek_animation_frames/frame_###.png
#   3. data/campo_creek_storm_animation.gif
#
# The animated network uses a length-based routed storm pulse. Reach
# line widths are grouped by Strahler order for display, while cumulative
# travel time controls when the effective-precipitation pulse arrives.

library(sf)
library(terra)
library(readr)
library(lubridate)
library(dplyr)

# -----------------------------------------------------------------------------
# 1. File paths and input data
# -----------------------------------------------------------------------------

if (!dir.exists("data")) {
  stop(
    "The current working directory does not contain a data folder.\n",
    "In RStudio, set the project folder as the working directory before running."
  )
}

gpkg <- "data/campo_creek_network.gpkg"
slope_display_file <- "data/campo_creek_slope_display_25m.tif"
hillshade_display_file <- "data/campo_creek_hillshade_display_25m.tif"
event_file <- "data/event.csv"

stopifnot(
  file.exists(gpkg),
  file.exists(slope_display_file),
  file.exists(hillshade_display_file),
  file.exists(event_file)
)

network <- sf::st_read(
  gpkg,
  layer = "campo_creek_network",
  quiet = TRUE
)

basin <- sf::st_read(
  gpkg,
  layer = "campo_creek_basin",
  quiet = TRUE
)

pour_point <- sf::st_read(
  gpkg,
  layer = "campo_creek_pour_point",
  quiet = TRUE
)

basin_union <- sf::st_union(basin)
basin_outline <- sf::st_sf(
  basin_id = "Campo Creek",
  geometry = basin_union
)

basin_area_m2 <- as.numeric(sf::st_area(basin_union))
basin_area_km2 <- basin_area_m2 / 1e6

# -----------------------------------------------------------------------------
# 2. Network classes, line widths, and elevation-based animation order
# -----------------------------------------------------------------------------

network <- network |>
  dplyr::mutate(
    strahler_order_grouped = dplyr::case_when(
      strahler_order %in% c(1, 2) ~ "1 / 2",
      strahler_order %in% c(3, 4) ~ "3 / 4",
      strahler_order == 5 ~ "5",
      strahler_order == 6 ~ "6",
      strahler_order == 7 ~ "7",
      strahler_order == 8 ~ "8",
      TRUE ~ NA_character_
    ),
    strahler_order_grouped = factor(
      strahler_order_grouped,
      levels = c("1 / 2", "3 / 4", "5", "6", "7", "8")
    )
  )

line_width_by_class <- c(
  "1 / 2" = 1.00,
  "3 / 4" = 1.25,
  "5" = 1.50,
  "6" = 1.75,
  "7" = 2.00,
  "8" = 2.25
)

network$network_line_width <- unname(
  line_width_by_class[
    as.character(network$strahler_order_grouped)
  ]
)

network$mean_reach_elevation_m <- rowMeans(
  cbind(network$elev_up_m, network$elev_dn_m),
  na.rm = TRUE
)

if (anyNA(network$mean_reach_elevation_m)) {
  stop("The network contains reaches without usable endpoint elevations.")
}

animation_orders <- sort(unique(network$strahler_order))
animation_orders <- animation_orders[!is.na(animation_orders)]

if (length(animation_orders) != 8 ||
    any(animation_orders != seq(1, 8))) {
  stop(
    "The expected original Strahler orders 1 through 8 were not found.\n",
    "Found: ", paste(animation_orders, collapse = ", ")
  )
}

order_group_label <- c(
  "1" = "1 / 2",
  "2" = "1 / 2",
  "3" = "3 / 4",
  "4" = "3 / 4",
  "5" = "5",
  "6" = "6",
  "7" = "7",
  "8" = "8"
)

# 0 = highest reach in its original order; 1 = lowest reach in its order.
network$elevation_progress_within_order <- ave(
  network$mean_reach_elevation_m,
  network$strahler_order,
  FUN = function(x) {
    x_min <- min(x, na.rm = TRUE)
    x_max <- max(x, na.rm = TRUE)

    if (x_max == x_min) {
      return(rep(0, length(x)))
    }

    (x_max - x) / (x_max - x_min)
  }
)

# Network routing helper. Each reach is assigned after all reaches entering
# its upstream node have been assigned. At a junction, the slowest upstream
# cumulative travel time is carried forward.
network_table <- sf::st_drop_geometry(network)
n_reaches <- nrow(network_table)

upstream_by_node <- split(
  seq_len(n_reaches),
  as.character(network_table$to_node)
)

route_cumulative_upstream <- function(reach_values) {
  if (length(reach_values) != n_reaches) {
    stop("The routing vector does not match the number of reaches.")
  }

  cumulative_values <- rep(
    NA_real_,
    n_reaches
  )

  iteration <- 0L

  while (any(is.na(cumulative_values))) {
    iteration <- iteration + 1L

    if (iteration > n_reaches) {
      stop(
        "The network could not be fully routed. Check for cycles or disconnected reaches."
      )
    }

    pending <- which(is.na(cumulative_values))

    upstream_lists <- lapply(
      as.character(network_table$from_node[pending]),
      function(node_value) {
        upstream_by_node[[node_value]]
      }
    )

    ready <- vapply(
      upstream_lists,
      function(upstream_index) {
        length(upstream_index) == 0 ||
          all(!is.na(cumulative_values[upstream_index]))
      },
      logical(1)
    )

    if (!any(ready)) {
      stop(
        "No ready reaches remain. Check network connectivity."
      )
    }

    for (j in which(ready)) {
      reach_index <- pending[j]
      upstream_index <- upstream_lists[[j]]

      upstream_time <- if (
        length(upstream_index) == 0
      ) {
        0
      } else {
        max(
          cumulative_values[upstream_index],
          na.rm = TRUE
        )
      }

      cumulative_values[reach_index] <-
        upstream_time + reach_values[reach_index]
    }
  }

  cumulative_values
}

# -----------------------------------------------------------------------------
# 3. Event data and summary statistics
# -----------------------------------------------------------------------------

event <- readr::read_csv(
  event_file,
  col_types = readr::cols(
    time = readr::col_character(),
    .default = readr::col_guess()
  ),
  show_col_types = FALSE
)

required_event_fields <- c(
  "time",
  "precip_mm",
  "discharge_m3s",
  "discharge_n_15min"
)

missing_event_fields <- setdiff(
  required_event_fields,
  names(event)
)

if (length(missing_event_fields) > 0) {
  stop(
    "The event file is missing: ",
    paste(missing_event_fields, collapse = ", ")
  )
}

event$time_text <- as.character(event$time)
event$time <- lubridate::parse_date_time(
  event$time_text,
  orders = c(
    "ymd HMS z",
    "ymd HMS",
    "ymd HM z",
    "ymd HM"
  ),
  tz = "UTC",
  quiet = TRUE
)

if (any(is.na(event$time))) {
  stop("Event timestamps contain missing values after parsing.")
}

# Begin the displayed event after the early period with incomplete
# discharge information.
display_start_time <- as.POSIXct(
  "2023-01-15 18:00:00",
  tz = "UTC"
)

event <- event |>
  dplyr::filter(time >= display_start_time)

if (nrow(event) == 0) {
  stop("No event records remain after the selected start time.")
}

event_start <- min(event$time)
event_end <- max(event$time)

elapsed_hours <- as.numeric(
  difftime(event_end, event_start, units = "hours")
)

discharge_coverage_hours <- sum(
  event$discharge_n_15min / 4,
  na.rm = TRUE
)

total_precip_mm <- sum(
  event$precip_mm,
  na.rm = TRUE
)

peak_precip_index <- which.max(
  ifelse(is.na(event$precip_mm), -Inf, event$precip_mm)
)

peak_discharge_index <- which.max(
  ifelse(is.na(event$discharge_m3s), -Inf, event$discharge_m3s)
)

peak_precip_mm <- event$precip_mm[peak_precip_index]
peak_precip_time <- event$time[peak_precip_index]
peak_discharge_m3s <- event$discharge_m3s[peak_discharge_index]
peak_discharge_time <- event$time[peak_discharge_index]

lag_hours <- as.numeric(
  difftime(
    peak_discharge_time,
    peak_precip_time,
    units = "hours"
  )
)

# Derive an event-based runoff coefficient from observed volumes.
rainfall_volume_m3 <- (
  total_precip_mm / 1000
) * basin_area_m2

runoff_volume_m3 <- sum(
  event$discharge_m3s *
    (event$discharge_n_15min / 4) *
    3600,
  na.rm = TRUE
)

if (rainfall_volume_m3 <= 0) {
  stop("Rainfall volume must be positive to calculate a runoff coefficient.")
}

runoff_coefficient <-
  runoff_volume_m3 / rainfall_volume_m3

event_with_effective_precipitation <- event |>
  dplyr::mutate(
    runoff_coefficient = runoff_coefficient,
    effective_precipitation_mm =
      runoff_coefficient * precip_mm
  )

readr::write_csv(
  event_with_effective_precipitation,
  "data/event_with_effective_precipitation.csv"
)

# Use the observed rainfall-to-discharge lag to calibrate an effective
# travel-time coefficient. This is not a measured water velocity.
cumulative_length_m <- route_cumulative_upstream(
  network_table$length_m
)

longest_network_path_m <- max(
  cumulative_length_m,
  na.rm = TRUE
)

if (!is.finite(lag_hours) || lag_hours <= 0) {
  stop(
    "The observed rainfall-to-discharge lag must be positive for routing."
  )
}

alpha <- lag_hours / longest_network_path_m

network$reach_travel_time_hr <-
  alpha * network$length_m

network$cumulative_travel_time_hr <-
  route_cumulative_upstream(
    network$reach_travel_time_hr
  )

network$cumulative_travel_time_min <-
  network$cumulative_travel_time_hr * 60

# -----------------------------------------------------------------------------
# 4. Display rasters and map colors
# -----------------------------------------------------------------------------

slope_display <- terra::rast(slope_display_file)
hillshade_display <- terra::rast(hillshade_display_file)

slope_breaks <- c(
  0, 1.72, 3.43, 5.71, 8.53,
  11.3, 14.04, 16.7, 21.8,
  30.96, 45, 90
)

slope_colors <- c(
  "#16803C",
  "#2E9B45",
  "#65A30D",
  "#A6C93A",
  "#D9EF8B",
  "#FDE047",
  "#FACC15",
  "#F59E0B",
  "#F97316",
  "#DC2626",
  "#991B1B"
)

hillshade_colors <- gray.colors(
  256,
  start = 0.05,
  end = 0.95
)

# Set this to "white" to compare against the previous version.
background_color <- "#B3B3B3"

# The graph palettes are intentionally swapped:
#   discharge = orange
#   precipitation = blue
discharge_fill_color <- "#F28E2B"
discharge_line_color <- "#C56A0A"
precipitation_fill_color <- "#8EC5E8"
precipitation_line_color <- "#075985"

round_to_hour_utc <- function(x) {
  as.POSIXct(
    round(as.numeric(x) / 3600) * 3600,
    origin = "1970-01-01",
    tz = "UTC"
  )
}

event_lookup <- event_with_effective_precipitation |>
  dplyr::transmute(
    source_time_hour = round_to_hour_utc(time),
    effective_precipitation_mm =
      effective_precipitation_mm
  )

# -----------------------------------------------------------------------------
# 5. Animation state
# -----------------------------------------------------------------------------

get_animation_stage <- function(current_time = NULL) {
  if (is.null(current_time)) {
    return(list(
      static = TRUE,
      active = rep(TRUE, nrow(network)),
      front = rep(FALSE, nrow(network)),
      pulse_value = rep(NA_real_, nrow(network)),
      source_time = rep(as.POSIXct(NA), nrow(network)),
      source_time_hour = rep(as.POSIXct(NA), nrow(network)),
      active_count = nrow(network),
      current_order = NA_integer_,
      current_order_label = "Complete"
    ))
  }

  source_time <- current_time -
    network$cumulative_travel_time_hr * 3600

  source_time_hour <- round_to_hour_utc(
    source_time
  )

  pulse_value <- event_lookup$effective_precipitation_mm[
    match(
      as.numeric(source_time_hour),
      as.numeric(event_lookup$source_time_hour)
    )
  ]

  active <- !is.na(pulse_value) &
    pulse_value > 0

  list(
    static = FALSE,
    active = active,
    # The routed pulse itself is the highlighted front.
    front = active,
    pulse_value = pulse_value,
    source_time = source_time,
    source_time_hour = source_time_hour,
    active_count = sum(active),
    current_order = NA_integer_,
    current_order_label = "Routed pulse"
  )
}

# -----------------------------------------------------------------------------
# 6. Panel drawing functions
# -----------------------------------------------------------------------------

draw_strahler_legend <- function() {
  par(mar = c(0.2, 0.2, 0.2, 0.2))
  plot.new()
  plot.window(xlim = c(0, 1), ylim = c(0, 1))

  text(
    0.02,
    0.88,
    "Strahler stream order",
    adj = c(0, 1),
    font = 2,
    cex = 0.78,
    col = "#183B56"
  )

  legend_labels <- c("1 / 2", "3 / 4", "5", "6", "7", "8")
  legend_x <- seq(0.12, 0.90, length.out = length(legend_labels))

  for (i in seq_along(legend_labels)) {
    group_name <- legend_labels[i]

    segments(
      legend_x[i] - 0.045,
      0.55,
      legend_x[i] + 0.045,
      0.55,
      col = "#082B59",
      lwd = line_width_by_class[group_name] + 0.2
    )

    text(
      legend_x[i],
      0.29,
      legend_labels[i],
      cex = 0.72,
      col = "#183B56"
    )
  }
}

draw_event_data_panel <- function(current_time, stage) {
  par(mar = c(0.2, 0.2, 0.2, 0.2))
  plot.new()
  plot.window(xlim = c(0, 1), ylim = c(0, 1))

  rect(
    0.03,
    0.07,
    0.97,
    0.93,
    col = grDevices::adjustcolor("white", alpha.f = 0.90),
    border = "#183B56",
    lwd = 1.0
  )

  current_label <- if (is.null(current_time)) {
    "Static event view"
  } else {
    format(current_time, "%b %d, %Y %H:%M UTC")
  }

  active_label <- if (is.null(current_time)) {
    "All orders visible"
  } else {
    paste0(
      "Routed pulse: ",
      stage$active_count,
      " active reaches"
    )
  }

  left_lines <- c(
    paste0("Current: ", current_label),
    paste0("Pulse: ", active_label),
    paste0("Basin area: ", sprintf("%.2f km2", basin_area_km2)),
    paste0("Records: ", nrow(event), " hourly"),
    paste0("Elapsed: ", sprintf("%.1f hours", elapsed_hours))
  )

  right_lines <- c(
    paste0(
      "Discharge coverage: ",
      sprintf("%.2f hours", discharge_coverage_hours)
    ),
    paste0("Rainfall: ", sprintf("%.2f mm", total_precip_mm)),
    paste0("Peak rainfall: ", sprintf("%.2f mm", peak_precip_mm)),
    paste0("Peak discharge: ", sprintf("%.3f m3/s", peak_discharge_m3s)),
    paste0("Peak lag: ", sprintf("%.2f hours", lag_hours))
  )

  text(
    0.07,
    0.86,
    "EVENT DATA",
    adj = c(0, 0.5),
    font = 2,
    cex = 0.78,
    col = "#183B56"
  )

  text_y <- seq(0.69, 0.20, length.out = length(left_lines))

  text(
    0.07,
    text_y,
    labels = left_lines,
    adj = c(0, 0.5),
    cex = 0.70,
    col = "#183B56"
  )

  text(
    0.53,
    text_y,
    labels = right_lines,
    adj = c(0, 0.5),
    cex = 0.70,
    col = "#183B56"
  )
}

draw_network_panel <- function(current_time, stage) {
  terra::plot(
    slope_display,
    breaks = slope_breaks,
    col = slope_colors,
    axes = FALSE,
    legend = FALSE,
    main = ""
  )

  terra::plot(
    hillshade_display,
    col = hillshade_colors,
    alpha = 0.22,
    add = TRUE,
    legend = FALSE
  )

  # The map heading is intentionally shifted left so it sits over the
  # space between the first two Strahler legend classes below.
  map_title_adj <- 0.30

  mtext(
    "1. Modeled Storm Pulse Through Network",
    side = 3,
    line = 1.55,
    adj = map_title_adj,
    col = "#183B56",
    font = 2,
    cex = 0.96
  )

  mtext(
    paste0(
      format(event_start, "%d %B %Y, %H:%M UTC"),
      " to ",
      format(event_end, "%d %B %Y, %H:%M UTC")
    ),
    side = 3,
    line = 0.55,
    adj = map_title_adj,
    col = "#4B5563",
    cex = 0.62
  )

  # Draw the complete network in dark navy first so the channel structure
  # remains visible throughout the animation.
  for (order_value in animation_orders) {
    order_index <- network$strahler_order == order_value
    order_width <- network$network_line_width[which(order_index)[1]]

    plot(
      sf::st_geometry(network[order_index, ]),
      add = TRUE,
      col = "#082B59",
      lwd = order_width
    )
  }

  # Overlay only the routed pulse. It is narrower and partially transparent
  # so the dark network remains visible underneath it.
  if (!is.null(current_time)) {
    for (order_value in animation_orders) {
      order_index <- network$strahler_order == order_value
      pulse_index <- order_index & stage$active
      order_width <- network$network_line_width[which(order_index)[1]]

      if (any(pulse_index)) {
        plot(
          sf::st_geometry(network[pulse_index, ]),
          add = TRUE,
          col = grDevices::adjustcolor(
            "#F6C343",
            alpha.f = 0.72
          ),
          lwd = max(0.60, order_width * 0.65)
        )
      }
    }
  }

  # Final top layers.
  plot(
    sf::st_geometry(basin_outline),
    add = TRUE,
    border = "#D7191C",
    lwd = 1.5
  )

  plot(
    sf::st_geometry(pour_point),
    add = TRUE,
    pch = 8,
    col = "black",
    cex = 2.5
  )

  plot(
    sf::st_geometry(pour_point),
    add = TRUE,
    pch = 8,
    col = "yellow",
    cex = 1.7
  )
}

draw_discharge_panel <- function(current_time, show_annotations = TRUE) {
  q_max <- max(event$discharge_m3s, na.rm = TRUE)
  q_top <- max(0.1, q_max * 1.20)
  keep_q <- !is.na(event$discharge_m3s)

  plot(
    event$time,
    event$discharge_m3s,
    type = "n",
    xlim = range(event$time),
    ylim = c(0, q_top),
    xlab = "",
    ylab = "Discharge (m3/s)",
    main = "Observed Discharge",
    cex.axis = 0.72,
    cex.lab = 0.78,
    cex.main = 0.92
  )

  polygon(
    c(event$time[keep_q], rev(event$time[keep_q])),
    c(event$discharge_m3s[keep_q], rep(0, sum(keep_q))),
    col = grDevices::adjustcolor(
      discharge_fill_color,
      alpha.f = 0.60
    ),
    border = NA
  )

  lines(
    event$time,
    event$discharge_m3s,
    col = discharge_line_color,
    lwd = 1.6
  )

  points(
    peak_discharge_time,
    peak_discharge_m3s,
    pch = 21,
    bg = discharge_line_color,
    col = discharge_line_color,
    cex = 0.9
  )

  if (!is.null(current_time)) {
    abline(v = current_time, col = "#183B56", lwd = 1.2)
  }

  if (show_annotations) {
    text(
      peak_discharge_time,
      peak_discharge_m3s,
      labels = paste0(
        "Peak: ",
        sprintf("%.3f m3/s", peak_discharge_m3s)
      ),
      pos = 3,
      cex = 0.65
    )
  }
}

draw_precipitation_panel <- function(
    current_time,
    show_annotations = TRUE
) {
  precip_max <- max(event$precip_mm, na.rm = TRUE)
  precip_bottom <- min(-1, -precip_max * 1.25)
  valid_precip <- which(!is.na(event$precip_mm))

  plot(
    event$time,
    -event$precip_mm,
    type = "n",
    xlim = range(event$time),
    ylim = c(precip_bottom, 0),
    xlab = "Date and time (UTC)",
    ylab = "Hourly precipitation (mm)",
    main = "Observed Hourly Precipitation",
    cex.axis = 0.72,
    cex.lab = 0.78,
    cex.main = 0.92
  )

  for (i in valid_precip) {
    rect(
      event$time[i] - 1800,
      0,
      event$time[i] + 1800,
      -event$precip_mm[i],
      col = precipitation_fill_color,
      border = precipitation_line_color
    )
  }

  abline(
    h = 0,
    col = precipitation_line_color,
    lwd = 1.0
  )

  points(
    peak_precip_time,
    -peak_precip_mm,
    pch = 21,
    bg = precipitation_line_color,
    col = precipitation_line_color,
    cex = 0.9
  )

  if (!is.null(current_time)) {
    abline(v = current_time, col = "#183B56", lwd = 1.2)
  }

  if (show_annotations) {
    text(
      peak_precip_time,
      -peak_precip_mm,
      labels = paste0(
        "Peak: ",
        sprintf("%.2f mm", peak_precip_mm)
      ),
      pos = 1,
      cex = 0.65
    )
  }
}

# -----------------------------------------------------------------------------
# 7. Complete figure layout
# -----------------------------------------------------------------------------

draw_frame <- function(
    current_time = NULL,
    show_annotations = TRUE
) {
  stage <- get_animation_stage(current_time)

  layout(
    matrix(
      c(
        1, 2,
        1, 3,
        4, 5
      ),
      nrow = 3,
      byrow = TRUE
    ),
    widths = c(2.30, 1.00),
    heights = c(1.00, 1.00, 0.40)
  )

  par(
    # The title is lowered slightly from the top edge, leaving a small
    # visual buffer of approximately 5 pixels in the output graphic.
    oma = c(0, 0, 4.00, 0),
    mar = c(2.8, 4.0, 2.4, 1.0),
    bg = background_color
  )

  draw_network_panel(
    current_time = current_time,
    stage = stage
  )

  draw_discharge_panel(
    current_time = current_time,
    show_annotations = show_annotations
  )

  draw_precipitation_panel(
    current_time = current_time,
    show_annotations = show_annotations
  )

  draw_strahler_legend()

  draw_event_data_panel(
    current_time = current_time,
    stage = stage
  )

  if (is.null(current_time)) {
    timestamp_line <- "Static event overview"
  } else {
    timestamp_line <- paste0(
      format(current_time, "%b %d, %Y %H:%M UTC"),
      "  |  Event hour ",
      sprintf("%02d", round(as.numeric(
        difftime(current_time, event_start, units = "hours")
      )))
    )
  }

  mtext(
    "Campo Creek Storm Event",
    outer = TRUE,
    side = 3,
    line = 2.25,
    col = "#183B56",
    font = 2,
    cex = 1.25
  )

  mtext(
    paste0(
      "Campo Creek Basin | ",
      sprintf("%.2f km2", basin_area_km2),
      " | January 2023"
    ),
    outer = TRUE,
    side = 3,
    line = 1.25,
    col = "#4B5563",
    cex = 0.82
  )

  mtext(
    timestamp_line,
    outer = TRUE,
    side = 3,
    line = 0.25,
    col = "#183B56",
    font = 2,
    cex = 0.78
  )
}

# -----------------------------------------------------------------------------
# 8. Static output
# -----------------------------------------------------------------------------

static_file <- "data/campo_creek_three_panel_static.png"

png(
  static_file,
  width = 2400,
  height = 1500,
  res = 200,
  bg = background_color
)

draw_frame(
  current_time = NULL,
  show_annotations = TRUE
)

dev.off()

# -----------------------------------------------------------------------------
# 9. Animated frames
# -----------------------------------------------------------------------------

frame_dir <- "data/campo_creek_animation_frames"
dir.create(
  frame_dir,
  showWarnings = FALSE,
  recursive = TRUE
)

frame_files <- file.path(
  frame_dir,
  sprintf("frame_%03d.png", seq_along(event$time))
)

for (i in seq_along(event$time)) {
  message("Creating frame ", i, " of ", length(event$time))

  png(
    frame_files[i],
    width = 1600,
    height = 1000,
    res = 120,
    bg = background_color
  )

  draw_frame(
    current_time = event$time[i],
    show_annotations = TRUE
  )

  dev.off()
}

# -----------------------------------------------------------------------------
# 10. GIF output
# -----------------------------------------------------------------------------

if (!requireNamespace("gifski", quietly = TRUE)) {
  options(
    download.file.method = "wininet",
    timeout = 600
  )

  install.packages(
    "gifski",
    repos = "https://cran.rstudio.com",
    type = "binary",
    dependencies = FALSE
  )
}

gif_file <- "data/campo_creek_storm_animation.gif"

gifski::gifski(
  png_files = frame_files,
  gif_file = gif_file,
  delay = 0.50,
  loop = TRUE,
  progress = TRUE
)

# -----------------------------------------------------------------------------
# 11. Output check
# -----------------------------------------------------------------------------

output_files <- c(
  static_map = static_file,
  animation_gif = gif_file,
  first_frame = frame_files[1],
  last_frame = frame_files[length(frame_files)]
)

print(data.frame(
  file = unname(output_files),
  exists = file.exists(unname(output_files)),
  row.names = names(output_files)
))

message("Finished Campo Creek static map and animation.")

dir.exists("R")
file.exists("R/campo_creek_final_animation.R")