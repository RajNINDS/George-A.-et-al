# Predator odor ROI alignment and group occupancy heatmaps WITH SHORT-GAP INTERPOLATION
#
# Outputs: 21 per-animal remapped CSVs, group ROI corners, centroids, checks,
# a gap audit CSV, mean and median four-panel PNGs, individual group PNGs,
# and per-group median occupancy CSVs.
# RAW/ROI files are never edited; raw coordinate columns retain missing values.
# Heatmaps include observed and interpolated positions. Remaining gaps are excluded.

INPUT_DIR <- ""  #set input directory
OUTPUT_DIR <- file.path(INPUT_DIR, "results_mean_median")

GROUPS <- list()

# Maximum time from the valid position BEFORE a gap to the valid position AFTER it.
# 0.11 s fills all one- and two-frame gaps in the supplied example.
# Longer gaps and gaps at the start/end remain missing; no extrapolation.
MAX_INTERPOLATION_SPAN_S <- 0.11

BIN_CM <- 0.5
SMOOTHING_CM <- 1.6
COLOR_GAMMA <- 1.0  # Linear color mapping; avoid boosting low occupancy
X_EDGES <- seq(-10, 10, by = BIN_CM)
Y_EDGES <- seq(-20, 20, by = BIN_CM)

require_readxl <- function() {
  if (!requireNamespace("readxl", quietly = TRUE)) {
    stop('Install the required package first: install.packages("readxl")')
  }
}

numeric_or_na <- function(x) {
  suppressWarnings(as.numeric(trimws(as.character(x))))
}

identify_files <- function(input_dir) {
  paths <- list.files(input_dir, pattern = "\\.xlsx$", full.names = TRUE,
                      ignore.case = TRUE)
  indexed <- list(RAW = list(), ROI = list())
  for (path in paths) {
    name <- basename(path)
    matched <- regmatches(name, regexec("^([0-9]+)[[:space:]]+(RAW|ROI)",
                                       name, ignore.case = TRUE))[[1L]]
    if (length(matched) != 3L) next
    id <- matched[2L]
    kind <- toupper(matched[3L])
    if (!is.null(indexed[[kind]][[id]])) {
      stop("Duplicate ", kind, " file for animal ", id)
    }
    indexed[[kind]][[id]] <- path
  }
  required <- as.character(unlist(GROUPS, use.names = FALSE))
  if (anyDuplicated(required)) stop("Group assignments contain a duplicate ID")
  for (kind in c("RAW", "ROI")) {
    missing <- setdiff(required, names(indexed[[kind]]))
    if (length(missing)) {
      stop("Missing ", kind, " files for: ", paste(missing, collapse = ", "))
    }
  }
  indexed
}

polygon_centroid <- function(corners) {
  # Corners are UL, UR, LL, LR. Shoelace traverses UL, UR, LR, LL.
  polygon <- corners[c(1L, 2L, 4L, 3L), , drop = FALSE]
  next_polygon <- polygon[c(2L, 3L, 4L, 1L), , drop = FALSE]
  cross <- polygon[, 1L] * next_polygon[, 2L] -
           next_polygon[, 1L] * polygon[, 2L]
  twice_area <- sum(cross)
  if (!is.finite(twice_area) || abs(twice_area) < 200) {
    stop("Invalid or degenerate ROI polygon")
  }
  xy <- c(sum((polygon[, 1L] + next_polygon[, 1L]) * cross),
          sum((polygon[, 2L] + next_polygon[, 2L]) * cross)) /
        (3 * twice_area)
  list(xy = xy, area_cm2 = abs(twice_area) / 2)
}

read_roi <- function(path, id) {
  cells <- readxl::read_excel(path, col_names = FALSE, col_types = "text",
                             n_max = 9, .name_repair = "minimal")
  if (nrow(cells) < 6L || ncol(cells) < 2L) {
    stop("ROI file has fewer than four XY corners: ", basename(path))
  }
  raw <- cbind(numeric_or_na(cells[[1L]][3:6]),
               numeric_or_na(cells[[2L]][3:6]))
  if (any(!is.finite(raw))) stop("Non-numeric ROI corner for animal ", id)

  # The top two corners occur before the bottom two. Sort each pair by X;
  # animal 972 has its bottom two corners reversed in the source file.
  top <- raw[1:2, , drop = FALSE][order(raw[1:2, 1L]), , drop = FALSE]
  bottom <- raw[3:4, , drop = FALSE][order(raw[3:4, 1L]), , drop = FALSE]
  if (mean(top[, 2L]) <= mean(bottom[, 2L])) {
    stop("Unexpected upper/lower corner order for animal ", id)
  }
  corners <- rbind(top, bottom)
  center <- polygon_centroid(corners)
  list(corners = corners, centroid = center$xy, area_cm2 = center$area_cm2,
       source_reordered = !isTRUE(all.equal(unname(corners), unname(raw))))
}

read_tracking <- function(path, id) {
  header <- readxl::read_excel(path, col_names = FALSE, col_types = "text",
                               n_max = 1, .name_repair = "minimal")
  if (ncol(header) < 3L ||
      !identical(unname(as.character(unlist(header[1L, 1:3]))),
                 c("Trial time", "X center", "Y center"))) {
    stop("Unexpected RAW header for animal ", id)
  }
  data <- readxl::read_excel(path, skip = 2, col_names = FALSE,
                             col_types = "text", .name_repair = "minimal")
  if (ncol(data) < 3L || nrow(data) == 0L) {
    stop("Missing tracking data for animal ", id)
  }
  time <- numeric_or_na(data[[1L]])
  if (any(!is.finite(time))) stop("Invalid trial time for animal ", id)
  data.frame(frame = seq_along(time), trial_time_s = time,
             raw_x_cm = numeric_or_na(data[[2L]]),
             raw_y_cm = numeric_or_na(data[[3L]]))
}

# Preserve raw values and interpolate paired XY positions using actual timestamps.
interpolate_tracking <- function(track, id, max_span_s = MAX_INTERPOLATION_SPAN_S) {
  if (length(max_span_s) != 1L || !is.finite(max_span_s) || max_span_s < 0) {
    stop("MAX_INTERPOLATION_SPAN_S must be a finite nonnegative number")
  }
  time <- track$trial_time_s
  if (any(!is.finite(time)) || any(diff(time) <= 0)) {
    stop("Trial times must be finite and strictly increasing for animal ", id)
  }
  observed <- is.finite(track$raw_x_cm) & is.finite(track$raw_y_cm)
  track$analysis_x_cm <- ifelse(observed, track$raw_x_cm, NA_real_)
  track$analysis_y_cm <- ifelse(observed, track$raw_y_cm, NA_real_)
  track$tracking_status <- ifelse(observed, "Observed", "Missing tracking")
  track$interpolation_span_s <- NA_real_
  gaps <- data.frame(animal_id = integer(), first_missing_frame = integer(),
    last_missing_frame = integer(), missing_frames = integer(),
    first_missing_time_s = numeric(), last_missing_time_s = numeric(),
    surrounding_valid_span_s = numeric(), action = character())
  runs <- rle(!observed)
  ends <- cumsum(runs$lengths)
  starts <- ends - runs$lengths + 1L
  for (k in which(runs$values)) {
    first <- starts[k]; last <- ends[k]
    left <- first - 1L; right <- last + 1L
    span <- NA_real_
    action <- "Left missing: start/end gap"
    if (left >= 1L && right <= nrow(track)) {
      span <- time[right] - time[left]
      action <- "Left missing: span exceeds limit"
      if (max_span_s > 0 && span <= max_span_s + 1e-9) {
        idx <- seq.int(first, last)
        fraction <- (time[idx] - time[left]) / span
        track$analysis_x_cm[idx] <- track$raw_x_cm[left] + fraction *
          (track$raw_x_cm[right] - track$raw_x_cm[left])
        track$analysis_y_cm[idx] <- track$raw_y_cm[left] + fraction *
          (track$raw_y_cm[right] - track$raw_y_cm[left])
        track$tracking_status[idx] <- "Interpolated"
        track$interpolation_span_s[idx] <- span
        action <- "Interpolated"
      }
    }
    gaps[nrow(gaps) + 1L, ] <- list(as.integer(id), first, last,
      last - first + 1L, time[first], time[last], span, action)
  }
  list(track = track, gaps = gaps)
}

median_group_roi <- function(animals, ids) {
  centered <- lapply(as.character(ids), function(id) {
    sweep(animals[[id]]$roi$corners, 2L, animals[[id]]$roi$centroid, "-")
  })
  median_corners <- matrix(NA_real_, nrow = 4L, ncol = 2L)
  for (corner in seq_len(4L)) {
    for (axis in seq_len(2L)) {
      median_corners[corner, axis] <- median(vapply(centered,
        function(x) x[corner, axis], numeric(1L)))
    }
  }
  median_center <- polygon_centroid(median_corners)$xy
  median_corners <- sweep(median_corners, 2L, median_center, "-")
  if (max(abs(polygon_centroid(median_corners)$xy)) > 1e-9) {
    stop("Failed to center median ROI")
  }
  median_corners
}

remap_by_centroid_triangles <- function(points, source, destination) {
  # Both ROI centroids are at (0, 0). Each of four triangles shares this
  # centroid and two adjacent corners. Barycentric coordinates map each
  # centroid and each corner exactly while keeping positions continuous.
  n <- nrow(points)
  if (n == 0L) return(matrix(numeric(0), nrow = 0L, ncol = 2L))
  output <- matrix(NA_real_, nrow = n, ncol = 2L)
  assigned <- rep(FALSE, n)
  cyclic <- c(1L, 2L, 4L, 3L, 1L)
  for (sector in seq_len(4L)) {
    i <- cyclic[sector]
    j <- cyclic[sector + 1L]
    basis <- cbind(source[i, ], source[j, ])
    weights <- points %*% t(solve(basis))
    inside <- !assigned & weights[, 1L] >= -1e-8 &
              weights[, 2L] >= -1e-8 & rowSums(weights) <= 1 + 1e-8
    if (any(inside)) {
      output[inside, ] <- weights[inside, , drop = FALSE] %*%
                          rbind(destination[i, ], destination[j, ])
      assigned[inside] <- TRUE
    }
  }
  if (!all(assigned)) stop(sum(!assigned), " center points outside the ROI")
  output
}

map_animal <- function(animal, id, group_name, median_corners) {
  roi <- animal$roi
  input <- animal$track
  source_corners <- sweep(roi$corners, 2L, roi$centroid, "-")
  check <- remap_by_centroid_triangles(rbind(c(0, 0), source_corners),
                                       source_corners, median_corners)
  if (max(abs(check - rbind(c(0, 0), median_corners))) > 1e-7) {
    stop("Centroid/corner alignment failed for animal ", id)
  }
  valid <- which(is.finite(input$analysis_x_cm) & is.finite(input$analysis_y_cm))
  centered <- matrix(NA_real_, nrow = nrow(input), ncol = 2L)
  mapped <- centered
  if (length(valid)) {
    centered[valid, ] <- sweep(as.matrix(input[valid,
      c("analysis_x_cm", "analysis_y_cm"), drop = FALSE]), 2L, roi$centroid, "-")
    mapped[valid, ] <- remap_by_centroid_triangles(centered[valid, , drop = FALSE],
                                                  source_corners, median_corners)
  }
  data.frame(group = group_name, animal_id = as.integer(id),
    frame = input$frame, trial_time_s = input$trial_time_s,
    raw_x_cm = input$raw_x_cm, raw_y_cm = input$raw_y_cm,
    analysis_x_cm = input$analysis_x_cm, analysis_y_cm = input$analysis_y_cm,
    centered_raw_x_cm = input$raw_x_cm - roi$centroid[1L],
    centered_raw_y_cm = input$raw_y_cm - roi$centroid[2L],
    centered_analysis_x_cm = centered[, 1L], centered_analysis_y_cm = centered[, 2L],
    group_median_x_cm = mapped[, 1L], group_median_y_cm = mapped[, 2L],
    tracking_status = input$tracking_status,
    interpolation_span_s = input$interpolation_span_s)
}

bin_mouse <- function(mapped) {
  valid <- is.finite(mapped$group_median_x_cm) &
           is.finite(mapped$group_median_y_cm)
  xy <- mapped[valid, c("group_median_x_cm", "group_median_y_cm")]
  if (nrow(xy) == 0L) stop("No tracked points to bin")
  xi <- findInterval(xy[[1L]], X_EDGES, rightmost.closed = TRUE)
  yi <- findInterval(xy[[2L]], Y_EDGES, rightmost.closed = TRUE)
  nx <- length(X_EDGES) - 1L
  ny <- length(Y_EDGES) - 1L
  if (any(xi < 1L | xi > nx | yi < 1L | yi > ny)) {
    stop("Tracking data lie outside the common heatmap grid")
  }
  matrix(tabulate((yi - 1L) * nx + xi, nbins = nx * ny), nrow = nx,
         ncol = ny) / nrow(xy) * 100
}

gaussian_smooth <- function(grid, sigma_bins) {
  # Separable Gaussian, with zero padding and radius matching SciPy's
  # gaussian_filter(sigma, mode="constant", truncate=4).
  radius <- floor(4 * sigma_bins + 0.5)
  offsets <- seq.int(-radius, radius)
  kernel <- exp(-0.5 * (offsets / sigma_bins)^2)
  kernel <- kernel / sum(kernel)
  nx <- nrow(grid); ny <- ncol(grid)
  horizontal <- matrix(0, nx, ny)
  for (k in seq_along(offsets)) {
    offset <- offsets[k]
    destination <- seq.int(max(1L, 1L + offset), min(nx, nx + offset))
    if (length(destination) && all(destination >= 1L & destination <= nx)) {
      horizontal[destination, ] <- horizontal[destination, , drop = FALSE] +
        kernel[k] * grid[destination - offset, , drop = FALSE]
    }
  }
  result <- matrix(0, nx, ny)
  for (k in seq_along(offsets)) {
    offset <- offsets[k]
    destination <- seq.int(max(1L, 1L + offset), min(ny, ny + offset))
    if (length(destination) && all(destination >= 1L & destination <= ny)) {
      result[, destination] <- result[, destination, drop = FALSE] +
        kernel[k] * horizontal[, destination - offset, drop = FALSE]
    }
  }
  result
}

# Saturated blue-to-red palette with restrained midtones.
COLORS <- c("#152363", "#2456AE", "#248CCC", "#27BCC5", "#72D4B2",
            "#E6E77A", "#FEC44F", "#F47735", "#C91D32")
STOPS <- c(0, .10, .23, .36, .49, .62, .75, .88, 1)

color_values <- function(values, scale_max) {
  fraction <- pmin(1, pmax(0, as.numeric(values) / scale_max)) ^ COLOR_GAMMA
  stops_rgb <- t(grDevices::col2rgb(COLORS)) / 255
  channels <- vapply(seq_len(3L), function(channel) {
    approx(STOPS, stops_rgb[, channel], xout = fraction, rule = 2)$y
  }, numeric(length(fraction)))
  matrix(grDevices::rgb(channels[, 1L], channels[, 2L], channels[, 3L]),
         nrow = nrow(values), ncol = ncol(values))
}

# Upsample occupancy values for display only, BEFORE converting values to colors.
# This does not alter the analytical bins, smoothing, normalization, or shared scale.
upsample_display <- function(grid, factor = 6L) {
  nx <- nrow(grid); ny <- ncol(grid)
  fine_x <- (seq_len(nx * factor) - 0.5) / factor + 0.5
  fine_y <- (seq_len(ny * factor) - 0.5) / factor + 0.5
  along_x <- vapply(seq_len(ny), function(j) {
    approx(seq_len(nx), grid[, j], xout = fine_x, rule = 2)$y
  }, numeric(length(fine_x)))
  t(vapply(seq_along(fine_x), function(i) {
    approx(seq_len(ny), along_x[i, ], xout = fine_y, rule = 2)$y
  }, numeric(length(fine_y))))
}

open_heatmap_png <- function(destination, width, height) {
  # Explicit background plus painted white panels prevents transparency.
  if (capabilities("cairo")) {
    png(destination, width = width, height = height, units = "in", res = 300,
        bg = "white", type = "cairo-png")
  } else {
    png(destination, width = width, height = height, units = "in", res = 300,
        bg = "white")
  }
  par(bg = "white", fg = "#253047", col.axis = "#253047",
      col.lab = "#253047", family = "sans")
}

draw_heatmap <- function(grid, scale_max, title = "") {
  pixel_colors <- color_values(upsample_display(grid), scale_max)
  image <- as.raster(t(pixel_colors)[ncol(pixel_colors):1L, , drop = FALSE])
  plot.new()
  plot.window(xlim = range(X_EDGES), ylim = range(Y_EDGES),
              xaxs = "i", yaxs = "i", asp = 1)
  rect(par("usr")[1], par("usr")[3], par("usr")[2], par("usr")[4],
       col = "white", border = NA)
  rasterImage(image, min(X_EDGES), min(Y_EDGES), max(X_EDGES), max(Y_EDGES),
              interpolate = TRUE)
  rect(min(X_EDGES), min(Y_EDGES), max(X_EDGES), max(Y_EDGES),
       border = "#D5DBE4", lwd = 0.7)
  title(main = title, line = 0.8, cex.main = 1.05, col.main = "#253047")
}

draw_composite <- function(grids, scale_max, destination,
                           figure_title = "Group mean occupancy") {
  open_heatmap_png(destination, width = 12, height = 7)
  on.exit(dev.off(), add = TRUE)
  layout(matrix(seq_len(5L), nrow = 1L), widths = c(1, 1, 1, 1, .42))
  par(oma = c(2.8, .5, 3.2, .7))
  for (slug in names(grids)) {
    par(mar = c(.3, .4, 2.3, .4))
    label <- paste0(gsub("_", " ", slug), "  (n = ", length(GROUPS[[slug]]), ")")
    draw_heatmap(grids[[slug]], scale_max, label)
  }
  par(mar = c(2.4, .7, 4.4, 2.8))
  plot.new()
  plot.window(xlim = c(0, 1), ylim = c(0, scale_max), xaxs = "i", yaxs = "i")
  gradient <- color_values(matrix(seq(scale_max, 0, length.out = 1024),
                                  ncol = 1L), scale_max)
  rasterImage(as.raster(gradient), .08, 0, .52, scale_max, interpolate = TRUE)
  rect(.08, 0, .52, scale_max, border = "#D5DBE4", lwd = .7)
  ticks <- seq(0, scale_max, length.out = 5L)
  axis(4, at = ticks, pos = .52, labels = sprintf("%.3f", ticks),
       las = 1, cex.axis = .75, tck = -.08, col = "#D5DBE4")
  mtext("Occupancy (%)", side = 3, line = 1, cex = .7)
  mtext(figure_title, side = 3, outer = TRUE, line = 1.1,
        adj = 0, cex = 1.25, font = 2, col = "#253047")
  mtext(paste0("% of usable frames per ", BIN_CM^2,
               " cm2 bin | Shared mean/median scale | Gaussian smoothing: ",
               SMOOTHING_CM, " cm"),
        side = 1, outer = TRUE, line = 1, cex = .75, col = "#58657A")
}

draw_individual <- function(grid, scale_max, destination, title = "") {
  open_heatmap_png(destination, width = 4.2, height = 8.1)
  on.exit(dev.off(), add = TRUE)
  par(mar = c(1, .6, 3, .6))
  draw_heatmap(grid, scale_max, title)
}

run_pipeline <- function(input_dir = INPUT_DIR, output_dir = OUTPUT_DIR) {
  require_readxl()
  if (!dir.exists(input_dir)) stop("Input directory does not exist: ", input_dir)
  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
  file_index <- identify_files(input_dir)
  ids <- unique(unlist(GROUPS, use.names = FALSE))
  animals <- list(); gap_reports <- list()
  for (id in ids) {
    key <- as.character(id)
    filled <- interpolate_tracking(read_tracking(file_index$RAW[[key]], id), id)
    animals[[key]] <- list(roi = read_roi(file_index$ROI[[key]], id),
                           track = filled$track)
    gap_reports[[key]] <- filled$gaps
  }

  all_grids <- list(); median_grids <- list()
  corners_out <- list(); centroids_out <- list()
  checks_out <- list()
  for (slug in names(GROUPS)) {
    ids_in_group <- GROUPS[[slug]]
    group_name <- gsub("_", " ", slug)
    median_corners <- median_group_roi(animals, ids_in_group)
    target_dir <- file.path(output_dir, slug)
    dir.create(target_dir, recursive = TRUE, showWarnings = FALSE)
    member_grids <- list()
    for (id in ids_in_group) {
      key <- as.character(id)
      mapped <- map_animal(animals[[key]], id, group_name, median_corners)
      write.csv(mapped, file.path(target_dir,
                                 paste0(id, "_group_median_tracking.csv")),
                row.names = FALSE, na = "")
      member_grids[[key]] <- bin_mouse(mapped)
      roi <- animals[[key]]$roi
      centroids_out[[length(centroids_out) + 1L]] <- data.frame(
        group = group_name, animal_id = id,
        centroid_raw_x_cm = roi$centroid[1L],
        centroid_raw_y_cm = roi$centroid[2L],
        roi_area_cm2 = roi$area_cm2,
        roi_corners_reordered = roi$source_reordered)
      checks_out[[length(checks_out) + 1L]] <- data.frame(
        group = group_name, animal_id = id,
        total_frames = nrow(mapped),
        observed_frames = sum(mapped$tracking_status == "Observed"),
        originally_missing_frames = sum(mapped$tracking_status != "Observed"),
        interpolated_frames = sum(mapped$tracking_status == "Interpolated"),
        tracked_frames = sum(mapped$tracking_status != "Missing tracking"),
        missing_frames = sum(mapped$tracking_status == "Missing tracking"))
    }
    all_grids[[slug]] <- gaussian_smooth(
      Reduce("+", member_grids) / length(member_grids),
      SMOOTHING_CM / BIN_CM)
    # Take the median across animals within each bin, THEN smooth.
    # Each animal contributes its own percentage occupancy, with equal weight.
    median_grid <- apply(simplify2array(member_grids), c(1L, 2L), median)
    median_grids[[slug]] <- gaussian_smooth(
      median_grid, SMOOTHING_CM / BIN_CM)
    write.csv(data.frame(
      x_cm = rep(head(X_EDGES, -1L) + BIN_CM / 2,
                 times = length(Y_EDGES) - 1L),
      y_cm = rep(head(Y_EDGES, -1L) + BIN_CM / 2,
                 each = length(X_EDGES) - 1L),
      median_occupancy_pct = as.vector(median_grid),
      smoothed_median_occupancy_pct = as.vector(median_grids[[slug]])
    ), file.path(target_dir, paste0(slug, "_median_occupancy.csv")),
       row.names = FALSE)

    for (corner in seq_len(4L)) {
      corners_out[[length(corners_out) + 1L]] <- data.frame(
        group = group_name,
        corner = c("Upper left", "Upper right", "Lower left", "Lower right")[corner],
        median_x_cm = median_corners[corner, 1L],
        median_y_cm = median_corners[corner, 2L])
    }
  }

  write.csv(do.call(rbind, gap_reports),
            file.path(output_dir, "interpolation_gaps.csv"), row.names = FALSE, na = "")
  corners_out <- do.call(rbind, corners_out)
  centroids_out <- do.call(rbind, centroids_out)
  checks_out <- do.call(rbind, checks_out)
  write.csv(corners_out, file.path(output_dir, "group_median_roi_corners.csv"),
            row.names = FALSE)
  write.csv(centroids_out, file.path(output_dir, "roi_centroids.csv"),
            row.names = FALSE)
  write.csv(checks_out, file.path(output_dir, "tracking_checks.csv"),
            row.names = FALSE)

  actual_peak <- max(vapply(c(all_grids, median_grids), max, numeric(1L)))
  scale_max <- ceiling(actual_peak * 100) / 100
  if (actual_peak > scale_max) stop("Color scale clips a group peak")
  draw_composite(all_grids, scale_max,
                 file.path(output_dir, "four_groups_heatmaps.png"))
  for (slug in names(all_grids)) {
    draw_individual(all_grids[[slug]], scale_max,
      file.path(output_dir, slug, paste0(slug, "_heatmap.png")),
      title = gsub("_", " ", slug))
  }
  draw_composite(median_grids, scale_max,
    file.path(output_dir, "four_groups_median_heatmaps.png"),
    figure_title = "Group median occupancy")
  for (slug in names(median_grids)) {
    draw_individual(median_grids[[slug]], scale_max,
      file.path(output_dir, slug, paste0(slug, "_median_heatmap.png")),
      title = paste(gsub("_", " ", slug), "- median"))
  }
  writeLines(c(
    "Median occupancy: per-bin median across animal percentage maps, then Gaussian smoothing.",
    "Median maps are not renormalized and need not sum to 100%; unvisited bins contribute zeros.",
    "Mean and median heatmaps share one color scale across all groups.",
    "These are occupancy maps, not time-aligned median XY trajectories.",
    "Display: 6x bilinear upsampling; linear color mapping; opaque white 300 dpi PNG.",
    "Missing XY pairs: linear interpolation in raw coordinates using trial timestamps.",
    paste("Maximum surrounding-valid-position span (s):", MAX_INTERPOLATION_SPAN_S),
    "No extrapolation; longer and start/end gaps remain missing.",
    "Each animal is normalized by its observed + interpolated frames, then averaged equally.",
    paste("Originally missing frames:", sum(checks_out$originally_missing_frames)),
    paste("Interpolated frames:", sum(checks_out$interpolated_frames)),
    paste("Gaussian smoothing (cm):", SMOOTHING_CM),
    paste("Bin dimensions (cm):", BIN_CM, "x", BIN_CM),
    paste("Shared color range: 0 to", format(scale_max, digits = 5),
          "% of usable frames (observed + interpolated) per 0.25 cm2 bin"),
    paste("Observed smoothed maximum (%):", format(actual_peak, digits = 8)),
    paste("Total frames:", sum(checks_out$total_frames)),
    paste("Remaining missing tracking frames:", sum(checks_out$missing_frames)),
    "Panel order: WT Sal, WT PO, LL SAL, LL PO",
    "Positive group Y points toward the upper ROI edge.",
    "Predator odor end was not specified."
  ), file.path(output_dir, "METHOD_AND_CHECKS.txt"))
  message("Completed ", length(ids), " animals; ",
          sum(checks_out$total_frames), " frames; ",
          sum(checks_out$interpolated_frames), " interpolated positions; ",
          sum(checks_out$missing_frames), " remaining missing positions. ",
          "Shared color range: 0 to ", format(scale_max, digits = 5), "%.")
  invisible(list(corners = corners_out, centroids = centroids_out,
                 checks = checks_out, color_max = scale_max,
                 mean_grids = all_grids, median_grids = median_grids))
}

arguments <- commandArgs(trailingOnly = TRUE)
if (length(arguments) >= 1L) {
  INPUT_DIR <- arguments[1L]
  OUTPUT_DIR <- file.path(INPUT_DIR, "results_mean_median")
}
if (length(arguments) >= 2L) OUTPUT_DIR <- arguments[2L]
run_pipeline(INPUT_DIR, OUTPUT_DIR)
