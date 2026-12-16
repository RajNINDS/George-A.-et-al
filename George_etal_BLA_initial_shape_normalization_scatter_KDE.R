# Shape normalization, radial remapping, scatter plots and KDE maps
# -----------------------------------------------------------------
# Original coordinate fields:
#   Capsule polygon: X, Y
#   Cell positions:  XStart, YStart
#
# Outputs:
#   00_coordinate_and_alignment_QC.csv
#   01_shape_normalized_cell_coordinates.csv
#   02_subregion_mapping_QC.csv
#   03_subregion_cell_counts_by_animal.csv
#   Figure_1_individual_animal_scatters.pdf
#   Figure_2_genotype_scatters.pdf
#   Figure_3_genotype_KDE_common_scale.pdf
#   Figure_4_KDE_difference_maps_common_scale.pdf
#   individual_animal_scatters/*.png
#   genotype_scatters/*.png
#   genotype_KDE/*.png
#   KDE_differences/*.png

options(stringsAsFactors = FALSE, scipen = 999)
#set your working directory
setwd()
# ------------------------------- configuration -------------------------------

# The input folder should be directly inside the project directory.
INPUT_DIR <- Sys.getenv(
  "BLA_INITIAL_INPUT_DIR",
  file.path(getwd(), "Compiled_BLA_Fos_Input")
)

OUTPUT_DIR <- Sys.getenv(
  "BLA_INITIAL_NORMALIZATION_OUTPUT_DIR",
  file.path(getwd(), "BLA_initial_shape_normalization_results")
)

# ImageJ ROI zip containing capsule, LA, BLAam and BLAal polygons for each bregma.
DEFAULT_ROI_ZIP <- file.path(getwd(), "RoiSet_BLAsubdivisions.zip")
if (!file.exists(DEFAULT_ROI_ZIP)) {
  DEFAULT_ROI_ZIP <- file.path(getwd(), "upload", "RoiSet_BLAsubdivisions.zip")
}
ROI_ZIP <- Sys.getenv("BLA_SUBREGION_ROI_ZIP", DEFAULT_ROI_ZIP)

BREGMAS <- c(-1.06, -1.22, -1.34, -1.46, -1.56)

# Choose the genotypes included in normalization, group plots and KDE maps.
GENOTYPES <- c()
ANGLE_COUNT <- 360L
KDE_GRID_SIZE <- 300L
SUBREGION_GRID_SIZE <- 360L
SUBREGION_SMOOTHING_SIGMA <- 12.5
REGIONS <- c("LA", "BLAam", "BLAal")
REGION_COLORS <- c(
  LA = "#6DAF8D",
  BLAam = "#DB726E",
  BLAal = "#9D7DA9"
)

REGION_FILL_ALPHA <- 0.30
INDIVIDUAL_DOT_CEX <- 0.40
GENOTYPE_DOT_CEX <- 0.30

# Individual image export settings.
PNG_WIDTH_PX <- 1800L
PNG_HEIGHT_PX <- 1800L
PNG_RESOLUTION_DPI <- 300L

KDE_BANDWIDTH <- 0.11

dir.create(OUTPUT_DIR, recursive = TRUE, showWarnings = FALSE)

# --------------------------------- geometry ----------------------------------

polygon_area <- function(polygon) {
  next_i <- c(2:nrow(polygon), 1L)
  abs(sum(
    polygon[, 1] * polygon[next_i, 2] -
      polygon[, 2] * polygon[next_i, 1]
  )) / 2
}

polygon_centroid <- function(polygon) {
  next_i <- c(2:nrow(polygon), 1L)
  cross <- polygon[, 1] * polygon[next_i, 2] -
    polygon[next_i, 1] * polygon[, 2]
  signed_area <- sum(cross) / 2

  if (!is.finite(signed_area) || abs(signed_area) < 1e-12) {
    return(colMeans(polygon))
  }

  c(
    sum((polygon[, 1] + polygon[next_i, 1]) * cross) /
      (6 * signed_area),
    sum((polygon[, 2] + polygon[next_i, 2]) * cross) /
      (6 * signed_area)
  )
}

cross2 <- function(ax, ay, bx, by) ax * by - ay * bx

radial_profile <- function(polygon, angles) {
  # Distance from the origin to the first polygon-boundary intersection
  # along each ray.
  next_i <- c(2:nrow(polygon), 1L)
  start_x <- polygon[, 1]
  start_y <- polygon[, 2]
  segment_x <- polygon[next_i, 1] - start_x
  segment_y <- polygon[next_i, 2] - start_y
  radius <- rep(NA_real_, length(angles))

  for (k in seq_along(angles)) {
    direction_x <- cos(angles[k])
    direction_y <- sin(angles[k])
    denominator <- cross2(
      direction_x, direction_y, segment_x, segment_y
    )
    usable <- abs(denominator) > 1e-10
    t <- rep(NA_real_, length(denominator))
    u <- rep(NA_real_, length(denominator))

    t[usable] <- cross2(
      start_x[usable], start_y[usable],
      segment_x[usable], segment_y[usable]
    ) / denominator[usable]
    u[usable] <- cross2(
      start_x[usable], start_y[usable],
      direction_x, direction_y
    ) / denominator[usable]

    intersects <- usable & t >= 0 & u >= -1e-9 & u <= 1 + 1e-9
    if (any(intersects)) radius[k] <- min(t[intersects])
  }

  if (any(!is.finite(radius))) {
    good <- is.finite(radius)
    if (!any(good)) stop("A capsule could not be represented radially")
    radius[!good] <- approx(
      c(angles[good] - 2 * pi, angles[good], angles[good] + 2 * pi),
      rep(radius[good], 3L),
      xout = angles[!good], rule = 2
    )$y
  }
  radius
}

periodic_interp <- function(angles, values, query) {
  approx(
    c(angles - 2 * pi, angles, angles + 2 * pi),
    rep(values, 3L),
    xout = query %% (2 * pi), rule = 2
  )$y
}

profile_to_polygon <- function(profile, angles) {
  cbind(profile * cos(angles), profile * sin(angles))
}

points_in_polygon <- function(points, polygon) {
  if (!nrow(points)) return(logical())
  x <- points[, 1]
  y <- points[, 2]
  inside <- rep(FALSE, nrow(points))
  j <- nrow(polygon)

  for (i in seq_len(nrow(polygon))) {
    xi <- polygon[i, 1]; yi <- polygon[i, 2]
    xj <- polygon[j, 1]; yj <- polygon[j, 2]
    crosses <- ((yi > y) != (yj > y)) &
      (x < (xj - xi) * (y - yi) / ((yj - yi) + 1e-300) + xi)
    inside <- xor(inside, crosses)
    j <- i
  }
  inside
}

distance_to_polygon <- function(points, polygon) {

  if (!nrow(points)) return(numeric())
  next_i <- c(2:nrow(polygon), 1L)
  best_squared <- rep(Inf, nrow(points))

  for (i in seq_len(nrow(polygon))) {
    start_x <- polygon[i, 1]
    start_y <- polygon[i, 2]
    edge_x <- polygon[next_i[i], 1] - start_x
    edge_y <- polygon[next_i[i], 2] - start_y
    denominator <- edge_x^2 + edge_y^2
    if (denominator <= 0) next

    position <- (
      (points[, 1] - start_x) * edge_x +
        (points[, 2] - start_y) * edge_y
    ) / denominator
    position <- pmax(0, pmin(1, position))
    dx <- points[, 1] - (start_x + position * edge_x)
    dy <- points[, 2] - (start_y + position * edge_y)
    best_squared <- pmin(best_squared, dx^2 + dy^2)
  }

  distance <- sqrt(best_squared)
  ifelse(points_in_polygon(points, polygon), distance, -distance)
}

# ------------------------------- input files ---------------------------------

read_capsule <- function(path) {
  data <- read.csv(path, check.names = FALSE)
  if (!all(c("X", "Y") %in% names(data))) {
    stop("Capsule file is missing X/Y columns: ", basename(path))
  }
  polygon <- cbind(
    X = suppressWarnings(as.numeric(data[["X"]])),
    Y = suppressWarnings(as.numeric(data[["Y"]]))
  )
  polygon[is.finite(polygon[, 1]) & is.finite(polygon[, 2]), , drop = FALSE]
}

read_cells <- function(path) {
  data <- read.csv(path, check.names = FALSE)
  if (!all(c("XStart", "YStart") %in% names(data))) {
    stop("Cellmarker file is missing XStart/YStart columns: ", basename(path))
  }
  points <- cbind(
    XStart = suppressWarnings(as.numeric(data[["XStart"]])),
    YStart = suppressWarnings(as.numeric(data[["YStart"]]))
  )
  points[is.finite(points[, 1]) & is.finite(points[, 2]), , drop = FALSE]
}

parse_file <- function(path) {
  name <- basename(path)
  key <- sub("_(Capsule|Cellmarker)\\.csv$", "", name)
  kind <- sub("^.*_(Capsule|Cellmarker)\\.csv$", "\\1", name)
  bregma_match <- regexpr("^-?[0-9]+\\.[0-9]+", name)

  animal_match <- regexpr("(WT|CRD|VL)[0-9]+", name)
  side_match <- regexpr("BLA[12]", name)
  if (any(c(bregma_match[1], animal_match[1], side_match[1]) < 0L)) {
    return(NULL)
  }
  bregma <- regmatches(name, bregma_match)
  animal <- regmatches(name, animal_match)
  side <- regmatches(name, side_match)
  genotype <- sub("[0-9]+$", "", animal)

  list(
    key = key,
    kind = kind,
    bregma = as.numeric(bregma),
    animal = animal,
    genotype = genotype,
    side = side,
    path = path
  )
}

load_records <- function() {
  files <- list.files(
    INPUT_DIR,
    pattern = "_(Capsule|Cellmarker)\\.csv$",
    full.names = TRUE,
    recursive = TRUE
  )
  parsed <- lapply(files, parse_file)
  parsed <- parsed[!vapply(parsed, is.null, logical(1))]
  keys <- unique(vapply(parsed, `[[`, character(1), "key"))
  records <- list()

  for (key in sort(keys)) {
    pair <- parsed[vapply(parsed, function(z) identical(z$key, key), logical(1))]
    kinds <- vapply(pair, `[[`, character(1), "kind")
    if (!all(c("Capsule", "Cellmarker") %in% kinds)) {
      stop("Incomplete Capsule/Cellmarker pair: ", key)
    }

    info <- pair[[1L]]
    capsule_path <- pair[[which(kinds == "Capsule")[1L]]]$path
    cell_path <- pair[[which(kinds == "Cellmarker")[1L]]]$path
    capsule <- read_capsule(capsule_path)
    cells <- read_cells(cell_path)

    # The original dataset uses X/Y for the capsule and XStart/YStart for
    # cells. They are already in the same full-resolution pixel coordinates.
    centre <- polygon_centroid(capsule)

    records[[length(records) + 1L]] <- list(
      key = key,
      animal = info$animal,
      genotype = info$genotype,
      bregma = info$bregma,
      side = info$side,
      capsule_raw = capsule,
      cells_raw = cells,
      capsule_centred = sweep(capsule, 2L, centre, `-`),
      cells_centred = sweep(cells, 2L, centre, `-`),
      capsule_file = basename(capsule_path),
      cellmarker_file = basename(cell_path)
    )
  }

  for (bregma in BREGMAS) {
    selected <- records[vapply(records, function(z) {
      isTRUE(all.equal(z$bregma, bregma, tolerance = 1e-8))
    }, logical(1))]
    counts <- vapply(GENOTYPES, function(genotype) {
      sum(vapply(selected, function(z) identical(z$genotype, genotype), logical(1)))
    }, integer(1))
    if (any(counts == 0L) || length(unique(counts)) != 1L) {
      stop(
        "Expected a balanced WT/CRD/VL design at bregma ", bregma,
        "; found ", paste(names(counts), counts, collapse = ", ")
      )
    }
  }
  records
}

# ------------------------ hemisphere-orientation choice ----------------------

choose_bla2_mirroring <- function(records, angles) {
  bla1_profiles <- list()
  bla2_no_flip <- list()
  bla2_flip <- list()

  for (record in records) {
    polygon <- record$capsule_centred
    polygon <- polygon / sqrt(polygon_area(polygon))

    if (identical(record$side, "BLA1")) {
      bla1_profiles[[length(bla1_profiles) + 1L]] <-
        radial_profile(polygon, angles)
    } else {
      bla2_no_flip[[length(bla2_no_flip) + 1L]] <-
        radial_profile(polygon, angles)
      flipped <- polygon
      flipped[, 1] <- -flipped[, 1]
      bla2_flip[[length(bla2_flip) + 1L]] <-
        radial_profile(flipped, angles)
    }
  }

  if (!length(bla1_profiles) || !length(bla2_no_flip)) {
    stop("Both BLA1 and BLA2 records are required to determine mirroring")
  }

  reference <- apply(do.call(rbind, bla1_profiles), 2L, median)
  mse_no_flip <- median(vapply(bla2_no_flip, function(profile) {
    mean((profile - reference)^2)
  }, numeric(1)))
  mse_flip <- median(vapply(bla2_flip, function(profile) {
    mean((profile - reference)^2)
  }, numeric(1)))

  list(
    flip_BLA2 = mse_flip < mse_no_flip,
    choice = if (mse_flip < mse_no_flip) "flip_BLA2" else "do_not_flip_BLA2",
    mse_no_flip = mse_no_flip,
    mse_flip = mse_flip
  )
}

# ---------------------- shape normalization and remapping ---------------------

normalize_bregma <- function(all_records, bregma) {
  records <- all_records[vapply(all_records, function(z) {
    isTRUE(all.equal(z$bregma, bregma, tolerance = 1e-8))
  }, logical(1))]
  angles <- seq(0, 2 * pi, length.out = ANGLE_COUNT + 1L)[-(ANGLE_COUNT + 1L)]
  mirroring <- choose_bla2_mirroring(records, angles)
  profiles <- list()

  # 1. Centre on the capsule centroid, align hemispheres, orient dorsal up,
  #    and scale every capsule to unit area.
  for (i in seq_along(records)) {
    record <- records[[i]]
    polygon <- record$capsule_centred
    points <- record$cells_centred

    if (mirroring$flip_BLA2 && identical(record$side, "BLA2")) {
      polygon[, 1] <- -polygon[, 1]
      points[, 1] <- -points[, 1]
    }

    # ImageJ Y increases downward. Reflect all polygons and points so dorsal
    # appears at the top of the final figures.
    polygon[, 2] <- -polygon[, 2]
    points[, 2] <- -points[, 2]

    area <- polygon_area(polygon)
    unit_polygon <- polygon / sqrt(area)
    profile <- radial_profile(unit_polygon, angles)

    record$polygon_aligned <- polygon
    record$points_aligned <- points
    record$area_px2 <- area
    record$profile_unit_area <- profile
    records[[i]] <- record
    profiles[[i]] <- profile
  }

  # 2. The bregma-specific template is the pointwise median of all unit-area
  #    radial profiles, then rescaled once more to have exactly area 1.
  template_profile <- apply(do.call(rbind, profiles), 2L, median)
  template <- profile_to_polygon(template_profile, angles)
  template_profile <- template_profile / sqrt(polygon_area(template))
  template <- profile_to_polygon(template_profile, angles)

  # 3. Radially remap each cell into the common template.
  for (i in seq_along(records)) {
    record <- records[[i]]
    individual_polygon <- record$polygon_aligned / sqrt(record$area_px2)
    individual_profile <- radial_profile(individual_polygon, angles)
    unit_points <- record$points_aligned / sqrt(record$area_px2)

    theta <- atan2(unit_points[, 2], unit_points[, 1]) %% (2 * pi)
    radius <- sqrt(rowSums(unit_points^2))
    individual_boundary <- periodic_interp(
      angles, individual_profile, theta
    )
    rho <- radius / individual_boundary
    template_boundary <- periodic_interp(angles, template_profile, theta)

    # Preserve angular position and relative centre-to-boundary position.
    # Cap only the plotted location of rare rounding-adjacent outside points.
    mapped_radius <- pmin(rho, 0.997) * template_boundary
    mapped <- cbind(
      x_normalized = mapped_radius * cos(theta),
      y_normalized = mapped_radius * sin(theta)
    )

    record$theta <- theta
    record$rho <- rho
    record$points_normalized <- mapped
    record$outside_fraction <- mean(rho > 1)
    record$outside_beyond_1p02 <- sum(rho > 1.02)
    records[[i]] <- record
  }

  list(
    bregma = bregma,
    angles = angles,
    mirroring = mirroring,
    template_profile = template_profile,
    template = template,
    records = records
  )
}

# ---------------------- ImageJ subregion ROI remapping ------------------------

read_u16_be <- function(bytes, offset, n = 1L) {
  connection <- rawConnection(
    bytes[(offset + 1L):(offset + 2L * n)], "rb"
  )
  on.exit(close(connection))
  readBin(
    connection, integer(), n = n, size = 2L,
    signed = FALSE, endian = "big"
  )
}

read_f32_be <- function(bytes, offset, n) {
  connection <- rawConnection(
    bytes[(offset + 1L):(offset + 4L * n)], "rb"
  )
  on.exit(close(connection))
  readBin(connection, numeric(), n = n, size = 4L, endian = "big")
}

read_imagej_polygon_roi <- function(bytes) {
  if (!identical(rawToChar(bytes[1:4]), "Iout")) {
    stop("The ROI file does not have an ImageJ Iout header")
  }
  roi_type <- as.integer(bytes[7L])
  if (roi_type != 0L) {
    stop("Expected ImageJ polygon ROI type 0; found ", roi_type)
  }

  header <- read_u16_be(bytes, 8L, 5L)
  top <- header[1]
  left <- header[2]
  vertex_count <- header[5]
  options <- read_u16_be(bytes, 50L, 1L)
  subpixel <- bitwAnd(options, 128L) != 0L

  if (subpixel && length(bytes) >= 64L + 12L * vertex_count) {
    x <- read_f32_be(bytes, 64L + 4L * vertex_count, vertex_count)
    y <- read_f32_be(bytes, 64L + 8L * vertex_count, vertex_count)
  } else {
    x <- read_u16_be(bytes, 64L, vertex_count) + left
    y <- read_u16_be(bytes, 64L + 2L * vertex_count, vertex_count) + top
  }
  cbind(x, y)
}

load_reference_rois <- function(zip_path) {
  if (!file.exists(zip_path)) {
    stop(
      "Subregion ROI zip was not found: ", zip_path,
      "\nPut RoiSet_BLAsubdivisions.zip in the project folder or set ROI_ZIP."
    )
  }

  names_in_zip <- unzip(zip_path, list = TRUE)$Name
  pattern <- "^Bregma(-[0-9]+\\.[0-9]+)_(capsule|LA|BLAam|BLAal)\\.roi$"
  output <- list()

  for (name in names_in_zip) {
    pieces <- regmatches(basename(name), regexec(pattern, basename(name)))[[1L]]
    if (!length(pieces)) next

    connection <- unz(zip_path, name, open = "rb")
    bytes <- readBin(connection, "raw", n = 10000000L)
    close(connection)

    bregma_key <- sprintf("%.2f", as.numeric(pieces[2L]))
    region <- pieces[3L]
    if (is.null(output[[bregma_key]])) output[[bregma_key]] <- list()
    output[[bregma_key]][[region]] <- read_imagej_polygon_roi(bytes)
  }

  for (bregma in BREGMAS) {
    key <- sprintf("%.2f", bregma)
    missing <- setdiff(c("capsule", REGIONS), names(output[[key]]))
    if (length(missing)) {
      stop(
        "Missing ImageJ ROIs at bregma ", key, ": ",
        paste(missing, collapse = ", ")
      )
    }
  }
  output
}

align_reference_to_template <- function(reference, analysis) {
  capsule <- reference$capsule
  centre <- polygon_centroid(capsule)
  scale <- sqrt(polygon_area(capsule))

  transform_polygon <- function(polygon, horizontal_flip) {
    output <- sweep(polygon, 2L, centre, `-`) / scale
    if (horizontal_flip) output[, 1] <- -output[, 1]
    output[, 2] <- -output[, 2]
    output
  }

  capsule_no_flip <- transform_polygon(capsule, FALSE)
  capsule_flip <- transform_polygon(capsule, TRUE)
  profile_no_flip <- radial_profile(capsule_no_flip, analysis$angles)
  profile_flip <- radial_profile(capsule_flip, analysis$angles)
  mse_no_flip <- mean((profile_no_flip - analysis$template_profile)^2)
  mse_flip <- mean((profile_flip - analysis$template_profile)^2)
  horizontal_flip <- mse_flip < mse_no_flip

  aligned <- lapply(
    reference, transform_polygon, horizontal_flip = horizontal_flip
  )
  list(
    polygons = aligned,
    reference_profile = radial_profile(aligned$capsule, analysis$angles),
    horizontal_flip = horizontal_flip,
    mse_no_flip = mse_no_flip,
    mse_flip = mse_flip
  )
}

map_template_points_to_reference <- function(points, analysis, aligned) {
  theta <- atan2(points[, 2], points[, 1]) %% (2 * pi)
  radius <- sqrt(rowSums(points^2))
  template_boundary <- periodic_interp(
    analysis$angles, analysis$template_profile, theta
  )
  rho <- radius / template_boundary
  reference_boundary <- periodic_interp(
    analysis$angles, aligned$reference_profile, theta
  )
  reference_radius <- rho * reference_boundary
  cbind(
    reference_radius * cos(theta),
    reference_radius * sin(theta)
  )
}

assign_reference_regions <- function(reference_points, polygons) {
  # The three ImageJ regions were traced separately, so small gaps or overlaps
  # can occur after remapping. The largest signed boundary distance assigns
  # every point to exactly one region and creates shared internal boundaries.
  scores <- sapply(REGIONS, function(region) {
    distance_to_polygon(reference_points, polygons[[region]])
  })
  max.col(scores, ties.method = "first")
}

gaussian_kernel_1d <- function(sigma) {
  radius <- ceiling(4 * sigma)
  positions <- seq.int(-radius, radius)
  kernel <- exp(-(positions^2) / (2 * sigma^2))
  kernel / sum(kernel)
}

reflecting_gaussian_filter <- function(values, kernel) {
  radius <- (length(kernel) - 1L) %/% 2L
  n <- length(values)
  if (radius >= n) stop("Gaussian kernel is wider than the mapping grid")

  # Reflection padding avoids artificial edge depressions during convolution.
  left <- rev(values[seq.int(2L, radius + 1L)])
  right <- rev(values[seq.int(n - radius, n - 1L)])
  padded <- c(left, values, right)
  filtered <- stats::filter(padded, kernel, sides = 2)
  as.numeric(filtered[seq.int(radius + 1L, radius + n)])
}

gaussian_blur_matrix <- function(values, sigma) {
  kernel <- gaussian_kernel_1d(sigma)
  # A Gaussian is separable: filter rows and then columns.
  row_filtered <- t(apply(values, 1L, reflecting_gaussian_filter,
                          kernel = kernel))
  apply(row_filtered, 2L, reflecting_gaussian_filter, kernel = kernel)
}

build_subregion_mapping <- function(analysis, reference_rois) {
  key <- sprintf("%.2f", analysis$bregma)
  aligned <- align_reference_to_template(reference_rois[[key]], analysis)
  limit <- max(abs(analysis$template)) * 1.005
  x <- seq(-limit, limit, length.out = SUBREGION_GRID_SIZE)
  y <- seq(-limit, limit, length.out = SUBREGION_GRID_SIZE)
  grid <- as.matrix(expand.grid(x = x, y = y))
  inside <- points_in_polygon(grid, analysis$template)

  # Reproduce the earlier notch fix. Construct a signed-distance field for
  # each independently traced reference polygon, smooth all three fields, and
  # select the largest field at every pixel. This creates one categorical
  # partition with smooth shared interfaces and no gaps or overlaps.
  reference_points <- map_template_points_to_reference(
    grid, analysis, aligned
  )
  signed_distance_fields <- lapply(REGIONS, function(region) {
    matrix(
      distance_to_polygon(reference_points, aligned$polygons[[region]]),
      nrow = length(x), ncol = length(y)
    )
  })
  smoothed_fields <- lapply(
    signed_distance_fields,
    gaussian_blur_matrix,
    sigma = SUBREGION_SMOOTHING_SIGMA
  )
  score_columns <- do.call(cbind, lapply(smoothed_fields, as.vector))
  label_vector <- max.col(score_columns, ties.method = "first")
  label_vector[!inside] <- NA_integer_
  labels_inside <- label_vector[inside]
  label_matrix <- matrix(
    label_vector, nrow = length(x), ncol = length(y)
  )
  masks <- setNames(lapply(seq_along(REGIONS), function(index) {
    label_matrix == index
  }), REGIONS)
  fractions <- setNames(vapply(seq_along(REGIONS), function(index) {
    mean(labels_inside == index)
  }, numeric(1)), REGIONS)

  list(
    x = x,
    y = y,
    label_matrix = label_matrix,
    masks = masks,
    # Retain the continuous smoothed fields for smooth plotting of shared
    # subregion interfaces. Cell labels still come from label_matrix above.
    score_fields = smoothed_fields,
    area_fraction = fractions,
    aligned = aligned
  )
}

lookup_subregion <- function(points, mapping) {
  x_index <- round(
    (points[, 1] - mapping$x[1]) / (mapping$x[2] - mapping$x[1])
  ) + 1L
  y_index <- round(
    (points[, 2] - mapping$y[1]) / (mapping$y[2] - mapping$y[1])
  ) + 1L
  x_index <- pmax(1L, pmin(length(mapping$x), x_index))
  y_index <- pmax(1L, pmin(length(mapping$y), y_index))
  label <- mapping$label_matrix[cbind(x_index, y_index)]
  REGIONS[label]
}

export_subregion_mapping_qc <- function(analyses, mappings) {
  rows <- lapply(names(analyses), function(key) {
    mapping <- mappings[[key]]
    data.frame(
      bregma = as.numeric(key),
      reference_horizontal_flip = mapping$aligned$horizontal_flip,
      reference_mse_no_flip = mapping$aligned$mse_no_flip,
      reference_mse_flip = mapping$aligned$mse_flip,
      smoothing_sigma_grid_pixels = SUBREGION_SMOOTHING_SIGMA,
      LA_area_fraction = mapping$area_fraction["LA"],
      BLAam_area_fraction = mapping$area_fraction["BLAam"],
      BLAal_area_fraction = mapping$area_fraction["BLAal"],
      stringsAsFactors = FALSE
    )
  })
  write.csv(
    do.call(rbind, rows),
    file.path(OUTPUT_DIR, "02_subregion_mapping_QC.csv"),
    row.names = FALSE, na = ""
  )
}

# ----------------------------------- KDE --------------------------------------

make_grid <- function(template) {
  limit <- max(abs(template)) * 1.08
  x <- seq(-limit, limit, length.out = KDE_GRID_SIZE)
  y <- seq(-limit, limit, length.out = KDE_GRID_SIZE)
  grid <- as.matrix(expand.grid(x = x, y = y))
  mask <- matrix(
    points_in_polygon(grid, template),
    nrow = length(x), ncol = length(y)
  )
  list(
    x = x,
    y = y,
    grid = grid,
    mask = mask,
    pixel_area = (x[2] - x[1]) * (y[2] - y[1])
  )
}

boundary_corrected_kde <- function(points, grid) {
  density <- matrix(0, nrow = length(grid$x), ncol = length(grid$y))
  mask_vector <- as.vector(grid$mask)

  for (i in seq_len(nrow(points))) {
    kernel <- exp(
      -((grid$grid[, 1] - points[i, 1])^2 +
          (grid$grid[, 2] - points[i, 2])^2) /
        (2 * KDE_BANDWIDTH^2)
    )
    kernel[!mask_vector] <- 0

    # Renormalizing every truncated kernel corrects the ROI boundary bias.
    integral <- sum(kernel) * grid$pixel_area
    if (integral > 0) {
      density <- density + matrix(
        kernel / integral,
        nrow = nrow(density), ncol = ncol(density)
      )
    }
  }

  # Equal-animal KDE: each animal map integrates to one.
  total_mass <- sum(density) * grid$pixel_area
  if (total_mass > 0) density <- density / total_mass
  density
}

build_kde <- function(analyses) {
  output <- list()

  for (key in names(analyses)) {
    analysis <- analyses[[key]]
    grid <- make_grid(analysis$template)
    animal_maps <- list()

    for (record in analysis$records) {
      animal_maps[[record$animal]] <- boundary_corrected_kde(
        record$points_normalized, grid
      )
    }

    genotype_maps <- lapply(GENOTYPES, function(genotype) {
      animals <- vapply(
        analysis$records[vapply(analysis$records, function(z) {
          identical(z$genotype, genotype)
        }, logical(1))],
        `[[`, character(1), "animal"
      )
      maps <- animal_maps[names(animal_maps) %in% animals]
      Reduce(`+`, maps) / length(maps)
    })
    names(genotype_maps) <- GENOTYPES

    comparators <- setdiff(GENOTYPES, "WT")
    difference_maps <- setNames(
      lapply(comparators, function(comparator) {
        genotype_maps[[comparator]] - genotype_maps[["WT"]]
      }),
      paste(comparators, "- WT")
    )

    output[[key]] <- list(
      grid = grid,
      animal_maps = animal_maps,
      genotype_maps = genotype_maps,
      difference_maps = difference_maps
    )
  }
  output
}

# --------------------------------- data export --------------------------------

export_coordinates_and_qc <- function(analyses, mappings) {
  coordinates <- list()
  qc <- list()
  subregion_counts <- list()

  for (key in names(analyses)) {
    analysis <- analyses[[key]]
    for (record in analysis$records) {
      inside <- points_in_polygon(record$cells_raw, record$capsule_raw)
      qc[[length(qc) + 1L]] <- data.frame(
        animal = record$animal,
        genotype = record$genotype,
        bregma = record$bregma,
        side = record$side,
        cell_count = nrow(record$cells_raw),
        capsule_area_px2 = record$area_px2,
        fraction_XStart_YStart_inside_capsule = mean(inside),
        outside_fraction_after_normalization = record$outside_fraction,
        outside_beyond_rho_1.02 = record$outside_beyond_1p02,
        BLA2_mirroring_choice = analysis$mirroring$choice,
        BLA2_mse_no_flip = analysis$mirroring$mse_no_flip,
        BLA2_mse_flip = analysis$mirroring$mse_flip,
        capsule_file = record$capsule_file,
        cellmarker_file = record$cellmarker_file,
        stringsAsFactors = FALSE
      )

      subregion <- lookup_subregion(
        record$points_normalized, mappings[[key]]
      )
      coordinates[[length(coordinates) + 1L]] <- data.frame(
        animal = record$animal,
        genotype = record$genotype,
        bregma = record$bregma,
        side = record$side,
        cell_id = seq_len(nrow(record$points_normalized)),
        x_normalized = record$points_normalized[, 1],
        y_normalized = record$points_normalized[, 2],
        theta_radians = record$theta,
        rho = record$rho,
        subregion = subregion,
        was_outside_traced_capsule = record$rho > 1,
        stringsAsFactors = FALSE
      )

      for (region in REGIONS) {
        subregion_counts[[length(subregion_counts) + 1L]] <- data.frame(
          animal = record$animal,
          genotype = record$genotype,
          bregma = record$bregma,
          side = record$side,
          subregion = region,
          cell_count = sum(subregion == region, na.rm = TRUE),
          stringsAsFactors = FALSE
        )
      }
    }
  }

  write.csv(
    do.call(rbind, qc),
    file.path(OUTPUT_DIR, "00_coordinate_and_alignment_QC.csv"),
    row.names = FALSE, na = ""
  )
  write.csv(
    do.call(rbind, coordinates),
    file.path(OUTPUT_DIR, "01_shape_normalized_cell_coordinates.csv"),
    row.names = FALSE, na = ""
  )
  write.csv(
    do.call(rbind, subregion_counts),
    file.path(OUTPUT_DIR, "03_subregion_cell_counts_by_animal.csv"),
    row.names = FALSE, na = ""
  )
}

# ---------------------------------- plotting ----------------------------------

draw_outline <- function(template, line_width = 1.2) {
  polygon(
    template[, 1], template[, 2],
    border = "black", col = NA, lwd = line_width
  )
}

clip_kde_to_outline <- function(template, fill = par("bg")) {
  # Cover everything outside the vector BLA polygon after image() is drawn.
  # This removes the stair-stepped edge created by an NA raster mask without
  # altering any KDE values inside the outline.
  limits <- par("usr")
  outer_x <- c(limits[1], limits[2], limits[2], limits[1], limits[1])
  outer_y <- c(limits[3], limits[3], limits[4], limits[4], limits[3])
  inner <- rbind(template, template[1, , drop = FALSE])
  polypath(
    x = c(outer_x, NA_real_, inner[, 1]),
    y = c(outer_y, NA_real_, inner[, 2]),
    col = fill, border = NA, rule = "evenodd"
  )
}

draw_subregion_fills <- function(mapping, alpha = REGION_FILL_ALPHA) {
  image(
    mapping$x,
    mapping$y,
    mapping$label_matrix,
    col = adjustcolor(unname(REGION_COLORS), alpha.f = alpha),
    breaks = seq(0.5, length(REGIONS) + 0.5, by = 1),
    add = TRUE,
    useRaster = TRUE
  )
}

draw_subregion_contours <- function(
    mapping, line_width = 1.15, colors = REGION_COLORS) {
  # KDE panels request one black colour. Draw those interfaces directly from
  # the continuous signed-distance score fields instead of the categorical
  # mask; this preserves the same region classification while eliminating
  # raster stair steps from the displayed lines.
  if (length(colors) == 1L && !is.null(mapping$score_fields)) {
    pairs <- utils::combn(seq_along(REGIONS), 2L)
    for (column in seq_len(ncol(pairs))) {
      first <- pairs[1L, column]
      second <- pairs[2L, column]
      difference <-
        mapping$score_fields[[first]] - mapping$score_fields[[second]]
      active <- mapping$label_matrix %in% c(first, second)
      difference[!active] <- NA_real_
      finite_values <- difference[is.finite(difference)]
      if (length(finite_values) && min(finite_values) <= 0 &&
          max(finite_values) >= 0) {
        contour(
          mapping$x, mapping$y, difference,
          levels = 0, drawlabels = FALSE, add = TRUE,
          col = colors, lwd = line_width
        )
      }
    }
    return(invisible(NULL))
  }

  for (region in REGIONS) {
    mask <- mapping$masks[[region]]
    if (any(mask, na.rm = TRUE) && any(!mask, na.rm = TRUE)) {
      contour(
        mapping$x, mapping$y, mask * 1,
        levels = 0.5, drawlabels = FALSE, add = TRUE,
        col = if (length(colors) == 1L) colors else colors[region],
        lwd = line_width
      )
    }
  }
}

plot_individual_scatters <- function(analyses, mappings) {
  path <- file.path(OUTPUT_DIR, "Figure_1_individual_animal_scatters.pdf")
  pdf(path, width = 13, height = 8.2, onefile = TRUE)
  old <- par(no.readonly = TRUE)
  on.exit({par(old); dev.off()}, add = TRUE)

  for (key in names(analyses)) {
    analysis <- analyses[[key]]
    mapping <- mappings[[key]]
    by_genotype <- lapply(GENOTYPES, function(genotype) {
      records <- analysis$records[vapply(analysis$records, function(z) {
        identical(z$genotype, genotype)
      }, logical(1))]
      records[order(vapply(records, `[[`, character(1), "animal"))]
    })
    names(by_genotype) <- GENOTYPES
    columns <- max(lengths(by_genotype))
    limit <- max(abs(analysis$template)) * 1.07

    par(
      mfrow = c(length(GENOTYPES), columns),
      mar = c(0.7, 0.7, 1.8, 0.7),
      oma = c(0, 0, 2.3, 0)
    )
    for (genotype in GENOTYPES) {
      for (column in seq_len(columns)) {
        record <- if (column <= length(by_genotype[[genotype]])) {
          by_genotype[[genotype]][[column]]
        } else NULL
        plot(
          NA, xlim = c(-limit, limit), ylim = c(-limit, limit),
          asp = 1, axes = FALSE, xlab = "", ylab = "",
          main = if (is.null(record)) "" else record$animal
        )
        if (!is.null(record)) {
          draw_subregion_fills(mapping)
          draw_subregion_contours(mapping, line_width = 0.85)
          draw_outline(analysis$template)
          points(
            record$points_normalized,
            pch = 16, cex = INDIVIDUAL_DOT_CEX, col = "black"
          )
          if (column == 1L) {
            mtext(genotype, side = 2, line = -0.2, font = 2, cex = 0.9)
          }
        }
      }
    }
    mtext(
      paste(
        "Original BLA shape-normalized cells | bregma", key,
        "| LA green; BLAam coral; BLAal purple"
      ),
      outer = TRUE, font = 2, cex = 1.2
    )
  }
  message("Wrote ", path)
}

plot_genotype_scatters <- function(analyses, mappings) {
  path <- file.path(OUTPUT_DIR, "Figure_2_genotype_scatters.pdf")
  pdf(path, width = 9.5, height = 13)
  old <- par(no.readonly = TRUE)
  on.exit({par(old); dev.off()}, add = TRUE)
  par(
    mfrow = c(length(BREGMAS), length(GENOTYPES)),
    mar = c(0.8, 0.8, 2, 0.8), oma = c(1, 2, 2.5, 1)
  )

  for (key in names(analyses)) {
    analysis <- analyses[[key]]
    mapping <- mappings[[key]]
    limit <- max(abs(analysis$template)) * 1.07

    for (genotype in GENOTYPES) {
      plot(
        NA, xlim = c(-limit, limit), ylim = c(-limit, limit),
        asp = 1, axes = FALSE, xlab = "", ylab = "",
        main = paste(genotype, " bregma", key)
      )
      draw_subregion_fills(mapping)
      draw_subregion_contours(mapping)
      draw_outline(analysis$template)
      for (record in analysis$records) {
        if (identical(record$genotype, genotype)) {
          points(
            record$points_normalized,
            pch = 16, cex = GENOTYPE_DOT_CEX, col = "black"
          )
        }
      }
    }
  }
  mtext(
    "Original BLA genotype scatters; one black dot per cell",
    outer = TRUE, font = 2, cex = 1.2
  )
  mtext(
    "LA = green | BLAam = coral | BLAal = purple",
    side = 1, outer = TRUE, line = -0.2, cex = 0.82
  )
  message("Wrote ", path)
}

plot_genotype_kde <- function(analyses, kde, mappings) {
  # True global maximum: identical colour meaning for every genotype/bregma.
  global_max <- max(unlist(lapply(kde, function(z) {
    unlist(z$genotype_maps)
  })), na.rm = TRUE)

  colours <- colorRampPalette(
    c("#5C53A5", "#A059A0", "#CE6693", "#EB7F86",
      "#F8A07E", "#FAC484", "#F3E79B")
  )(256L)
  breaks <- seq(0, global_max, length.out = length(colours) + 1L)

  path <- file.path(OUTPUT_DIR, "Figure_3_genotype_KDE_common_scale.pdf")
  pdf(path, width = 9.5, height = 13)
  old <- par(no.readonly = TRUE)
  on.exit({par(old); dev.off()}, add = TRUE)
  par(
    mfrow = c(length(BREGMAS), length(GENOTYPES)),
    mar = c(0.8, 0.8, 2, 0.8), oma = c(1, 2, 3, 1)
  )

  for (key in names(analyses)) {
    analysis <- analyses[[key]]
    mapping <- mappings[[key]]
    grid <- kde[[key]]$grid
    for (genotype in GENOTYPES) {
      map <- kde[[key]]$genotype_maps[[genotype]]
      map[!grid$mask] <- NA_real_
      image(
        grid$x, grid$y, map,
        col = colours, breaks = breaks, useRaster = TRUE,
        asp = 1, axes = FALSE, xlab = "", ylab = "",
        main = paste(genotype, " bregma", key)
      )
      clip_kde_to_outline(analysis$template)
      draw_subregion_contours(
        mapping, line_width = 0.8, colors = "black"
      )
      draw_outline(analysis$template, line_width = 1)
    }
  }
  mtext(
    "Equal-animal, boundary-corrected KDE; common scale across all panels",
    outer = TRUE, font = 2, cex = 1.15, line = 1
  )
  mtext(
    sprintf(
      "Range 0 to %.4g | Gaussian bandwidth sigma = %.2f normalized units",
      global_max, KDE_BANDWIDTH
    ),
    outer = TRUE, cex = 0.82, line = -0.2
  )
  mtext(
    "LA = green | BLAam = coral | BLAal = purple",
    side = 1, outer = TRUE, line = -0.2, cex = 0.82
  )
  message("Wrote ", path)
}

plot_kde_differences <- function(analyses, kde, mappings) {
  contrasts <- paste(setdiff(GENOTYPES, "WT"), "- WT")
  if (!length(contrasts)) return(invisible(NULL))
  global_limit <- max(abs(unlist(lapply(kde, function(z) {
    unlist(z$difference_maps)
  }))), na.rm = TRUE)
  colours <- colorRampPalette(c("#2166AC", "white", "#B2182B"))(256L)
  breaks <- seq(-global_limit, global_limit, length.out = length(colours) + 1L)

  path <- file.path(OUTPUT_DIR, "Figure_4_KDE_difference_maps_common_scale.pdf")
  pdf(path, width = max(5.0, 3.75 * length(contrasts)), height = 13)
  old <- par(no.readonly = TRUE)
  on.exit({par(old); dev.off()}, add = TRUE)
  par(
    mfrow = c(length(BREGMAS), length(contrasts)),
    mar = c(0.8, 0.8, 2, 0.8), oma = c(1, 2, 3, 1)
  )

  for (key in names(analyses)) {
    analysis <- analyses[[key]]
    mapping <- mappings[[key]]
    grid <- kde[[key]]$grid
    for (contrast in contrasts) {
      map <- kde[[key]]$difference_maps[[contrast]]
      map[!grid$mask] <- NA_real_
      image(
        grid$x, grid$y, map,
        col = colours, breaks = breaks, useRaster = TRUE,
        asp = 1, axes = FALSE, xlab = "", ylab = "",
        main = paste(contrast, " bregma", key)
      )
      clip_kde_to_outline(analysis$template)
      draw_subregion_contours(
        mapping, line_width = 0.8, colors = "black"
      )
      draw_outline(analysis$template, line_width = 1)
    }
  }
  mtext(
    "Shape-normalized KDE differences; common symmetric scale",
    outer = TRUE, font = 2, cex = 1.15, line = 1
  )
  mtext(
    sprintf("Common range: -%.4g to +%.4g", global_limit, global_limit),
    outer = TRUE, cex = 0.82, line = -0.2
  )
  mtext(
    "LA = green | BLAam = coral | BLAal = purple",
    side = 1, outer = TRUE, line = -0.2, cex = 0.82
  )
  message("Wrote ", path)
}

# ------------------------- individual PNG exports ----------------------------

safe_file_label <- function(x) {
  gsub("[^A-Za-z0-9._-]+", "_", x)
}

open_png <- function(path) {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  png(
    filename = path,
    width = PNG_WIDTH_PX,
    height = PNG_HEIGHT_PX,
    res = PNG_RESOLUTION_DPI,
    bg = "transparent"
  )
}

prepare_png_directory <- function(folder_name) {
  # Remove only PNGs previously generated inside this named output folder.
  # This prevents excluded groups (for example CRD) from remaining as stale
  # files after a new WT/VL-only run.
  directory <- file.path(OUTPUT_DIR, folder_name)
  dir.create(directory, recursive = TRUE, showWarnings = FALSE)
  old_pngs <- list.files(
    directory, pattern = "\\.png$", full.names = TRUE,
    recursive = FALSE, ignore.case = TRUE
  )
  if (length(old_pngs)) {
    removed <- file.remove(old_pngs)
    if (any(!removed)) {
      warning("Some old PNG files could not be removed from ", directory)
    }
  }
  directory
}

export_individual_scatter_pngs <- function(analyses, mappings) {
  directory <- prepare_png_directory("individual_animal_scatters")

  for (key in names(analyses)) {
    analysis <- analyses[[key]]
    mapping <- mappings[[key]]
    limit <- max(abs(analysis$template)) * 1.07

    for (record in analysis$records) {
      filename <- paste0(
        "Scatter_Bregma_", key, "_", safe_file_label(record$animal), ".png"
      )
      open_png(file.path(directory, filename))
      par(mar = c(0.8, 0.8, 3.0, 0.8))
      plot(
        NA, xlim = c(-limit, limit), ylim = c(-limit, limit),
        asp = 1, axes = FALSE, xlab = "", ylab = "",
        main = paste(record$animal, "|", record$genotype,
                     "| bregma", key, "| dorsal up")
      )
      draw_subregion_fills(mapping)
      draw_subregion_contours(mapping, line_width = 1.15)
      points(
        record$points_normalized,
        pch = 16, cex = INDIVIDUAL_DOT_CEX, col = "black"
      )
      draw_outline(analysis$template, line_width = 1.5)
      mtext(
        "LA = green | BLAam = coral | BLAal = purple",
        side = 1, line = -1.0, cex = 0.75
      )
      dev.off()
    }
  }
  message("Wrote individual animal PNGs to ", directory)
}

export_genotype_scatter_pngs <- function(analyses, mappings) {
  directory <- prepare_png_directory("genotype_scatters")

  for (key in names(analyses)) {
    analysis <- analyses[[key]]
    mapping <- mappings[[key]]
    limit <- max(abs(analysis$template)) * 1.07

    for (genotype in GENOTYPES) {
      filename <- paste0(
        "Scatter_Bregma_", key, "_", safe_file_label(genotype), ".png"
      )
      open_png(file.path(directory, filename))
      par(mar = c(0.8, 0.8, 3.0, 0.8))
      plot(
        NA, xlim = c(-limit, limit), ylim = c(-limit, limit),
        asp = 1, axes = FALSE, xlab = "", ylab = "",
        main = paste(genotype, "| bregma", key, "| dorsal up")
      )
      draw_subregion_fills(mapping)
      draw_subregion_contours(mapping, line_width = 1.15)
      for (record in analysis$records) {
        if (identical(record$genotype, genotype)) {
          points(
            record$points_normalized,
            pch = 16, cex = GENOTYPE_DOT_CEX, col = "black"
          )
        }
      }
      draw_outline(analysis$template, line_width = 1.5)
      mtext(
        "LA = green | BLAam = coral | BLAal = purple",
        side = 1, line = -1.0, cex = 0.75
      )
      dev.off()
    }
  }
  message("Wrote genotype scatter PNGs to ", directory)
}

export_genotype_kde_pngs <- function(analyses, kde, mappings) {
  directory <- prepare_png_directory("genotype_KDE")

  # The same limits are reused for every individual KDE image.
  global_max <- max(unlist(lapply(kde, function(z) {
    unlist(z$genotype_maps)
  })), na.rm = TRUE)
  colours <- colorRampPalette(
    c("#5C53A5", "#A059A0", "#CE6693", "#EB7F86",
      "#F8A07E", "#FAC484", "#F3E79B")
  )(256L)
  breaks <- seq(0, global_max, length.out = length(colours) + 1L)

  for (key in names(analyses)) {
    analysis <- analyses[[key]]
    mapping <- mappings[[key]]
    grid <- kde[[key]]$grid

    for (genotype in GENOTYPES) {
      filename <- paste0(
        "KDE_Bregma_", key, "_", safe_file_label(genotype), ".png"
      )
      map <- kde[[key]]$genotype_maps[[genotype]]
      map[!grid$mask] <- NA_real_

      open_png(file.path(directory, filename))
      par(mar = c(0.8, 0.8, 3.0, 0.8))
      image(
        grid$x, grid$y, map,
        col = colours, breaks = breaks, useRaster = TRUE,
        asp = 1, axes = FALSE, xlab = "", ylab = "",
        main = paste(genotype, "KDE | bregma", key, "| dorsal up")
      )
      clip_kde_to_outline(analysis$template)
      draw_subregion_contours(
        mapping, line_width = 1.5, colors = "black"
      )
      draw_outline(analysis$template, line_width = 1.8)
      mtext(
        sprintf(
          "Shared KDE scale: 0 to %.4g | sigma = %.2f",
          global_max, KDE_BANDWIDTH
        ),
        side = 1, line = -1.0, cex = 0.75
      )
      dev.off()
    }
  }
  message("Wrote genotype KDE PNGs to ", directory)
}

export_kde_difference_pngs <- function(analyses, kde, mappings) {
  contrasts <- paste(setdiff(GENOTYPES, "WT"), "- WT")
  if (!length(contrasts)) return(invisible(NULL))
  directory <- prepare_png_directory("KDE_differences")

  global_limit <- max(abs(unlist(lapply(kde, function(z) {
    unlist(z$difference_maps)
  }))), na.rm = TRUE)
  colours <- colorRampPalette(c("#2166AC", "white", "#B2182B"))(256L)
  breaks <- seq(-global_limit, global_limit, length.out = length(colours) + 1L)

  for (key in names(analyses)) {
    analysis <- analyses[[key]]
    mapping <- mappings[[key]]
    grid <- kde[[key]]$grid

    for (contrast in contrasts) {
      filename <- paste0(
        "KDE_Difference_Bregma_", key, "_",
        safe_file_label(contrast), ".png"
      )
      map <- kde[[key]]$difference_maps[[contrast]]
      map[!grid$mask] <- NA_real_

      open_png(file.path(directory, filename))
      par(mar = c(0.8, 0.8, 3.0, 0.8))
      image(
        grid$x, grid$y, map,
        col = colours, breaks = breaks, useRaster = TRUE,
        asp = 1, axes = FALSE, xlab = "", ylab = "",
        main = paste(contrast, "KDE | bregma", key, "| dorsal up")
      )
      clip_kde_to_outline(analysis$template)
      draw_subregion_contours(
        mapping, line_width = 1.5, colors = "black"
      )
      draw_outline(analysis$template, line_width = 1.8)
      mtext(
        sprintf("Shared difference scale: -%.4g to +%.4g",
                global_limit, global_limit),
        side = 1, line = -1.0, cex = 0.75
      )
      dev.off()
    }
  }
  message("Wrote KDE difference PNGs to ", directory)
}

# -------------------- text-free figure assembly exports ---------------------

figure_panel_limits <- function(template, padding = 0.025) {
  x_range <- range(template[, 1], finite = TRUE)
  y_range <- range(template[, 2], finite = TRUE)
  x_pad <- diff(x_range) * padding
  y_pad <- diff(y_range) * padding
  
  list(
    x = x_range + c(-x_pad, x_pad),
    y = y_range + c(-y_pad, y_pad)
  )
}

export_text_free_scatter_grid <- function(analyses, mappings) {
  path <- file.path(
    OUTPUT_DIR, "Figure_ready_scatter_grid_WT_VL_no_text.png"
  )
  column_widths <- c(1, 1, 1, 1.15, 1.2)
  png(
    filename = path,
    width = 600L * sum(column_widths),
    height = 900L * length(GENOTYPES),
    res = PNG_RESOLUTION_DPI,
    bg = "transparent"
  )
  
  old <- par(no.readonly = TRUE)
  on.exit({
    par(old)
    dev.off()
  }, add = TRUE)
  
  layout(
    matrix(
      seq_len(length(GENOTYPES) * length(BREGMAS)),
      nrow = length(GENOTYPES),
      byrow = TRUE
    ),
    widths = column_widths
  )
  
  par(
    mar = c(0, 0, 0, 0),
    oma = c(0, 0, 0, 0),
    xaxs = "i",
    yaxs = "i"
  )
  
  for (genotype in GENOTYPES) {
    for (key in names(analyses)) {
      analysis <- analyses[[key]]
      mapping <- mappings[[key]]
      limits <- figure_panel_limits(analysis$template)
     
      plot.new()
      plot.window(xlim = limits$x, ylim = limits$y, asp = 1)
      
      draw_subregion_fills(mapping)
      draw_subregion_contours(mapping, line_width = 1.15)
      
      for (record in analysis$records) {
        if (identical(record$genotype, genotype)) {
          points(
            record$points_normalized,
            pch = 16,
            cex = 0.55,
            col = "black"
          )
        }
      }
      
      draw_outline(analysis$template, line_width = 1.8)
    }
  }
  
  message("Wrote text-free scatter grid to ", path)
}

export_text_free_kde_grid <- function(analyses, kde, mappings) {
  path <- file.path(
    OUTPUT_DIR, "Figure_ready_KDE_grid_WT_VL_no_text.png"
  )
  
  global_max <- max(unlist(lapply(kde, function(z) {
    unlist(z$genotype_maps)
  })), na.rm = TRUE)
  
  colours <- colorRampPalette(
    c(
      "#5C53A5", "#A059A0", "#CE6693", "#EB7F86",
      "#F8A07E", "#FAC484", "#F3E79B"
    )
  )(256L)
  
  breaks <- seq(
    0, global_max,
    length.out = length(colours) + 1L
  )
  column_widths <- c(1, 1, 1, 1.15, 1.2)
  png(
    filename = path,
    width = 600L * sum(column_widths),
    height = 900L * length(GENOTYPES),
    res = PNG_RESOLUTION_DPI,
    bg = "transparent"
  )
  
  old <- par(no.readonly = TRUE)
  on.exit({
    par(old)
    dev.off()
  }, add = TRUE)
  
  layout(
    matrix(
      seq_len(length(GENOTYPES) * length(BREGMAS)),
      nrow = length(GENOTYPES),
      byrow = TRUE
    ),
    widths = column_widths
  )
  
  par(
    mar = c(0, 0, 0, 0),
    oma = c(0, 0, 0, 0),
    xaxs = "i",
    yaxs = "i"
  )
  
  for (genotype in GENOTYPES) {
    for (key in names(analyses)) {
      analysis <- analyses[[key]]
      mapping <- mappings[[key]]
      grid <- kde[[key]]$grid
      map <- kde[[key]]$genotype_maps[[genotype]]
      map[!grid$mask] <- NA_real_
      
      limits <- figure_panel_limits(analysis$template)
      
      image(
        grid$x, grid$y, map,
        col = colours,
        breaks = breaks,
        useRaster = TRUE,
        xlim = limits$x,
        ylim = limits$y,
        asp = 1,
        axes = FALSE,
        xlab = "",
        ylab = ""
      )
      
      draw_subregion_contours(
        mapping,
        line_width = 2.5,
        colors = "black"
      )
      
      draw_outline(
        analysis$template,
        line_width = 3.0
      )
    }
  }
  
  message("Wrote text-free KDE grid to ", path)
}
# ------------------------------------ run -------------------------------------

if (!dir.exists(INPUT_DIR)) {
  stop("Initial BLA input directory not found: ", INPUT_DIR)
}
if (!"WT" %in% GENOTYPES) {
  stop("GENOTYPES must include WT because difference maps use WT as reference")
}

records <- load_records()
# Exclude groups not listed in GENOTYPES before constructing the median
# templates. Thus, choosing c("WT", "VL") removes CRD from the normalization
# reference as well as from every plot and KDE average.
records <- records[vapply(records, function(record) {
  record$genotype %in% GENOTYPES
}, logical(1))]
analyses <- setNames(
  lapply(BREGMAS, function(bregma) normalize_bregma(records, bregma)),
  sprintf("%.2f", BREGMAS)
)

reference_rois <- load_reference_rois(ROI_ZIP)
mappings <- setNames(
  lapply(names(analyses), function(key) {
    build_subregion_mapping(analyses[[key]], reference_rois)
  }),
  names(analyses)
)

export_subregion_mapping_qc(analyses, mappings)
export_coordinates_and_qc(analyses, mappings)
kde <- build_kde(analyses)

plot_individual_scatters(analyses, mappings)
plot_genotype_scatters(analyses, mappings)
plot_genotype_kde(analyses, kde, mappings)
plot_kde_differences(analyses, kde, mappings)

export_individual_scatter_pngs(analyses, mappings)
export_genotype_scatter_pngs(analyses, mappings)
export_genotype_kde_pngs(analyses, kde, mappings)
export_kde_difference_pngs(analyses, kde, mappings)
export_text_free_scatter_grid(analyses, mappings)
export_text_free_kde_grid(analyses, kde, mappings)
message("Complete: ", normalizePath(OUTPUT_DIR))

