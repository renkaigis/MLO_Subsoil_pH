# Focal covariates (Table 1) and signed MOSI at the soil profiles (Figure 7)

# 1. Match the covariates in Table 1 to the CSV and shapefile fields.
predictor_dictionary <- function() {
  data.frame(
    variable = c("Terrain_Ruggedness_Index", "AACN", "Landsat_Band1", "Elevation",
                 "Hillshading", "Light_insolation", "Mid_Slope_Positon", "MRVBF", "NDVI", "TWI", "Slope"),
    dbf_field = c("TRI", "AACN", "LS_Band1", "Elevation", "Hillshade", "LightIns", "MidSlope",
                  "MRVBF", "NDVI", "TWI", "Slope"),
    label = c("Terrain ruggedness", "AACN", "Landsat band 1", "Elevation", "Hillshading",
              "Insolation", "Mid-slope position", "MRVBF", "NDVI", "TWI", "Slope"),
    meaning = c("Local variation in relief", "Altitude above channel network base level",
                "Landsat 7 ETM+ blue band (0.45–0.52 µm)", "Elevation above sea level",
                "Modelled terrain shading", "Potential annual solar radiation", "Relative slope position",
                "Multiresolution valley-bottom flatness", "Normalised difference vegetation index",
                "Topographic wetness index", "Slope angle"),
    unit_or_scale = c("Source scale", "Source scale", "Image values", "m", "Source scale",
                      "Source scale", "Index", "Index", "Supplied index", "Index", "Degrees")
  )
}

# 2. Match the 506 profiles to the 25 m grid.
read_ph_data <- function(root = ".") {
  input <- file.path(root, "raw data")
  sites <- data.table::fread(file.path(input, "HunterValley_pH_all11.csv"), data.table = FALSE)
  cells <- data.table::fread(file.path(input, "HunterValley_grid_covariates_25m.csv"), data.table = FALSE)
  dictionary <- predictor_dictionary()
  vars <- dictionary$variable
  stopifnot(nrow(sites) == 506L, nrow(cells) == 33252L,
            !anyDuplicated(sites$ID), !anyDuplicated(cells$grid_id),
            all(is.finite(as.matrix(sites[c("X", "Y", "pH60_100cm", vars)]))),
            all(is.finite(as.matrix(cells[c("X", "Y", vars)]))))

  # Check the cell centres and covariate values against the grid polygons.
  polygons <- sf::st_read(file.path(root, "Shapefiles", "HunterValley_grid_25m.shp"), quiet = TRUE)
  stopifnot(sf::st_crs(polygons)$epsg == 32756L, nrow(polygons) == nrow(cells),
            setequal(polygons$grid_id, cells$grid_id), all(dictionary$dbf_field %in% names(polygons)))
  polygons <- polygons[match(cells$grid_id, polygons$grid_id), ]
  centres <- sf::st_coordinates(sf::st_centroid(sf::st_geometry(polygons)))
  attributes_grid <- sf::st_drop_geometry(polygons)[dictionary$dbf_field]
  stopifnot(max(abs(centres - as.matrix(cells[c("X", "Y")]))) < 1e-6,
            max(abs(as.matrix(attributes_grid) - as.matrix(cells[vars]))) < 1e-6,
            max(abs(as.numeric(sf::st_area(polygons)) - 625)) < 1e-6)
  bounds <- sf::st_bbox(polygons)
  ncol_grid <- as.integer(round((bounds[["xmax"]] - bounds[["xmin"]]) / 25))
  stopifnot(ncol_grid == 210L, all(cells$grid_id == (cells$row - 1L) * ncol_grid + cells$col))

  # Assign boundary profiles to the northern or eastern cell.
  col <- as.integer(floor((sites$X - bounds[["xmin"]]) / 25 + 1e-8) + 1L)
  row <- as.integer(ceiling((bounds[["ymax"]] - sites$Y) / 25 - 1e-8))
  grid_ids <- (row - 1L) * ncol_grid + col
  assigned <- match(grid_ids, cells$grid_id)
  stopifnot(!anyNA(assigned), length(unique(grid_ids)) == 488L,
            max(abs(as.matrix(sites[vars]) - as.matrix(cells[assigned, vars]))) < 1e-4)

  # Retain the original profile coordinates and focal values for modelling.
  lonlat <- function(d) {
    sf::st_coordinates(sf::st_transform(sf::st_as_sf(d, coords = c("X", "Y"), crs = 32756), 4326))
  }
  site_ll <- lonlat(sites)
  cell_ll <- lonlat(cells)
  points <- data.frame(ID = sites$ID, grid_id = grid_ids, x = sites$X, y = sites$Y,
                       lon = site_ll[, 1], lat = site_ll[, 2], response = sites$pH60_100cm,
                       pH60_100cm = sites$pH60_100cm, sites[vars], check.names = FALSE)
  grids <- data.frame(grid_id = cells$grid_id, row = cells$row, col = cells$col, x = cells$X,
                      y = cells$Y, lon = cell_ll[, 1], lat = cell_ll[, 2], cells[vars], check.names = FALSE)
  list(points = points, grids = grids, variables = vars)
}

# 3. Calculate positive and negative MOSI from environmental grids alone (Figure 7).
mosi_columns <- function(variables, radii) {
  unlist(lapply(variables, function(v) {
    c(paste0(v, ".p_b", radii, "m"), paste0(v, ".n_b", radii, "m"))
  }), use.names = FALSE)
}

mosi_native <- new.env(parent = baseenv())
compute_mosi <- function(root, data, radii, target = c("points", "grid")) {
  target <- match.arg(target)
  stopifnot(is.numeric(radii), length(radii) > 0, all(is.finite(radii)),
            all(radii > 0), !is.unsorted(radii, strictly = TRUE))
  if (!exists("mosi_indexed_cpp", envir = mosi_native, inherits = FALSE)) {
    Rcpp::sourceCpp(file.path(root, "mosi.cpp"), env = mosi_native)
  }
  grid_xy <- as.matrix(data$grids[c("x", "y")])
  target_xy <- if (target == "grid") grid_xy else as.matrix(data$points[c("x", "y")])
  values <- as.matrix(data$grids[data$variables])
  index <- mosi_native$mosi_indexed_cpp(target_xy, grid_xy, values, radii)
  colnames(index) <- mosi_columns(data$variables, radii)
  stopifnot(all(is.finite(index)))
  as.data.frame(index, check.names = FALSE)
}

# 4. Form matched validation folds for model fitting (Figure 5 and Tables 2–5).
make_ph_folds <- function(points) {
  # Stratify individual profiles by pH or assign whole cells to folds.
  random_labels <- function(response, k, seed) {
    set.seed(seed)
    split <- caret::createFolds(response, k = k, returnTrain = FALSE)
    labels <- integer(length(response))
    for (j in seq_along(split)) labels[split[[j]]] <- j
    labels
  }
  grouped_labels <- function(cell, k, seed) {
    set.seed(seed)
    shuffled <- sample(unique(cell))
    rep(seq_len(k), length.out = length(shuffled))[match(cell, shuffled)]
  }
  # Cluster the mean profile coordinates of the 488 occupied cells into five blocks.
  centroids <- aggregate(points[c("x", "y")], list(grid_id = points$grid_id), mean)
  set.seed(123)
  spatial <- kmeans(as.matrix(centroids[c("x", "y")]), 5, nstart = 100)$cluster
  design <- list(random_5fold_nested = random_labels(points$response, 5, 123),
                 grouped_5fold_nested = grouped_labels(points$grid_id, 5, 123),
                 spatial_5block_nested = spatial[match(points$grid_id, centroids$grid_id)])
  metadata <- points[c("ID", "grid_id", "x", "y", "response")]
  outer <- inner <- list()
  # For spatial validation, the four remaining blocks serve as the inner folds.
  for (scheme in names(design)) {
    labels <- design[[scheme]]
    outer[[scheme]] <- data.frame(scheme = scheme, metadata, outer_fold = labels)
    for (j in 1:5) {
      training <- labels != j
      inner_labels <- switch(scheme,
        random_5fold_nested = random_labels(points$response[training], 4, 123 + j),
        grouped_5fold_nested = grouped_labels(points$grid_id[training], 4, 123 + j),
        spatial_5block_nested = labels[training])
      inner[[paste(scheme, j)]] <- data.frame(scheme = scheme, outer_fold = j,
        points[training, c("ID", "grid_id")], inner_fold = inner_labels)
    }
  }
  ten <- data.frame(metadata, fold = sprintf("Fold%02d", random_labels(points$response, 10, 123)))
  list(outer = do.call(rbind, outer), inner = do.call(rbind, inner), ten = ten)
}

# 5. Export the profile ranges and the 154 reference descriptors.
if (sys.nframe() == 0L) {
  arg <- grep("^--file=", commandArgs(FALSE), value = TRUE)
  root <- dirname(normalizePath(gsub("~+~", " ", sub("^--file=", "", arg[1L]), fixed = TRUE)))
  data <- read_ph_data(root)
  out <- file.path(root, "tables")
  dir.create(out, showWarnings = FALSE)
  dir.create(file.path(root, "results"), showWarnings = FALSE)

  # Table 1. Ranges of the eleven focal covariates at the sampled profiles.
  dictionary <- predictor_dictionary()
  dictionary$sample_min <- vapply(data$points[data$variables], min, numeric(1))
  dictionary$sample_max <- vapply(data$points[data$variables], max, numeric(1))
  data.table::fwrite(dictionary, file.path(out, "Table_1_data_and_predictors.csv"))

  # Figure 7. Panels (a–c) use elevation, TWI and NDVI at radii of 100–700 m.
  mosi <- compute_mosi(root, data, 100 * (1:7), "points")
  data.table::fwrite(cbind(data$points[c("ID", "grid_id", "x", "y")], mosi),
                     file.path(root, "results", "mosi_points_100m.csv"))
  message("Wrote Table 1 and the 154 MOSI descriptors at all 506 sampling locations.")
}
