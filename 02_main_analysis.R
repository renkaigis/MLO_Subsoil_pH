# Model comparison, spatial selection and mapping (Tables 2 and 5).

suppressPackageStartupMessages(library(data.table))

# 1. Pool the five outer folds for each model and validation design (Table 2 and Figure 8).
score_validation <- function(predictions) {
  schemes <- c("random_5fold_nested", "grouped_5fold_nested", "spatial_5block_nested")
  fixed <- predictions[scheme %in% schemes & step_m %in% c(0L, 100L)]
  # Each protocol uses the same held-out observation and assigned fold for both inputs.
  sites <- unique(fixed[, .(scheme, ID, obs, fold)])
  stopifnot(!anyDuplicated(sites[, .(scheme, ID)]), nrow(sites) == 3L * 506L,
            !anyDuplicated(fixed[, .(scheme, candidate_id, ID)]), all(is.finite(fixed$pred)),
            all(sites$fold %in% 1:5), uniqueN(sites[, .(ID, obs)]) == 506L,
            all(sites[, uniqueN(fold), by = scheme]$V1 == 5L))
  # Use the training mean of each outer fold as the reference prediction.
  training_reference <- sites[, {
    training_means <- vapply(1:5, function(k) mean(obs[fold != k]), numeric(1))
    list(training_mean_RMSE = sqrt(mean((obs - training_means[fold])^2)))
  }, by = scheme]
  m <- fixed[, {
    error <- pred - obs
    list(n = .N, R2_predictive = 1 - sum(error^2) / sum((obs - mean(obs))^2),
         RMSE = sqrt(mean(error^2)), MAE = mean(abs(error)), bias = mean(error),
         abs_bias = abs(mean(error)))
  }, by = .(scheme, family, input, stage)]
  stopifnot(nrow(m) == 72L, all(m$n == 506L))
  initial <- m[stage == "Initial", .(scheme, family, input, initial_RMSE = RMSE,
                  initial_MAE = MAE, initial_R2_predictive = R2_predictive, initial_abs_bias = abs_bias)]
  revised <- m[stage == "Revised", !"stage"]
  revised <- merge(merge(revised, initial, by = c("scheme", "family", "input")),
                   training_reference, by = "scheme")
  revised[, `:=`(fold = 0L, skill_vs_train_mean = 1 - (RMSE / training_mean_RMSE)^2)]
  setcolorder(revised, c("scheme", "family", "input", "fold", "n", "R2_predictive",
    "RMSE", "MAE", "bias", "abs_bias", "training_mean_RMSE", "skill_vs_train_mean",
    "initial_RMSE", "initial_MAE", "initial_R2_predictive", "initial_abs_bias"))
  revised[order(match(family, c("RF", "Cubist", "XGBoost", "GBM", "KNN", "ENR")),
                match(input, c("raw", "MLO")), match(scheme, schemes))]
}

# 2. Rank the 33 candidates by their mean RMSE across the five spatial blocks (Table 5).
select_spatial_model <- function(tuning, grid, root) {
  ranked <- tuning[scheme == "deployment_spatial" & fold == 0L][order(inner_RMSE_mean, candidate_id)]
  stopifnot(nrow(ranked) == 33L, all(is.finite(ranked$inner_RMSE_mean)), !anyDuplicated(ranked$candidate_id),
            nrow(grid) == 33252L, !anyDuplicated(grid$grid_id),
            all(ranked$candidate_id %in% names(grid)),
            all(is.finite(as.matrix(grid[, ranked$candidate_id, with = FALSE]))))
  # Report the pH range of the better fit within each model pair.
  initial <- ranked[stage == "Initial", .SD[1], by = .(family, input)]
  revised <- ranked[stage == "Revised", .(family, input, revised_score = inner_RMSE_mean)]
  chosen <- ranked[, .SD[1], by = .(family, input)]
  chosen[, `:=`(map_min = vapply(candidate_id, function(s) min(grid[[s]]), numeric(1)),
               map_max = vapply(candidate_id, function(s) max(grid[[s]]), numeric(1)))]
  table <- merge(initial[, .(family, input, best_initial_id = candidate_id, initial_step_m = step_m,
                             best_initial_score = inner_RMSE_mean)], revised, by = c("family", "input"))
  table <- merge(table, chosen[, .(family, input, chosen_stage = stage, chosen_id = candidate_id, map_min, map_max)],
                 by = c("family", "input"))
  table <- table[order(match(family, c("RF", "Cubist", "XGBoost", "GBM", "KNN", "ENR")),
                       match(input, c("raw", "MLO")))]
  stopifnot(nrow(table) == 12L)
  fwrite(table, file.path(root, "tables", "Table_5_deployment_candidates.csv"))

  # Figure 12c. Export the selected pH surface and verify all 33,252 cell values.
  winner <- ranked$candidate_id[1]
  xyz <- grid[, .(x, y, predicted_pH = get(winner))]
  raster <- terra::rast(as.data.frame(xyz), type = "xyz", crs = "EPSG:32756")
  names(raster) <- "subsoil_pH_60_100cm"
  path <- file.path(root, "results", "selected_pH_25m.tif")
  terra::writeRaster(raster, path, datatype = "FLT4S", gdal = "COMPRESS=LZW", overwrite = TRUE)
  written <- terra::rast(path)
  stopifnot(all(abs(terra::res(written) - 25) < 1e-8),
            max(abs(terra::extract(written, as.data.frame(xyz[, .(x, y)]))[[2]] -
                    xyz$predicted_pH)) < 1e-6)
  message("Selected ", winner, ", mean spatial fold RMSE = ",
          format(ranked$inner_RMSE_mean[1], digits = 7), ", ", nrow(grid), " grid cells.")
}

# 3. Use the same profiles and cells for each paired comparison (Figure 5).
validation_split <- function(folds, sites, scheme, k) {
  if (scheme == "internal_10fold") {
    ids <- seq_len(nrow(sites))
    return(list(train = ids, test = ids, labels = folds$ten$fold[match(sites$ID, folds$ten$ID)]))
  }
  outer <- folds$outer[folds$outer$scheme == scheme, ]
  labels <- outer$outer_fold[match(sites$ID, outer$ID)]
  stopifnot(!anyNA(labels))
  if (k == 0L) return(list(train = seq_len(nrow(sites)), test = integer(), labels = labels))
  tr <- which(labels != k)
  inner <- folds$inner[folds$inner$scheme == scheme & folds$inner$outer_fold == k, ]
  inner_labels <- inner$inner_fold[match(sites$ID[tr], inner$ID)]
  stopifnot(!anyNA(inner_labels))
  list(train = tr, test = which(labels == k), labels = inner_labels)
}

# Compare KNN and ENR in five bands along each coordinate axis.
add_oriented_bands <- function(folds, sites) {
  centres <- aggregate(cbind(x, y) ~ grid_id, sites, mean)
  for (axis in c("x", "y")) {
    other <- if (axis == "x") "y" else "x"
    ix <- order(centres[[axis]], centres[[other]], centres$grid_id)
    label <- integer(nrow(centres))
    label[ix] <- floor((seq_along(ix) - 1) * 5 / length(ix)) + 1L
    out <- data.frame(scheme = paste0("bands_", axis),
                      sites[c("ID", "grid_id", "x", "y", "response")],
                      outer_fold = label[match(sites$grid_id, centres$grid_id)])
    folds$outer <- rbind(folds$outer, out)
    for (k in 1:5) {
      z <- out[out$outer_fold != k, ]
      folds$inner <- rbind(folds$inner,
        data.frame(scheme = z$scheme, outer_fold = k, ID = z$ID, grid_id = z$grid_id,
                   inner_fold = match(z$outer_fold, setdiff(1:5, k))))
    }
  }
  folds
}

# 4. Tune the initial models on the inner folds.
fit_initial <- function(family, x, y, split, k, scheme, grid = NULL) {
  methods <- c(RF = "rf", Cubist = "cubist", XGBoost = "xgbTree", GBM = "gbm", KNN = "knn", ENR = "glmnet")
  labels <- sort(unique(split$labels))
  index <- lapply(labels, function(i) which(split$labels != i))
  names(index) <- if (scheme == "internal_10fold") labels else paste0("Fold", seq_along(index))
  set.seed(123L + k)
  tr <- split$train
  args <- list(x = x[tr, , drop = FALSE], y = y[tr], method = unname(methods[family]), metric = "RMSE", tuneLength = 3L,
               trControl = caret::trainControl(method = "cv", number = length(index), index = index,
                                              savePredictions = "final", allowParallel = FALSE))
  if (family == "RF") args$ntree <- 500L
  if (family == "GBM") args$verbose <- FALSE
  if (family == "XGBoost") { args$verbosity <- 0; args$nthread <- 1 }
  fit <- do.call(caret::train, args)
  oof <- fit$pred
  for (v in names(fit$bestTune)) oof <- oof[oof[[v]] == fit$bestTune[[v]], ]
  oof <- oof[order(oof$rowIndex), ]
  stopifnot(identical(as.integer(oof$rowIndex), seq_along(tr)))
  err <- mean(sqrt(tapply((oof$pred - oof$obs)^2, oof$Resample, mean)))
  if (scheme == "internal_10fold") predicted <- oof$pred
  else if (k == 0L) predicted <- predict(fit, grid)
  else predicted <- predict(fit, x[split$test, , drop = FALSE])
  list(predicted = as.numeric(predicted), score = err,
       parameters = paste(names(fit$bestTune), unlist(fit$bestTune), sep = "=", collapse = "; "))
}

# 5. Fit the three revised configurations of each tree method.
tree_settings <- list(
  RF = data.frame(mtry = c("q", "q", "u"), nodes = c(5, 15, 10), depth = c(0, 8, 8)),
  Cubist = data.frame(committees = c(1, 3, 5), rules = c(10, 15, 25), neighbours = c(0, 5, 5)),
  XGBoost = data.frame(rounds = c(180, 220, 160), depth = 1:3, eta = c(.04, .03, .03),
                       child = c(8, 10, 18), L2 = c(2, 5, 8)),
  GBM = data.frame(trees = c(200, 300, 200), depth = 1:3, rate = c(.04, .03, .03),
                   nodes = c(15, 15, 25))
)

tree_prediction <- function(family, train, y, test, profile, seed) {
  set.seed(seed)
  h <- tree_settings[[family]][profile, ]
  p <- ncol(train)
  if (family == "RF") {
    fit <- ranger::ranger(x = train, y = y, num.trees = 250,
      mtry = if (h$mtry == "q") ceiling(sqrt(p)) else ceiling(p / 3),
      min.node.size = h$nodes, max.depth = h$depth,
      seed = seed, num.threads = 1, oob.error = FALSE, write.forest = TRUE)
    return(predict(fit, test, num.threads = 1)$predictions)
  }
  if (family == "Cubist") {
    fit <- Cubist::cubist(x = train, y = y, committees = h$committees,
                          control = Cubist::cubistControl(rules = h$rules, seed = seed %% 4096))
    return(as.numeric(predict(fit, test, neighbors = h$neighbours)))
  }
  if (family == "GBM") {
    trees <- h$trees
    fit <- gbm::gbm.fit(x = train, y = y, distribution = "gaussian", n.trees = trees,
      interaction.depth = h$depth, shrinkage = h$rate,
      n.minobsinnode = h$nodes, bag.fraction = .8, keep.data = FALSE, verbose = FALSE)
    return(as.numeric(predict(fit, test, n.trees = trees, type = "response")))
  }
  fit <- xgboost::xgb.train(data = xgboost::xgb.DMatrix(as.matrix(train), label = y, nthread = 1L),
    params = list(objective = "reg:squarederror", tree_method = "hist", max_bin = 128,
      max_depth = h$depth, eta = h$eta, min_child_weight = h$child,
      lambda = h$L2, colsample_bytree = .8, subsample = .8, seed = seed, nthread = 1),
    nrounds = h$rounds, verbose = 0)
  as.numeric(predict(fit, xgboost::xgb.DMatrix(as.matrix(test), nthread = 1L)))
}

# 6. Standardise from the training subset and weight the fourteen MOSI terms per covariate.
regularized_grid <- function(family) {
  if (family == "ENR") {
    cfg <- data.frame(alpha = rep(c(0, .1, .5, 1), each = 9),
                      lambda = rep(c(3.2, 1.6, .8, .4, .2, .1, .05, .025, .01), 4))
    cfg$label <- sprintf("alpha=%g,lambda=%g", cfg$alpha, cfg$lambda)
  } else {
    cfg <- data.frame(weight = rep(c("uniform", "inverse"), each = 8),
                      k = rep(c(101, 65, 41, 25, 15, 9, 5, 3), 2))
    cfg$label <- sprintf("k=%d,weight=%s", cfg$k, cfg$weight)
  }
  cfg
}

regularized_predictions <- function(family, train, y, test, cfg) {
  train <- as.matrix(train); test <- as.matrix(test)
  mu <- colMeans(train)
  z <- sweep(train, 2, mu)
  sigma <- sqrt(colSums(z^2) / (nrow(z) - 1L))
  flat <- which(sigma == 0)
  sigma[flat] <- 1
  z <- sweep(z, 2, sigma, "/")
  query <- sweep(sweep(test, 2, mu), 2, sigma, "/")
  if (length(flat)) { z[, flat] <- 0; query[, flat] <- 0 }
  pf <- c(rep(1, 11), rep(sqrt(14), ncol(z) - 11L))
  if (family == "ENR") {
    # glmnet rescales penalty.factor to mean one; compensate on the common lambda scale.
    path <- c(3.2, 1.6, .8, .4, .2, .1, .05, .025, .01) * mean(pf)
    return(do.call(cbind, lapply(unique(cfg$alpha), function(a) {
      fit <- glmnet::glmnet(z, y, family = "gaussian", standardize = FALSE, intercept = TRUE,
                            alpha = a, lambda = path, penalty.factor = pf, thresh = 1e-9, maxit = 500000)
      stopifnot(fit$jerr == 0L, length(fit$lambda) == length(path))
      as.matrix(predict(fit, newx = query, s = cfg$lambda[cfg$alpha == a] * mean(pf)))
    })))
  }
  z <- sweep(z, 2, 1 / pf, "*")
  query <- sweep(query, 2, 1 / pf, "*")
  nz <- rowSums(z * z)
  result <- matrix(NA_real_, nrow(query), nrow(cfg))
  for (first in seq(1L, nrow(query), by = 500L)) {
    rows <- first:min(first + 499L, nrow(query))
    q <- query[rows, , drop = FALSE]
    nq <- rowSums(q * q)
    squared <- outer(nq, nz, "+") - 2 * tcrossprod(q, z)
    for (j in seq_along(rows)) {
      d <- squared[j, ]
      near <- which(d <= 1e-10 * pmax(1, nq[j] + nz))
      if (length(near)) d[near] <- rowSums(sweep(z[near, , drop = FALSE], 2, q[j, ])^2)
      exact <- which(d == 0)
      if (length(exact)) result[rows[j], ] <- mean(y[exact])
      else {
        neighbours <- order(d, method = "radix")[seq_len(max(cfg$k))]
        weights <- 1 / sqrt(d[neighbours])
        ordinary <- cumsum(y[neighbours]) / seq_along(neighbours)
        weighted <- cumsum(y[neighbours] * weights) / cumsum(weights)
        result[rows[j], ] <- ifelse(cfg$weight == "uniform", ordinary[cfg$k], weighted[cfg$k])
      }
    }
  }
  result
}

# 7. Select the lowest mean inner-fold RMSE and predict the withheld profiles or grid.
fit_revised <- function(family, x, y, split, k, scheme_number, grid = NULL) {
  tr <- split$train
  groups <- sort(unique(split$labels))
  is_tree <- !family %in% c("ENR", "KNN")
  cfg <- if (is_tree) data.frame(label = LETTERS[1:3]) else regularized_grid(family)
  errors <- matrix(NA_real_, length(groups), nrow(cfg))
  seed <- 10000L * scheme_number + 100L * k
  if (is_tree) {
    # Keep the same order of configurations and folds for the two predictor sets.
    for (h in 1:3) for (i in seq_along(groups)) {
      j <- groups[i]
      a <- tr[split$labels != j]; b <- tr[split$labels == j]
      predicted <- tree_prediction(family, x[a, , drop = FALSE], y[a],
                                   x[b, , drop = FALSE], h, seed + j)
      errors[i, h] <- sqrt(mean((predicted - y[b])^2))
    }
  } else {
    for (i in seq_along(groups)) {
      j <- groups[i]
      a <- tr[split$labels != j]; b <- tr[split$labels == j]
      predicted <- regularized_predictions(family, x[a, , drop = FALSE], y[a], x[b, , drop = FALSE], cfg)
      errors[i, ] <- sqrt(colMeans((predicted - y[b])^2))
    }
  }
  means <- colMeans(errors)
  chosen <- if (is_tree) which.min(means) else which(means <= min(means) + 1e-12)[1]
  test <- if (k == 0L) grid else x[split$test, , drop = FALSE]
  if (is_tree) predicted <- tree_prediction(family, x[tr, , drop = FALSE], y[tr], test, chosen, seed + 99L)
  else predicted <- regularized_predictions(family, x[tr, , drop = FALSE], y[tr], test, cfg[chosen, , drop = FALSE])
  list(predicted = as.numeric(predicted), score = means[chosen], parameters = cfg$label[chosen])
}

# Keep the precision of the tabulated covariates used for fitting.
export_precision <- function(data) {
  tmp <- tempfile(fileext = ".csv")
  on.exit(unlink(tmp), add = TRUE)
  write.csv(data, tmp, row.names = FALSE)
  data.table::fread(tmp, data.table = FALSE)
}

# 8. Fit one candidate on all relevant splits, then predict the full grid.
fit_candidate <- function(family, stage, step, x, gx, sites, folds, jobs = NULL) {
  y <- sites$response
  id <- paste0(if (stage == "Initial") "" else "revised.", family,
               if (step == 0L) ".raw" else paste0(".MLO", step, "m"))
  input <- if (step == 0L) "raw" else "MLO"
  protocols <- c("random_5fold_nested", "grouped_5fold_nested", "spatial_5block_nested")
  schemes <- if (step %in% c(0, 100)) protocols else protocols[2:3]
  if (stage == "Initial" && family %in% c("RF", "Cubist") && step %in% c(0, 100)) {
    schemes <- c("internal_10fold", schemes)
  }
  if (stage == "Revised" && family %in% c("ENR", "KNN")) schemes <- c(schemes, "bands_x", "bands_y")
  if (stage == "Revised" && family == "ENR") {
    glmnet::glmnet.control(fdev = 0, devmax = 1)
    on.exit(glmnet::glmnet.control(factory = TRUE))
  }
  if (is.null(jobs)) {
    jobs <- do.call(rbind, lapply(c(schemes, "deployment_spatial"), function(scheme) {
      k <- if (scheme %in% c("internal_10fold", "deployment_spatial")) 0L else 1:5
      data.frame(scheme = scheme, fold = k)
    }))
  }
  predictions <- scores <- list()
  map <- NULL
  for (i in seq_len(nrow(jobs))) {
    scheme <- jobs$scheme[i]
    k <- jobs$fold[i]
    deployment <- scheme == "deployment_spatial"
    validation <- if (deployment) protocols[3] else scheme
    si <- match(validation, c(protocols, "bands_x", "bands_y"))
    message(id, " | ", scheme, " | ", k)
    split <- validation_split(folds, sites, validation, k)
    fit <- if (stage == "Initial") {
      fit_initial(family, x, y, split, k, validation, gx)
    } else fit_revised(family, x, y, split, k, si, gx)
    stopifnot(all(is.finite(fit$predicted)), is.finite(fit$score))
    tag <- paste(scheme, k)
    scores[[tag]] <- data.frame(scheme = scheme, fold = k, candidate_id = id, stage = stage,
      family = family, input = input, step_m = step, inner_RMSE_mean = fit$score, parameters = fit$parameters)
    if (deployment) {
      stopifnot(length(fit$predicted) == nrow(gx))
      map <- fit$predicted
    } else {
      test <- split$test
      f <- if (scheme == "internal_10fold") as.integer(sub("Fold", "", split$labels)) else k
      predictions[[tag]] <- data.frame(scheme = scheme, fold = f, ID = sites$ID[test],
        grid_id = sites$grid_id[test], obs = y[test], pred = fit$predicted, candidate_id = id,
        stage = stage, family = family, input = input, step_m = step)
    }
  }
  list(id = id, heldout = rbindlist(predictions), tuning = rbindlist(scores), map = map)
}

# Fit each Cubist candidate in a fresh session so earlier models cannot affect neighbour ties.
cubist_session <- function(root, inputs) {
  data <- tempfile(fileext = ".rds")
  run <- tempfile(fileext = ".R")
  on.exit(unlink(c(data, run)))
  saveRDS(inputs, data, compress = FALSE)
  writeLines(c("args <- commandArgs(TRUE)", "source(args[1])",
               "fit <- do.call(fit_candidate, readRDS(args[2]))",
               "saveRDS(fit, args[2])"), run)
  status <- system2(file.path(R.home("bin"), "Rscript"),
                    c("--vanilla", shQuote(c(run, file.path(root, "02_main_analysis.R"), data))))
  if (status != 0L) stop("Cubist fitting failed.")
  readRDS(data)
}

# In the initial comparison, each grouped fold preceded the matching spatial block.
# The sample-random comparison and full-grid fit were separate analyses.
fit_cubist <- function(root, inputs) {
  if (inputs$stage == "Revised" || inputs$step == 50L) return(cubist_session(root, inputs))
  paired <- data.frame(scheme = rep(c("grouped_5fold_nested", "spatial_5block_nested"), 5),
                       fold = rep(1:5, each = 2))
  random <- data.frame(scheme = c("internal_10fold", rep("random_5fold_nested", 5)), fold = 0:5)
  spatial_map <- data.frame(scheme = "deployment_spatial", fold = 0L)
  fits <- lapply(list(paired, random, spatial_map), function(jobs) {
    cubist_session(root, c(inputs, list(jobs = jobs)))
  })
  list(id = fits[[1]]$id, heldout = rbindlist(lapply(fits, "[[", "heldout")),
       tuning = rbindlist(lapply(fits, "[[", "tuning")), map = fits[[3]]$map)
}

# 9. Compare 21 initial and 12 revised candidates (Tables 2–5 and Figures 8–12).
refit_candidates <- function(root) {
  study <- read_ph_data(root)
  sites <- export_precision(study$points)
  grid <- export_precision(study$grids)
  vars <- study$variables
  folds <- add_oriented_bands(make_ph_folds(study$points), study$points)
  steps <- c(50, 100, 150, 250, 500)
  radii <- sort(unique(as.vector(outer(steps, 1:7))))
  # Each increment defines seven cumulative radii.
  point_mosi <- compute_mosi(root, study, radii, "points")
  grid_mosi <- compute_mosi(root, study, radii, "grid")
  revised_mosi <- export_precision(point_mosi[mosi_columns(vars, 100 * (1:7))])
  families <- c("RF", "Cubist", "XGBoost", "GBM", "KNN", "ENR")
  initial <- expand.grid(family = families, step_m = c(0L, 50L, 100L), stringsAsFactors = FALSE)
  initial <- rbind(initial, data.frame(family = "RF", step_m = steps[3:5]))
  revised <- expand.grid(family = families, step_m = c(0L, 100L), stringsAsFactors = FALSE)
  candidates <- rbind(transform(initial, stage = "Initial"), transform(revised, stage = "Revised"))
  fit_one <- function(i) {
    family <- candidates$family[i]
    step <- candidates$step_m[i]
    stage <- candidates$stage[i]
    x <- sites[vars]
    gx <- grid[vars]
    if (step > 0) {
      channels <- mosi_columns(vars, step * (1:7))
      source_mosi <- if (stage == "Revised") revised_mosi else point_mosi
      x <- cbind(x, source_mosi[channels])
      gx <- cbind(gx, grid_mosi[channels])
    }
    stopifnot(identical(names(x), names(gx)))
    inputs <- list(family = family, stage = stage, step = step, x = x, gx = gx,
                   sites = sites, folds = folds)
    if (family == "Cubist") return(fit_cubist(root, inputs))
    do.call(fit_candidate, inputs)
  }
  fits <- lapply(seq_len(nrow(candidates)), fit_one)
  result <- rbindlist(lapply(fits, "[[", "heldout"))
  tuning <- rbindlist(lapply(fits, "[[", "tuning"))
  maps <- data.table(grid_id = grid$grid_id, x = grid$x, y = grid$y)
  for (fit in fits) set(maps, j = fit$id, value = fit$map)
  stopifnot(ncol(maps) == 36L, nrow(result) == 51612L, nrow(tuning) == 527L,
            all(result[, .N, by = .(candidate_id, scheme)]$N == 506L))
  output <- file.path(root, "results")
  fwrite(result[order(scheme, candidate_id, fold, ID)], file.path(output, "heldout_predictions.csv"))
  fwrite(tuning[order(scheme, candidate_id, fold)], file.path(output, "cv_tuning.csv"))
  fwrite(maps, file.path(output, "grid_predictions.csv"))
}

# 10. Summarise the initial and revised tuning grids for the six methods.
tuning_table <- function() {
  settings <- function(method) {
    x <- tree_settings[[method]]
    if (method == "RF") x$depth[x$depth == 0] <- "unlimited"
    paste(vapply(seq_len(nrow(x)), function(i)
      paste0("(", paste(unlist(x[i, ]), collapse = ", "), ")"), character(1)), collapse = " or ")
  }
  values <- function(x) paste(sort(unique(x)), collapse = ", ")
  enr <- regularized_grid("ENR")
  knn <- regularized_grid("KNN")
  data.table(
    method = c("RF", "Cubist", "XGBoost", "GBM", "KNN", "ENR"),
    initial_search = c(
      "500 trees. Predictors per split 2, 6 or 11 (focal) and 2, 83 or 165 (MLO).",
      "1, 10 or 20 committees with 0, 5 or 9 neighbours.",
      "50, 100 or 150 rounds. Depth 1–3. Learning rate 0.3 or 0.4. Column fraction 0.6 or 0.8. Row fraction 0.5, 0.75 or 1.",
      "50, 100 or 150 trees. Depth 1–3. Learning rate 0.1. Minimum node size 10.",
      "5, 7 or 9 neighbours on the supplied scales.",
      "Alpha 0.1, 0.55 or 1 with three penalties from the Gaussian path at alpha 0.5."),
    revised_search = c(
      paste("250 trees. (Predictors per split, minimum node size, maximum depth)", settings("RF"),
            "with q = ceiling(sqrt(p)) and u = ceiling(p/3) for p predictors."),
      paste0("(Committees, maximum rules, neighbours) ", settings("Cubist"), "."),
      paste0("(Rounds, depth, learning rate, minimum child weight, L2 penalty) ",
             settings("XGBoost"), ". Row and column fractions 0.8."),
      paste0("(Trees, depth, learning rate, minimum node size) ", settings("GBM"), ". Sampling fraction 0.8."),
      paste0("Neighbours ", values(knn$k), ". Uniform or inverse-distance weights. Exact matches averaged."),
      paste0("Alpha ", values(enr$alpha), ". Lambda ", values(enr$lambda), "."))
  )
}

# 11. Write Tables 2 and 5, the model settings and the 25 m raster for Figure 12c.
if (sys.nframe() == 0L) {
  script <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])
  root <- dirname(normalizePath(gsub("~+~", " ", script, fixed = TRUE)))
  tables <- file.path(root, "tables")
  results <- file.path(root, "results")
  dir.create(tables, showWarnings = FALSE)
  dir.create(results, showWarnings = FALSE)
  arguments <- commandArgs(TRUE)
  if (length(arguments) && !identical(arguments, "--refit")) stop("Use no argument or --refit.")
  if (identical(arguments, "--refit")) {
    source(file.path(root, "01_precompute_mosi.R"), local = TRUE)
    refit_candidates(root)
  }
  heldout <- fread(file.path(results, "heldout_predictions.csv"))
  tuning <- fread(file.path(results, "cv_tuning.csv"))
  grid <- fread(file.path(results, "grid_predictions.csv"))
  stopifnot(nrow(heldout) == 51612L, nrow(tuning) == 527L,
            !anyDuplicated(tuning, by = c("scheme", "candidate_id", "fold")),
            all(is.finite(tuning$inner_RMSE_mean)), all(is.finite(heldout$pred)),
            all(heldout[, .N, by = .(scheme, candidate_id)]$N == 506L),
            !anyDuplicated(heldout, by = c("scheme", "candidate_id", "ID")),
            nrow(unique(heldout[, .(ID, grid_id, obs)])) == 506L,
            all(heldout[, uniqueN(fold), by = .(scheme, ID)]$V1 == 1L))
  validation <- score_validation(heldout)
  fwrite(validation, file.path(results, "validation_metrics.csv"))
  models <- unique(validation[, .(family, input)])
  table2 <- models[, .(model = ifelse(input == "raw", family, paste0("MLO-", family)))]
  for (design in c("random", "grouped", "spatial")) {
    metrics <- validation[startsWith(scheme, design), .(R2_predictive, RMSE, MAE)]
    stopifnot(nrow(metrics) == 12L)
    setnames(metrics, paste(design, names(metrics), sep = "_"))
    table2 <- cbind(table2, metrics)
  }
  fwrite(table2, file.path(tables, "Table_2_nested_validation.csv"))
  select_spatial_model(tuning, grid, root)
  fwrite(tuning_table(), file.path(results, "model_settings.csv"))
}
