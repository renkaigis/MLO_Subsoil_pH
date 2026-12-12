# Radius increments and RF permutation analysis (Table 4 and Figures 10–11).

# 1. Match held-out predictions to each candidate's inner-fold scores.
suppressPackageStartupMessages(library(data.table))
entry <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])
root <- dirname(normalizePath(gsub("~+~", " ", entry, fixed = TRUE)))
tab <- file.path(root, "tables")
results <- file.path(root, "results")
dir.create(tab, showWarnings = FALSE)
args <- commandArgs(TRUE)
if (length(args) > 1L || (length(args) && args[1] != "permutation")) {
  stop("Usage: Rscript 02_sensitivity_analysis.R [permutation]")
}
protocols <- c("grouped_5fold_nested", "spatial_5block_nested")
pred <- fread(file.path(results, "heldout_predictions.csv"))[scheme %in% protocols]
tuning <- fread(file.path(results, "cv_tuning.csv"))[scheme %in% protocols]

# 2. Pool the 506 outer predictions under each validation design.
score <- function(x) {
  stopifnot(nrow(x) == 506L, !anyDuplicated(x$ID), all(is.finite(x$pred)))
  e <- x$pred - x$obs
  c(R2_predictive = 1 - sum(e^2) / sum((x$obs - mean(x$obs))^2),
    RMSE = sqrt(mean(e^2)), MAE = mean(abs(e)))
}
result_row <- function(label, increment, predictions) {
  grouped <- score(predictions[scheme == protocols[1]])
  spatial <- score(predictions[scheme == protocols[2]])
  as.data.table(c(list(procedure = label, increment_m = increment),
                  as.list(setNames(grouped, paste0("grouped_", names(grouped)))),
                  as.list(setNames(spatial, paste0("spatial_", names(spatial))))))
}

# 3. Table 4 and Figure 11. Compare seven cumulative radii for each fixed increment.
rows <- list()
for (learner in c("Cubist", "RF")) {
  increments <- if (learner == "Cubist") c(50, 100) else c(50, 100, 150, 250, 500)
  for (step in increments) {
    fixed <- pred[stage == "Initial" & family == learner & step_m == step]
    rows[[length(rows) + 1L]] <- result_row(paste("Fixed MLO-", learner, sep = ""), as.character(step), fixed)
  }
}

# 4. Table 4. Select the candidate within each outer training set.
# The adaptive RF supplies the final column of Figures 11a and 11b.
nested_result <- function(label, options, expected, expanded = FALSE) {
  stopifnot(nrow(options) == 10L * expected, all(is.finite(options$inner_RMSE_mean)),
            !anyDuplicated(options, by = c("scheme", "fold", "candidate_id")),
            all(options[, .N, by = .(scheme, fold)]$N == expected))
  tie_break <- if (expanded) c("inner_RMSE_mean", "candidate_id") else c("inner_RMSE_mean", "step_m", "candidate_id")
  ranked <- copy(options)
  setorderv(ranked, tie_break)
  chosen <- ranked[, .(candidate_id = candidate_id[1]), by = .(scheme, fold)]
  held <- merge(pred, chosen, by = c("scheme", "fold", "candidate_id"))
  result_row(label, "Selected", held)
}
rows[[8]] <- nested_result("Adaptive RF", tuning[stage == "Initial" & family == "RF" & step_m > 0L], 5L)
rows[[9]] <- nested_result("Joint (21 candidates)", tuning[stage == "Initial"], 21L)
rows[[10]] <- nested_result("Joint (33 candidates)", tuning, 33L, expanded = TRUE)
fwrite(rbindlist(rows), file.path(tab, "Table_4_scale_and_selection.csv"))
message("Wrote Table 4 with seven fixed designs and three selection procedures.")

if (length(args)) {
  # 5. Figure 10. Refit the two initial RF models using each fold's mtry and final seed.
  source(file.path(root, "01_precompute_mosi.R"))
  data <- read_ph_data(root)
  sites <- data$points
  vars <- data$variables
  radii <- 100 * (1:7)
  raw <- sites[vars]
  # Retain double precision for training. CSV exports may round feature values.
  enhanced <- cbind(raw, compute_mosi(root, data, radii, "points"))
  seeds <- c(483963L, 794490L, 792410L, 325590L, 519415L)
  fixed <- pred[scheme == protocols[1] & stage == "Initial" & family == "RF" &
                step_m %in% c(0, 100)]
  assignments <- fixed[input == "raw"][match(sites$ID, ID)]
  stopifnot(identical(assignments$ID, sites$ID), all(is.finite(assignments$fold)))
  all_folds <- list()
  for (k in seq_along(seeds)) {
    tr <- which(assignments$fold != k)
    te <- which(assignments$fold == k)
    observed <- sites$response[te]
    stopifnot(!any(sites$grid_id[te] %in% sites$grid_id[tr]))

    # Use the same twenty permutations for both models in the test fold.
    perm <- lapply(seq_len(20), function(b) {
      set.seed(20261013L + k * 100L + b)
      sample.int(length(te))
    })
    for (representation in c("raw", "MLO")) {
      features <- if (representation == "raw") raw else enhanced
      selected <- tuning[scheme == protocols[1] & stage == "Initial" & family == "RF" &
                         fold == k & input == representation & step_m %in% c(0, 100)]
      stopifnot(nrow(selected) == 1L)
      mtry <- as.integer(sub("^mtry=", "", selected$parameters))
      set.seed(seeds[k])
      forest <- randomForest::randomForest(features[tr, , drop = FALSE],
                                            sites$response[tr], mtry = mtry, ntree = 500)
      test <- features[te, , drop = FALSE]
      baseline <- as.numeric(predict(forest, test))
      held <- fixed[fold == k & input == representation]
      stopifnot(all(is.finite(baseline)),
                max(abs(baseline - held$pred[match(sites$ID[te], held$ID)])) < 1e-8)
      baseline_rmse <- sqrt(mean((observed - baseline)^2))

      # Figure 10a. Permute each covariate with its fourteen MOSI descriptors.
      groups <- setNames(as.list(vars), vars)
      if (representation == "MLO") {
        groups <- setNames(lapply(vars, function(v) c(v, mosi_columns(v, radii))), vars)
        # Figure 10b. Permute all 22 signed descriptors at a given radius together.
        groups <- c(groups, setNames(lapply(radii, function(r) mosi_columns(vars, r)), radii))
      }
      for (group in names(groups)) {
        columns <- groups[[group]]
        change <- vapply(perm, function(order) {
          shuffled <- test
          shuffled[columns] <- test[order, columns, drop = FALSE]
          sqrt(mean((observed - predict(forest, shuffled))^2)) - baseline_rmse
        }, numeric(1))
        all_folds[[length(all_folds) + 1L]] <- data.table(
          model = if (representation == "MLO") "MLO-RF" else "RF",
          type = if (group %in% vars) "covariate" else "radius", group = group,
          fold = k, columns_n = length(columns), n_test = length(te),
          permutations_n = length(change), delta_RMSE = mean(change), permutation_SD = sd(change))
      }
    }
    message("Completed both RF fits and their paired permutations in fold ", k)
  }

  # 6. Save the fold means and standard deviations for the 29 predictor groups.
  importance <- rbindlist(all_folds)
  stopifnot(nrow(importance) == 145L, all(importance$permutations_n == 20L))
  setorder(importance, fold, group, model)
  fwrite(importance, file.path(results, "rf_permutation.csv"))
  message("Figure 10 uses 145 fold means from 2,900 permutations.")
}
