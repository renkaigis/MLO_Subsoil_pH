# Survey coverage and paired prediction errors (Figure 6 and Table 3).

# 1. Match the revised focal and MLO predictions by profile and outer fold.
suppressPackageStartupMessages(library(data.table))
script <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])
root <- dirname(normalizePath(gsub("~+~", " ", script, fixed = TRUE)))
source(file.path(root, "01_precompute_mosi.R"))
results <- file.path(root, "results")
dir.create(file.path(root, "figs"), showWarnings = FALSE)
dir.create(file.path(root, "tables"), showWarnings = FALSE)
study <- read_ph_data(root)
sites <- study$points
grid <- study$grids
designs <- c("grouped_5fold_nested", "spatial_5block_nested")
families <- c("RF", "Cubist", "XGBoost", "GBM", "KNN", "ENR")
held <- fread(file.path(results, "heldout_predictions.csv"))
paired <- dcast(held[stage == "Revised" & scheme %in% designs],
                scheme + family + fold + ID + grid_id + obs ~ input, value.var = "pred")
idx <- match(paired$ID, sites$ID)
stopifnot(nrow(paired) == 2L * 6L * 506L, !anyNA(paired),
          !anyDuplicated(paired, by = c("scheme", "family", "ID")),
          identical(paired$grid_id, sites$grid_id[idx]),
          max(abs(paired$obs - sites$response[idx])) < 1e-8,
          all(paired[, uniqueN(fold), by = .(scheme, ID)]$V1 == 1L))
paired[, `:=`(err_raw = raw - obs, err_MLO = MLO - obs)]
cuts <- quantile(sites$response, probs = (0:5) / 5)
paired[, quintile := cut(obs, breaks = cuts, include.lowest = TRUE, labels = FALSE)]
cubist <- paired[family == "Cubist"][order(ID)]
spatial <- cubist[scheme == designs[2]]
stopifnot(identical(spatial$ID, sites$ID))

# 2. Figure 6a. Measure distances from cell centres and withheld profiles.
d2 <- rep(Inf, nrow(grid))
for (i in seq_len(nrow(sites))) {
  d2 <- pmin(d2, (grid$x - sites$x[i])^2 + (grid$y - sites$y[i])^2)
}
nearest <- sqrt(d2)
vacant <- !grid$grid_id %in% sites$grid_id
training_distance <- function(fold) {
  d <- as.matrix(dist(sites[c("x", "y")]))
  d[outer(fold, fold, "==")] <- Inf
  apply(d, 1, min)
}
distances <- list("Unoccupied cells" = nearest[vacant],
                  "Grid groups" = training_distance(cubist[scheme == designs[1], fold]),
                  "Spatial blocks" = training_distance(spatial$fold))
stopifnot(all(lengths(distances) == c(32764L, 506L, 506L)),
          all(is.finite(unlist(distances))), min(unlist(distances)) > 0)
separation <- rbindlist(lapply(names(distances), function(label) {
  d <- distances[[label]]
  data.table(design = label, n = length(d), q25_m = quantile(d, .25), median_m = median(d),
             q75_m = quantile(d, .75), q95_m = quantile(d, .95),
             beyond_spatial_median = sum(d > median(distances[[3]])))
}))
fwrite(separation, file.path(results, "nearest_distances.csv"))

# 3. Table 3. Compare Cubist errors and environmental coverage in each spatial block.
spatial[, distance_m := distances[[3]]]
X <- as.matrix(sites[study$variables])
blocks <- rbindlist(lapply(1:5, function(k) {
  test <- spatial$fold == k
  limits <- apply(X[!test, ], 2, range)
  outside <- apply(X[test, ], 1, function(x) any(x < limits[1, ] | x > limits[2, ]))
  z <- spatial[test]
  data.table(block = k, n = nrow(z), median_distance_m = median(z$distance_m),
             outside = sum(outside), test_pH = mean(z$obs), train_pH = mean(spatial$obs[!test]),
             RMSE_focal = sqrt(mean(z$err_raw^2)), RMSE_MLO = sqrt(mean(z$err_MLO^2)),
             ME_focal = mean(z$err_raw), ME_MLO = mean(z$err_MLO),
             SSE_change = sum(z$err_MLO^2 - z$err_raw^2))
}))
blocks[, SSE_change_pct := 100 * SSE_change / sum(SSE_change)]
fwrite(blocks, file.path(root, "tables", "Table_3_spatial_blocks.csv"))

# 4. Figures 6b and 6c. Calculate paired errors in each observed pH quintile.
q <- paired[, .(n = .N, RMSE_focal = sqrt(mean(err_raw^2)), RMSE_MLO = sqrt(mean(err_MLO^2)),
                 ME_focal = mean(err_raw), ME_MLO = mean(err_MLO),
                 improved = sum(abs(err_MLO) < abs(err_raw)),
                 SSE_reduction = sum(err_raw^2 - err_MLO^2)), by = .(family, scheme, quintile)]
q[, `:=`(lower_pH = cuts[quintile], upper_pH = cuts[quintile + 1L],
         delta = RMSE_focal - RMSE_MLO)]
q[, SSE_share_pct := 100 * SSE_reduction / sum(SSE_reduction), by = .(family, scheme)]
q <- q[order(match(family, families), match(scheme, designs), quintile)]
stopifnot(nrow(q) == 60L, all(q$n == ifelse(q$quintile == 1L, 102L, 101L)))
fwrite(q, file.path(results, "quintile_errors.csv"))

# 5. Figure 12c. Identify selected predictions beyond the observed pH range.
ranking <- fread(file.path(results, "cv_tuning.csv"))[scheme == "deployment_spatial" & fold == 0L]
winner <- ranking[order(inner_RMSE_mean, candidate_id), candidate_id[1]]
maps <- fread(file.path(results, "grid_predictions.csv"), select = c("grid_id", winner))
predicted <- maps[[winner]][match(grid$grid_id, maps$grid_id)]
stopifnot(!anyDuplicated(maps$grid_id), all(is.finite(predicted)))
outside <- predicted < min(sites$response) | predicted > max(sites$response)
beyond <- data.table(grid_id = grid$grid_id, pH = predicted, NDVI = grid$NDVI, nearest_m = nearest)
fwrite(beyond[outside], file.path(results, "beyond_observed_range.csv"))

# 6. Figure 6. Use the same frame, fonts and column width as the other main figures.
suppressPackageStartupMessages({
  library(ggplot2)
  library(patchwork)
})
figure_font <- if ("Arial" %in% systemfonts::system_fonts()$family) "Arial" else "sans"
frame <- theme_classic(base_family = figure_font, base_size = 8.3) +
  theme(
    axis.text = element_text(size = 7.7, colour = "black"),
    axis.title = element_text(size = 8.3),
    axis.line = element_blank(),
    axis.ticks = element_line(linewidth = .27),
    panel.border = element_rect(fill = NA, colour = "#42484B", linewidth = .32),
    panel.spacing.x = grid::unit(4, "mm"),
    plot.title = element_text(size = 9.2, face = "bold", margin = margin(b = 5)),
    strip.background = element_blank(),
    strip.text = element_text(size = 9.2, face = "bold", hjust = 0, margin = margin(b = 5)),
    legend.text = element_text(size = 7.7),
    legend.position = "bottom", legend.margin = margin(0, 0, 0, 0),
    legend.box.spacing = grid::unit(1.5, "mm"),
    plot.margin = margin(4, 4, 4, 4)
  )

# 6a. Each curve retains the full empirical distribution. Dots show medians.
distance_data <- data.table(
  design = factor(rep(names(distances), lengths(distances)), levels = names(distances)),
  metres = unlist(distances, use.names = FALSE)
)
medians <- distance_data[, .(metres = median(metres)), by = design]
curve_labels <- sprintf("%s (%.1f m)", medians$design, medians$metres)
curve_colours <- c("#343434", "#0072B2", "#CB4B16")
coverage <- ggplot(distance_data, aes(metres, colour = design, linetype = design)) +
  stat_ecdf(geom = "step", pad = FALSE, linewidth = .60) +
  geom_point(data = medians, aes(y = .5), shape = 16, size = 2.1, show.legend = FALSE) +
  scale_colour_manual(values = curve_colours, labels = curve_labels, name = NULL) +
  scale_linetype_manual(values = c("solid", "longdash", "dotdash"),
                        labels = curve_labels, name = NULL) +
  scale_x_log10(breaks = c(2, 5, 10, 25, 50, 100, 250, 500, 1000, 2000),
                labels = scales::label_number(accuracy = 1, big.mark = ""),
                expand = expansion(mult = .025)) +
  expand_limits(x = c(2, 2200)) +
  scale_y_continuous(breaks = (0:4) / 4, labels = scales::label_percent(accuracy = 1),
                     expand = expansion(mult = .025)) +
  labs(title = "a   Survey coverage and validation distances",
       x = "Distance to the nearest available profile (m)", y = "Cumulative proportion") +
  frame + theme(legend.key.width = grid::unit(10, "mm"))

# 6b,c. A shared vertical scale and fixed offsets allow direct comparison.
# Within each quintile the order of the symbols follows the legend.
errors <- copy(q)
errors[, method := factor(family, levels = families)]
errors[, design := factor(scheme, levels = designs,
                          labels = c("b   Grid groups", "c   Spatial blocks"))]
errors[, offset := quintile + .146 * (as.integer(method) - (length(families) + 1) / 2)]
symbols <- c(16, 18, 17, 15, 25, 4)
inks <- c("#0072B2", "#C53626", "#008365", "#8356A3", "#AF7100", "#292929")
paired_errors <- ggplot(errors, aes(offset, delta)) +
  geom_hline(yintercept = c(-.4, -.2, .2, .4, .6), colour = "#E5E8EA", linewidth = .24) +
  geom_hline(yintercept = 0, colour = "#646B70", linetype = "dashed", linewidth = .38) +
  geom_point(aes(colour = method, shape = method), size = 1.70, stroke = .50) +
  scale_colour_manual(values = inks, name = NULL) +
  scale_shape_manual(values = symbols, name = NULL) +
  guides(colour = guide_legend(nrow = 1), shape = guide_legend(nrow = 1)) +
  scale_x_continuous(limits = c(.48, 5.52), breaks = 1:5, expand = expansion(mult = 0),
                     labels = c("1 (low)", "2", "3", "4", "5 (high)")) +
  scale_y_continuous(breaks = (-2:3) / 5, expand = expansion(mult = .035),
                     labels = function(x) sub("^-", "\u2212", sprintf("%.1f", x))) +
  expand_limits(y = c(-.46, .6)) +
  facet_grid(cols = vars(design)) +
  labs(x = "Observed pH quintile", y = "Reduction in RMSE (pH units)") +
  frame + theme(legend.key.width = grid::unit(5, "mm"))
figure <- coverage / paired_errors + plot_layout(heights = c(1, 1.15))

# 7. Export Figure 6 as a vector PDF and a 600 dpi PNG.
figure_dir <- file.path(root, "figs")
save_figure <- function(plot, stem, width_mm, height_mm) {
  pdf_file <- file.path(figure_dir, paste0(stem, ".pdf"))
  png_file <- file.path(figure_dir, paste0(stem, ".png"))
  width_in <- width_mm / 25.4
  height_in <- height_mm / 25.4

  temporary <- tempfile(fileext = ".pdf")
  on.exit(unlink(temporary), add = TRUE)
  if (Sys.info()[["sysname"]] == "Darwin" && capabilities("aqua")) {
    grDevices::quartz(
      type = "pdf", file = temporary, width = width_in,
      height = height_in, family = figure_font, bg = "white"
    )
  } else {
    grDevices::cairo_pdf(temporary,
      width = width_in, height = height_in,
      family = figure_font, bg = "white"
    )
  }
  tryCatch(print(plot), finally = grDevices::dev.off())
  qpdf::pdf_compress(temporary, pdf_file)

  ragg::agg_png(png_file, width_mm, height_mm, units = "mm", res = 600, background = "white")
  tryCatch(print(plot), finally = grDevices::dev.off())
  message("Wrote ", basename(pdf_file), " and ", basename(png_file))
}

save_figure(figure, "Fig-06-Survey-Coverage-and-Quintile-Errors", 159, 126)
message("Wrote Figure 6 and Table 3.")
