# Subsoil pH, validation, model comparisons and mapping (Figures 3, 5 and 7–12).

# 1. Set the page size and font for the PDF and 600 dpi PNG figures.
script <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])
root <- dirname(normalizePath(gsub("~+~", " ", script, fixed = TRUE)))
tab <- file.path(root, "tables")
results <- file.path(root, "results")

suppressPackageStartupMessages({
  library(sf)
  library(ggplot2)
  library(data.table)
  library(patchwork)
})

figure_dir <- file.path(root, "figs")

dir.create(figure_dir, showWarnings = FALSE)

figure_font <- if ("Arial" %in% systemfonts::system_fonts()$family) "Arial" else "sans"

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

# 2. Match the profiles, grid cells and outer folds in UTM zone 56S.
points <- fread(file.path(root, "raw data", "HunterValley_pH_all11.csv"),
                select = c("ID", "X", "Y", "pH60_100cm"))
setnames(points, c("X", "Y", "pH60_100cm"), c("x", "y", "response"))
grids <- fread(file.path(root, "raw data", "HunterValley_grid_covariates_25m.csv"),
               select = c("grid_id", "X", "Y"))
setnames(grids, c("X", "Y"), c("x", "y"))
mosi <- fread(file.path(results, "mosi_points_100m.csv"))
mosi <- mosi[match(points$ID, mosi$ID)]
heldout <- fread(file.path(results, "heldout_predictions.csv"))
protocols <- c("random_5fold_nested", "grouped_5fold_nested", "spatial_5block_nested")
assignments <- heldout[scheme %in% protocols & family == "RF" & input == "raw" & stage == "Initial",
                       .(scheme, ID, outer_fold = fold)]
assignments <- merge(assignments, points, by = "ID")
setorder(assignments, scheme, ID)
default_theme <- theme_get()

stopifnot(
  nrow(points) == 506L, nrow(grids) == 33252L, identical(points$ID, mosi$ID),
  !anyDuplicated(points$ID), !anyDuplicated(grids$grid_id),
  max(abs(points$x - mosi$x), abs(points$y - mosi$y)) < 1e-6,
  max(abs(heldout$obs - points$response[match(heldout$ID, points$ID)])) < 1e-8,
  identical(heldout$grid_id, mosi$grid_id[match(heldout$ID, mosi$ID)])
)
shape <- st_read(file.path(root, "Shapefiles", "HunterValley_grid_25m.shp"), quiet = TRUE)
stopifnot(st_crs(shape)$epsg == 32756L, nrow(shape) == nrow(grids),
          setequal(shape$grid_id, grids$grid_id))
footprint <- st_sf(geometry = st_union(st_geometry(shape)))

theme_set(theme_classic(base_family = figure_font, base_size = 8.3) +
  theme(
    axis.text = element_text(size = 7.7, colour = "black"),
    axis.title = element_text(size = 8.3),
    plot.title = element_text(size = 9.2, face = "bold", margin = margin(b = 5)),
    plot.subtitle = element_text(size = 7.7, margin = margin(b = 4)),
    legend.text = element_text(size = 7.5), legend.title = element_text(size = 8),
    axis.line = element_blank(),
    panel.border = element_rect(fill = NA, colour = "#42484B", linewidth = .32),
    legend.position = "bottom",
    axis.ticks = element_line(linewidth = .27),
    plot.margin = margin(4, 4, 4, 4)
  ))

# 3. Figure 3. Plot observed pH (a) and distance to the nearest other profile (b).
pair_distances <- as.matrix(stats::dist(points[, .(x, y)]))
diag(pair_distances) <- Inf
sample_spacing <- data.table(nearest_m = apply(pair_distances, 1L, min))
reference_m <- 100
share_within <- mean(sample_spacing$nearest_m <= reference_m)

histogram <- ggplot(points, aes(response)) +
  geom_histogram(
    binwidth = .4, boundary = 0, fill = "#0072B2",
    colour = "white", linewidth = .18
  ) +
  labs(
    x = "Subsoil pH (60–100 cm)", y = "Number of observations",
    title = "a  Subsoil pH distribution",
    subtitle = sprintf("%d observations, median pH %.2f", nrow(points), median(points$response))
  )
spacing <- ggplot(sample_spacing, aes(nearest_m)) +
  geom_vline(xintercept = reference_m, colour = "grey45", linetype = "dashed", linewidth = .4) +
  stat_ecdf(geom = "step", colour = "#0072B2", linewidth = .7) +
  annotate("point", x = reference_m, y = share_within, size = 2, colour = "#303030") +
  annotate("text", x = reference_m + 18, y = share_within - .06,
           label = sprintf("%.1f%% within %d m", 100 * share_within, reference_m),
           hjust = 0, size = 2.75, family = figure_font) +
  scale_x_continuous(breaks = seq(0, 500, 100), expand = expansion(mult = c(0, .025))) +
  scale_y_continuous(breaks = seq(0, 1, .25), labels = scales::label_percent(accuracy = 1),
                     expand = expansion(mult = c(.015, .025))) +
  expand_limits(x = c(0, 500)) +
  labs(
    x = "Nearest-neighbour distance (m)", y = "Cumulative share of observations",
    title = "b  Sample spacing",
    subtitle = sprintf("Median nearest-neighbour distance %.1f m", median(sample_spacing$nearest_m))
  )
study <- histogram + spacing + plot_layout(widths = c(1, 1.1))
save_figure(study, "Fig-03-Observed-Subsoil-pH-and-Sample-Spacing", 159, 76)

# 4. Figure 5. Map the outer folds (a–c) and calculate nearest training distances (d).
schemes <- c("random_5fold_nested", "grouped_5fold_nested", "spatial_5block_nested")
scheme_names <- setNames(c("Random", "Grid grouped", "Spatial blocks"), schemes)
medians <- numeric(3)
fold_labels <- character(3)
for (i in seq_along(schemes)) {
  a <- assignments[scheme == schemes[i]]
  stopifnot(nrow(a) == 506L, !anyDuplicated(a$ID))
  for (fold in 1:5) {
    test <- a[outer_fold == fold]
    train <- a[outer_fold != fold]
    distance <- sqrt(outer(test$x, train$x, "-")^2 + outer(test$y, train$y, "-")^2)
    a[outer_fold == fold, nearest_training_m := apply(distance, 1L, min)]
    assignments[scheme == schemes[i] & outer_fold == fold, nearest_training_m := a[outer_fold == fold, nearest_training_m]]
  }
  medians[i] <- median(a$nearest_training_m)
  counts <- tabulate(a$outer_fold, 5)
  fold_labels[i] <- paste0(letters[i], "  ", scheme_names[i], "\nFold n = ", paste(counts, collapse = "/"))
}
names(fold_labels) <- schemes
assignments[, scheme_plot := factor(scheme, levels = schemes)]
assignments[, fold_plot := factor(outer_fold, levels = 1:5)]
fold_colours <- c("1" = "#0072B2", "2" = "#E69F00", "3" = "#009E73", "4" = "#CC79A7", "5" = "#444444")
scheme_colours <- setNames(c("#D55E00", "#0072B2", "#3C3C3C"), schemes)
geometry <- ggplot() +
  geom_raster(data = grids, aes(x / 1000, y / 1000), fill = "#E8E8E8") +
  geom_point(data = assignments, aes(x / 1000, y / 1000, colour = fold_plot), size = .82, alpha = .95) +
  facet_wrap(~scheme_plot, nrow = 1, labeller = labeller(scheme_plot = fold_labels)) +
  coord_fixed(
    xlim = range(grids$x / 1000) + c(-.075, .075),
    ylim = range(grids$y / 1000) + c(-.075, .075), expand = FALSE
  ) +
  scale_colour_manual(values = fold_colours, name = "Outer fold", drop = FALSE) +
  scale_x_continuous(breaks = c(339, 341, 343)) +
  scale_y_continuous(
    breaks = c(6364, 6366, 6368, 6370),
    labels = function(x) format(x, scientific = FALSE, trim = TRUE)
  ) +
  labs(x = "Easting (km)", y = "Northing (km)") +
  theme(
    strip.background = element_blank(), strip.text = element_text(size = 8, face = "bold"),
    panel.spacing.x = grid::unit(3, "mm"), legend.position = "bottom",
    legend.margin = margin(0, 0, 0, 0)
  ) +
  guides(colour = guide_legend(nrow = 1, override.aes = list(size = 1.7)))
distance <- ggplot(assignments, aes(nearest_training_m, colour = scheme_plot, linetype = scheme_plot)) +
  stat_ecdf(geom = "step", linewidth = .65, pad = FALSE) +
  scale_colour_manual(values = scheme_colours, labels = scheme_names, name = NULL) +
  scale_linetype_manual(
    values = setNames(c("solid", "longdash", "dotdash"), schemes),
    labels = scheme_names, name = NULL
  ) +
  scale_x_log10(
    breaks = c(2, 10, 50, 100, 500, 2000), limits = c(2, 2200),
    labels = function(x) format(x, scientific = FALSE, trim = TRUE)
  ) +
  scale_y_continuous(
    limits = c(0, 1), breaks = c(0, .25, .5, .75, 1),
    labels = scales::label_percent(accuracy = 1),
    expand = expansion(mult = c(0, .02))
  ) +
  labs(
    title = "d  Separation from the nearest training observation",
    subtitle = paste0(
      "Median distance (random / grid grouped / spatial) = ",
      paste(round(medians), collapse = " / "), " m"
    ),
    x = "Distance to the nearest training profile (m)",
    y = "Held-out observations"
  ) +
  theme(
    legend.position = "bottom", legend.margin = margin(0, 0, 0, 0),
    legend.key.width = grid::unit(10, "mm")
  )
validation <- geometry / distance + plot_layout(heights = c(1.5, 1))
save_figure(validation, "Fig-05-Cross-Validation-Folds-and-Distances", 159, 138)

# 5. Figure 7. Map signed MOSI for elevation (a), TWI (b) and NDVI (c).
# Use the same symmetric colour range for a covariate across its fourteen panels.
example_names <- c(Elevation = "a  Elevation", TWI = "b  Topographic wetness index", NDVI = "c  NDVI")
mosi_panels <- list()
for (v in names(example_names)) {
  columns <- grep(paste0("^", v, "[.][pn]_b"), names(mosi), value = TRUE)
  d <- rbindlist(lapply(columns, function(column) {
    data.table(
      ID = points$ID, x = points$x, y = points$y, value = mosi[[column]],
      sign = if (grepl("[.]p_", column)) "Positive" else "Negative",
      radius = as.numeric(sub(".*_b([0-9]+)m$", "\\1", column))
    )
  }))
  d[, radius := factor(paste0(radius, " m"), levels = paste0(seq(100, 700, 100), " m"))]
  d[, sign := factor(sign, levels = c("Positive", "Negative"))]
  stopifnot(nrow(d) == 506L * 14L, all(is.finite(d$value)))
  limit <- max(abs(d$value))
  sp <- st_as_sf(d, coords = c("x", "y"), crs = 32756)
  mosi_panels[[v]] <- ggplot() +
    geom_sf(data = footprint, fill = "#FAFAFA", colour = "grey60", linewidth = .12) +
    geom_sf(data = sp, aes(colour = value), size = .22) +
    facet_grid(sign ~ radius) +
    scale_colour_gradient2(
      low = "#0072B2", mid = "#F1F1F1", high = "#D55E00",
      midpoint = 0, limits = c(-limit, limit), name = "MOSI"
    ) +
    coord_sf(datum = NA) +
    labs(x = NULL, y = NULL, title = example_names[[v]]) +
    guides(colour = guide_colourbar(
      title.position = "left", title.hjust = .5,
      barwidth = grid::unit(43, "mm"), barheight = grid::unit(2.4, "mm")
    )) +
    theme(
      axis.text = element_blank(), axis.ticks = element_blank(), axis.line = element_blank(),
      panel.grid = element_blank(), panel.border = element_rect(fill = NA, colour = "#5E6264", linewidth = .26),
      strip.background = element_rect(fill = "white", colour = "grey75", linewidth = .2),
      strip.text = element_text(size = 7.1, face = "plain", margin = margin(2, 1, 2, 1)),
      strip.text.y = element_text(size = 7.1, face = "plain"),
      panel.spacing = grid::unit(.75, "mm"), legend.position = "bottom",
      legend.title = element_text(size = 7.4), legend.text = element_text(size = 7.1),
      legend.margin = margin(0, 0, 0, 0), legend.box.spacing = grid::unit(.4, "mm"),
      plot.margin = margin(3, 2, 3, 2)
    )
}
save_figure(wrap_plots(mosi_panels, ncol = 1), "Fig-07-Multiscale-MOSI-Patterns", 159, 185)

theme_set(default_theme)

# 6. Figure 8. Subtract MLO RMSE from focal RMSE for each paired comparison.
# Panels (a–c) use random profiles, grid groups and spatial blocks, respectively.
metrics <- fread(file.path(results, "validation_metrics.csv"))
all_scores <- rbind(
  metrics[, .(run = "Initial", scheme, family, input, n, RMSE = initial_RMSE)],
  metrics[, .(run = "Revised", scheme, family, input, n, RMSE)]
)

schemes <- c("random_5fold_nested", "grouped_5fold_nested", "spatial_5block_nested")
families <- rev(c("RF", "Cubist", "XGBoost", "GBM", "KNN", "ENR"))
v <- all_scores[scheme %in% schemes]
stopifnot(nrow(v) == 72L, all(v$n == 506), nrow(unique(v[, .(run, scheme, family, input)])) == 72L)
d <- dcast(v, run + scheme + family ~ input, value.var = "RMSE")
d[, reduction := raw - MLO]
d[, protocol := factor(scheme, schemes, c("a   Random sites", "b   Grid groups", "c   Spatial blocks"))]
d[, row := match(family, families) + ifelse(run == "Initial", .19, -.19)]
d[, run := factor(run, c("Initial", "Revised"))]
d[, text := formatC(abs(reduction), digits = 3, format = "f")]
d[, text := ifelse(reduction < 0, paste0("\u2212", text), text)]
tickrange <- range(c(0, d$reduction))
xlim <- c(floor((tickrange[1] - .145) / .05) * .05, ceiling((tickrange[2] + .115) / .05) * .05)
xt <- c(-.2, 0, .2)
txt_col <- c(Initial = "#55595C", Revised = "#006B72")
shape_col <- c(Initial = 1, Revised = 18)
g <- ggplot(d, aes(x = reduction, y = row)) +
  geom_hline(yintercept = seq(1.5, 5.5, 1), colour = "#E8EAEB", linewidth = .27) +
  geom_vline(xintercept = 0, colour = "#778189", linewidth = .45, linetype = "dashed") +
  geom_point(aes(colour = run, shape = run), size = 2.2, stroke = .65) +
  geom_text(
    aes(
      x = reduction + ifelse(reduction < 0, -.032, .032), colour = run,
      hjust = ifelse(reduction < 0, 1, 0), label = text
    ),
    size = 2.55, family = figure_font, show.legend = FALSE
  ) +
  facet_grid(cols = vars(protocol)) +
  scale_colour_manual(values = txt_col, name = NULL) +
  scale_shape_manual(values = shape_col, name = NULL) +
  scale_x_continuous(
    breaks = xt, labels = function(x) sub("^-", "\u2212", ifelse(abs(x) < .00001, "0", sprintf("%.1f", x))),
    limits = xlim, expand = expansion(mult = 0)
  ) +
  scale_y_continuous(breaks = seq_along(families), labels = families, limits = c(.45, 6.55), expand = expansion(mult = 0)) +
  labs(x = "Reduction in RMSE with MOSI (raw minus MLO, pH units)", y = NULL) +
  theme_minimal(base_size = 9, base_family = figure_font) +
  theme(
    panel.grid = element_blank(), strip.text = element_text(face = "bold", size = 9.2, colour = "#17232A", margin = margin(4, 1, 6, 1)),
    axis.text = element_text(colour = "#26363D", size = 8.3), axis.text.y = element_text(face = "bold"),
    axis.text.x = element_text(margin = margin(t = 3)), axis.title.x = element_text(size = 8.8, margin = margin(t = 7)),
    axis.line = element_blank(),
    panel.border = element_rect(fill = NA, colour = "#42484B", linewidth = .32),
    axis.ticks.x = element_line(linewidth = .3, colour = "#68757C"), axis.ticks.length = grid::unit(1.2, "mm"),
    panel.spacing.x = grid::unit(3.5, "mm"),
    legend.position = "top", legend.direction = "horizontal", legend.margin = margin(0, 0, 0, 0),
    legend.box.margin = margin(0, 0, 0, 0), legend.text = element_text(size = 8.5),
    legend.key.width = grid::unit(4, "mm"), legend.key.height = grid::unit(3.6, "mm"),
    plot.margin = margin(3, 4, 3, 3)
  )

save_figure(g, "Fig-08-Paired-RMSE-Differences", 159, 104)

# 7. Figure 9. Pair the revised Cubist predictions for grid groups (a,b) and spatial blocks (c,d).
schemes <- protocols[2:3]
inputs <- c("raw", "MLO")
p <- heldout[family == "Cubist" & stage == "Revised" & scheme %in% schemes,
             .(ID, scheme, input, grid_id, outer_fold = fold, observed = obs, predicted = pred)]
setorder(p, scheme, input, outer_fold, ID)
stopifnot(nrow(p) == 2024L, !anyDuplicated(p[, .(ID, scheme, input)]),
          all(is.finite(p$predicted)))

indices <- unique(p[, .(ID, grid_id, observed)])
stopifnot(nrow(indices) == 506L, !anyDuplicated(indices$ID))
same_folds <- p[, .(n_inputs = uniqueN(input), n_folds = uniqueN(outer_fold)), by = .(scheme, ID)]
stopifnot(all(same_folds$n_inputs == 2L), all(same_folds$n_folds == 1L))
metrics <- p[, .(
  n = .N, R2 = 1 - sum((observed - predicted)^2) / sum((observed - mean(observed))^2),
  rmse = sqrt(mean((observed - predicted)^2)), folds = uniqueN(outer_fold)
), by = .(scheme, input)]

stopifnot(all(metrics$n == 506L), all(metrics$folds == 5L), nrow(metrics) == 4L)

keys <- data.table(
  scheme = rep(schemes, each = 2), input = rep(inputs, 2),
  panel = factor(1:4, levels = 1:4, labels = c(
    "a   Grid groups | Cubist", "b   Grid groups | MLO-Cubist",
    "c   Spatial blocks | Cubist", "d   Spatial blocks | MLO-Cubist"
  ))
)
p <- merge(p, keys, by = c("scheme", "input"))
labels <- merge(metrics, keys, by = c("scheme", "input"))
labels[, summary := sprintf("Predictive R² = %.3f\nRMSE = %.3f\nn = %d", R2, rmse, n)]
labels[, summary := gsub("= -", "= \u2212", summary, fixed = TRUE)]
limits <- range(2.6, 10.1, p$observed, p$predicted)
g <- ggplot(p, aes(observed, predicted)) +
  geom_point(aes(colour = observed), alpha = .55, size = .95, shape = 16, stroke = 0) +
  geom_abline(slope = 1, intercept = 0, linewidth = .35, linetype = "dashed", colour = "#292929") +
  geom_smooth(method = "lm", formula = y ~ x, se = FALSE, linewidth = .45, colour = "#24568B") +
  geom_text(
    data = labels, aes(label = summary), x = 2.93, y = 9.78, hjust = 0, vjust = 1,
    lineheight = 1.05, size = 2.82, inherit.aes = FALSE, family = figure_font, colour = "#202020"
  ) +
  facet_wrap(vars(panel), ncol = 2) +
  coord_fixed(xlim = limits, ylim = limits, expand = FALSE) +
  scale_x_continuous(breaks = c(3, 5, 7, 9)) +
  scale_y_continuous(breaks = c(3, 5, 7, 9)) +
  scale_colour_viridis_c(
    option = "plasma", limits = range(p$observed), breaks = c(3, 5, 7, 9),
    name = "Observed pH"
  ) +
  guides(colour = guide_colourbar(
    direction = "horizontal", barwidth = grid::unit(50, "mm"),
    barheight = grid::unit(2.5, "mm"), title.position = "left"
  )) +
  labs(x = "Observed pH", y = "Predicted pH") +
  theme_bw(base_size = 9, base_family = figure_font) +
  theme(
    axis.text = element_text(colour = "#222222", size = 8.2),
    axis.title = element_text(size = 9.2, colour = "#202020"),
    strip.background = element_blank(), strip.text = element_text(size = 9, face = "bold", hjust = 0),
    axis.ticks = element_line(linewidth = .25), panel.border = element_rect(fill = NA, colour = "#42484B", linewidth = .32),
    panel.grid = element_blank(), panel.spacing = grid::unit(3, "mm"), legend.position = "bottom",
    legend.margin = margin(0, 0, 0, 0), legend.box.spacing = grid::unit(2, "mm"),
    legend.title = element_text(size = 8.5, margin = margin(r = 6)), legend.text = element_text(size = 8.2),
    plot.margin = margin(2, 3, 1, 1)
  )

save_figure(g, "Fig-09-Cubist-Observed-and-Predicted-pH", 159, 160)

# 8. Figure 10. Summarise the five fold means by covariate (a) and by radius (b).
fold_means <- fread(file.path(results, "rf_permutation.csv"))
stopifnot(!anyDuplicated(fold_means, by = c("model", "type", "group", "fold")),
          all(fold_means[, .N, by = .(model, type, group)]$N == 5L),
          all(is.finite(fold_means$delta_RMSE)))
summary <- fold_means[, .(mean_delta_RMSE = mean(delta_RMSE),
                          min_fold_delta_RMSE = min(delta_RMSE),
                          max_fold_delta_RMSE = max(delta_RMSE)), by = .(model, type, group)]
fold_means <- as.data.frame(fold_means)
summary <- as.data.frame(summary)

radii <- 100 * (1:7)
stopifnot(nrow(fold_means) == 145L, nrow(summary) == 29L, all(fold_means$permutations_n == 20L))
labels <- c(
  Terrain_Ruggedness_Index = "Terrain ruggedness", AACN = "AACN", Landsat_Band1 = "Landsat band 1",
  Elevation = "Elevation", Hillshading = "Hillshade", Light_insolation = "Insolation",
  Mid_Slope_Positon = "Mid-slope position", MRVBF = "MRVBF", NDVI = "NDVI", TWI = "TWI", Slope = "Slope"
)
ordering <- summary$group[summary$model == "MLO-RF" & summary$type == "covariate"]
ordering <- ordering[order(summary$mean_delta_RMSE[summary$model == "MLO-RF" & summary$type == "covariate"])]
fd_a <- fold_means[fold_means$type == "covariate", ]
sd_a <- summary[summary$type == "covariate", ]
fd_a$group <- factor(fd_a$group, levels = ordering)
sd_a$group <- factor(sd_a$group, levels = ordering)
fd_a$model <- factor(fd_a$model, levels = c("RF", "MLO-RF"))
sd_a$model <- factor(sd_a$model, levels = c("RF", "MLO-RF"))
fd_b <- fold_means[fold_means$type == "radius", ]
sd_b <- summary[summary$type == "radius", ]
fd_b$group <- factor(fd_b$group, levels = as.character(rev(radii)))
sd_b$group <- factor(sd_b$group, levels = as.character(rev(radii)))
colors <- c(RF = "#F8766D", `MLO-RF` = "#00BFC4")
common_theme <- theme_classic(base_size = 8.7, base_family = figure_font) + theme(
  axis.line = element_blank(), panel.border = element_rect(fill = NA, colour = "#42484B", linewidth = .32), axis.ticks = element_line(linewidth = .3),
  axis.text = element_text(size = 8.2, colour = "#222222"), axis.title = element_text(size = 8.5),
  plot.title = element_text(size = 9.2, face = "bold"), plot.subtitle = element_text(size = 7.8), plot.title.position = "plot",
  legend.position = "bottom", legend.title = element_blank(), legend.text = element_text(size = 8),
  plot.margin = margin(5, 5, 5, 3), plot.tag = element_text(size = 11, face = "bold")
)
dodge <- position_dodge(width = .48)
p_a <- ggplot(sd_a, aes(x = mean_delta_RMSE, y = group, colour = model)) +
  geom_vline(xintercept = 0, linewidth = .35, colour = "#777777", linetype = "dashed") +
  geom_linerange(aes(xmin = min_fold_delta_RMSE, xmax = max_fold_delta_RMSE), position = dodge, linewidth = .55) +
  geom_point(data = fd_a, aes(x = delta_RMSE, group = model), position = dodge, size = 1.2, alpha = .55) +
  geom_point(position = dodge, size = 2.1) +
  scale_color_manual(values = colors) +
  scale_y_discrete(labels = labels) +
  labs(
    title = "a   Covariate groups", subtitle = "1 predictor in RF and 15 in MLO-RF",
    x = "ΔRMSE (pH units)", y = NULL
  ) +
  common_theme
p_b <- ggplot(sd_b, aes(x = mean_delta_RMSE, y = group)) +
  geom_vline(xintercept = 0, linewidth = .35, colour = "#777777", linetype = "dashed") +
  geom_linerange(aes(xmin = min_fold_delta_RMSE, xmax = max_fold_delta_RMSE), linewidth = .55, colour = colors[["MLO-RF"]]) +
  geom_point(data = fd_b, aes(x = delta_RMSE), size = 1.2, alpha = .55, colour = colors[["MLO-RF"]]) +
  geom_point(size = 2.1, colour = colors[["MLO-RF"]]) +
  scale_y_discrete(labels = function(z) z) +
  labs(
    title = "b   MOSI radii", subtitle = "22 predictors per radius in MLO-RF",
    x = "ΔRMSE (pH units)", y = "Radius in the seven-scale model (m)"
  ) +
  common_theme +
  theme(legend.position = "none")

previous_theme <- theme_update(legend.position = "bottom")
figure <- p_a + p_b + plot_layout(widths = c(1.38, 1), guides = "collect")
save_figure(figure, "Fig-10-RF-Covariate-and-Radius-Reliance", 159, 119)
theme_set(previous_theme)

# 9. Figure 11. Plot predictive R² (a) and RMSE (b) for fixed and adaptive RF.
# Panels (c,d) normalise the difference by the absolute value at the 100 m increment.
reference_panel_theme <- function() {
  theme_classic(base_size = 8.5, base_family = figure_font) +
    theme(
      plot.title = element_text(size = 9.2, face = "bold"),
      axis.title = element_text(size = 8.5), axis.text = element_text(size = 8, colour = "#222222"),
      legend.title = element_text(size = 8), legend.text = element_text(size = 7.5),
      axis.line = element_blank(), panel.border = element_rect(fill = NA, colour = "#42484B", linewidth = .32), axis.ticks = element_line(linewidth = .3),
      plot.margin = margin(4, 4, 4, 4)
    )
}
reference_sensitivity_panels <- function(candidates, adaptive, schemes, protocol) {
  selected_schemes <- schemes[2:3]
  increments <- c(50, 100, 150, 250, 500)
  fixed <- candidates[candidates$family == "RF" & candidates$step_m > 0 & candidates$scheme %in% selected_schemes, ]
  fixed <- fixed[order(match(fixed$scheme, selected_schemes), fixed$step_m), ]
  stopifnot(nrow(fixed) == 10L, setequal(fixed$step_m, increments))
  adaptive <- adaptive[match(selected_schemes, adaptive$scheme), ]
  absolute <- rbind(
    data.frame(
      scheme = fixed$scheme, step_m = fixed$step_m, kind = "Fixed scale",
      RMSE = fixed$RMSE, R2_predictive = fixed$R2_predictive
    ),
    data.frame(
      scheme = adaptive$scheme, step_m = NA_real_, kind = "Adaptive scale",
      RMSE = adaptive$RMSE, R2_predictive = adaptive$R2_predictive
    )
  )
  absolute$plot_x <- ifelse(is.na(absolute$step_m), 6.3, match(absolute$step_m, increments))
  absolute$protocol <- factor(unname(protocol[absolute$scheme]), levels = rev(unname(protocol[selected_schemes])))
  long <- do.call(rbind, lapply(c("R2_predictive", "RMSE"), function(m) {
    z <- absolute
    z$value <- z[[m]]
    z$metric <- m
    z
  }))
  change <- do.call(rbind, lapply(selected_schemes, function(s) {
    z <- fixed[fixed$scheme == s, ]
    base <- z[z$step_m == 100, ]
    stopifnot(nrow(base) == 1L, abs(base$R2_predictive) > 0, base$RMSE > 0)
    do.call(rbind, lapply(c("R2_predictive", "RMSE"), function(m) {
      denominator <- if (m == "R2_predictive") abs(base[[m]]) else base[[m]]
      data.frame(
        scheme = s, step_m = z$step_m, n_buffers = 7L, max_radius_m = 7 * z$step_m,
        metric = m, value = z[[m]], baseline_increment_m = 100, baseline_value = base[[m]],
        denominator = denominator, change_percent = 100 * (z[[m]] - base[[m]]) / denominator
      )
    }))
  }))
  change$protocol <- factor(unname(protocol[change$scheme]), levels = unname(protocol[selected_schemes]))
  change$setting <- factor(paste0(change$step_m), levels = as.character(increments))
  change$metric_label <- factor(change$metric,
    levels = c("R2_predictive", "RMSE"),
    labels = c("Normalised R² change", "RMSE change")
  )
  heatmap <- function(metric, title, legend) {
    z <- long[long$metric == metric, ]
    ggplot(z, aes(plot_x, protocol, fill = value)) +
      geom_tile(colour = "white", linewidth = .4, width = .94, height = .93) +
      geom_tile(
        data = z[z$kind == "Adaptive scale", ], fill = NA, colour = "grey30",
        linetype = "dashed", linewidth = .35, width = .94, height = .93
      ) +
      geom_text(aes(label = sprintf("%.3f", value)), size = 2.5, colour = "black") +
      scale_fill_gradientn(
        colours = c("#2A9D8F", "#F7F7F7", "#F4A261"), name = legend,
        breaks = if (metric == "R2_predictive") c(-.1, 0, .2, .4) else c(1, 1.2, 1.4)
      ) +
      scale_x_continuous(
        breaks = c(1:5, 6.3), labels = c(as.character(increments), "Adaptive*"),
        limits = c(.4, 6.9), expand = c(0, 0)
      ) +
      scale_y_discrete(expand = expansion(add = .12)) +
      labs(x = "Radius increment (m)", y = NULL, title = title) +
      reference_panel_theme() +
      theme(
        axis.text.x = element_text(size = 7.3), legend.position = "bottom", legend.key.height = grid::unit(3, "mm"),
        legend.key.width = grid::unit(2.5, "mm"), legend.margin = margin(0, 0, 0, 0)
      ) +
      guides(fill = guide_colourbar(direction = "horizontal", title.position = "left", barheight = grid::unit(2.5, "mm"), barwidth = grid::unit(30, "mm")))
  }
  r2 <- heatmap("R2_predictive", "(a)  Predictive R²", expression(R[pred]^2))
  rmse <- heatmap("RMSE", "(b)  RMSE (pH units)", "RMSE")
  rmse <- rmse + theme(axis.text.y = element_blank(), axis.ticks.y = element_blank())
  trend <- ggplot(change, aes(setting, change_percent, colour = metric_label, group = metric_label)) +
    geom_hline(yintercept = 0, colour = "grey50", linetype = "dashed", linewidth = .3) +
    geom_line(linewidth = .45) +
    geom_point(size = 1.8) +
    scale_colour_manual(values = c("Normalised R² change" = "#F8766D", "RMSE change" = "#00BFC4")) +
    facet_wrap(~protocol, nrow = 1, scales = "free_y",
               labeller = as_labeller(c("Grid groups" = "(c)  Grid groups",
                                       "Spatial blocks" = "(d)  Spatial blocks"))) +
    labs(
      x = "Radius increment (m)", y = "Change (%)",
      colour = NULL
    ) +
    reference_panel_theme() +
    theme(
      legend.position = "bottom", strip.background = element_blank(),
      strip.text = element_text(size = 9.2, face = "bold", hjust = 0), legend.margin = margin(0, 0, 0, 0)
    )
  upper <- r2 + rmse + plot_layout(widths = c(1.14, 1))
  plot <- upper / trend + plot_layout(heights = c(1.1, 1.25))
  plot
}

# Use the fixed and adaptive RF estimates from Table 4.
scale_table <- fread(file.path(tab, "Table_4_scale_and_selection.csv"))
rf_rows <- scale_table[procedure %in% c("Fixed MLO-RF", "Adaptive RF")]
protocol <- setNames(c("Random sites", "Grid groups", "Spatial blocks"), protocols)
as_long <- function(prefix, design) {
  data.frame(scheme = design, family = "RF", step_m = as.integer(replace(rf_rows$increment_m, rf_rows$procedure == "Adaptive RF", NA)),
             procedure = rf_rows$procedure,
             RMSE = rf_rows[[paste0(prefix, "_RMSE")]],
             R2_predictive = rf_rows[[paste0(prefix, "_R2_predictive")]])
}
rf_scales <- rbind(as_long("grouped", protocols[2]), as_long("spatial", protocols[3]))
candidates <- subset(rf_scales, procedure == "Fixed MLO-RF")
adaptive <- subset(rf_scales, procedure == "Adaptive RF")
sensitivity <- reference_sensitivity_panels(candidates, adaptive, protocols, protocol)
save_figure(sensitivity, "Fig-11-Radius-Increment-Sensitivity", 159, 148)

# 10. Figure 12. Map revised focal Cubist (a), MLO-Cubist (b) and the selected model (c).
grid_values <- fread(file.path(results, "grid_predictions.csv"))
deployment <- fread(file.path(results, "cv_tuning.csv"))[scheme == "deployment_spatial" & fold == 0L]
winner <- deployment[order(inner_RMSE_mean, candidate_id)][1]
models <- c("revised.Cubist.raw", "revised.Cubist.MLO100m", winner$candidate_id)
g <- grid_values[match(grids$grid_id, grid_values$grid_id)]
stopifnot(all(models %in% names(g)), nrow(grid_values) == nrow(grids),
          !anyDuplicated(grid_values$grid_id), identical(g$grid_id, grids$grid_id),
          max(abs(g$x - grids$x), abs(g$y - grids$y)) < 1e-7)
selected_label <- if (winner$input == "raw") paste("raw", winner$family) else paste0("MLO-", winner$family)
labels <- c("a  Raw Cubist", "b  MLO-Cubist", paste("c  Selected", selected_label))
d <- rbindlist(lapply(seq_along(models), function(i) {
  data.table(x = g$x, y = g$y, pH = g[[models[i]]], panel = labels[i])
}))
d[, panel := factor(panel, levels = labels)]
stopifnot(all(is.finite(d$pH)))
# All three maps use the same pH scale.
limits <- range(c(2.7, 12.7, floor(min(d$pH) * 10) / 10, ceiling(max(d$pH) * 10) / 10))
p <- ggplot(d, aes(x / 1000, y / 1000, fill = pH)) +
  geom_raster(interpolate = FALSE) +
  facet_wrap(vars(panel), ncol = 3) +
  scale_x_continuous(breaks = c(339, 341, 343), expand = c(0, 0)) +
  scale_y_continuous(
    breaks = c(6364, 6366, 6368, 6370),
    labels = function(v) format(v, scientific = FALSE, trim = TRUE), expand = c(0, 0)
  ) +
  coord_fixed(expand = FALSE) +
  scale_fill_viridis_c(option = "C", limits = limits, breaks = seq(ceiling(limits[1]), floor(limits[2])), name = "Predicted pH") +
  labs(x = "Easting (km)", y = "Northing (km)") +
  guides(fill = guide_colourbar(
    title.position = "top", title.hjust = .5,
    barwidth = grid::unit(82, "mm"), barheight = grid::unit(3.2, "mm"), ticks = TRUE
  )) +
  theme_classic(base_family = figure_font, base_size = 8.5) +
  theme(
    strip.background = element_blank(), strip.text = element_text(face = "bold", size = 9.2, hjust = .02, margin = margin(b = 4)),
    panel.spacing.x = grid::unit(3, "mm"), axis.text = element_text(size = 8, colour = "black"),
    axis.line = element_blank(), panel.border = element_rect(fill = NA, colour = "#42484B", linewidth = .32), axis.ticks = element_line(linewidth = .28), axis.ticks.length = grid::unit(1, "mm"),
    axis.title = element_text(size = 9), legend.position = "bottom", legend.title = element_text(size = 8.5),
    legend.text = element_text(size = 8), legend.margin = margin(0, 0, 0, 0), legend.box.margin = margin(2, 0, 0, 0),
    plot.margin = margin(3, 2, 2, 2)
  )
save_figure(p, "Fig-12-Subsoil-pH-Prediction-Maps", 159, 82)
