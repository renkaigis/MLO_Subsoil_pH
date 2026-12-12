// Signed MOSI at soil profiles and prediction cell centres (Figure 7).
#include <Rcpp.h>
#include <algorithm>
#include <cmath>
#include <utility>
#include <vector>

// [[Rcpp::export]]
Rcpp::NumericMatrix mosi_indexed_cpp(Rcpp::NumericMatrix targets, Rcpp::NumericMatrix centres,
                                     Rcpp::NumericMatrix values, Rcpp::NumericVector radii) {
  const int cells = centres.nrow(), layers = values.ncol(), scales = radii.size();
  if (scales == 0 || cells == 0 || values.nrow() != cells ||
      centres.ncol() != 2 || targets.ncol() != 2) {
    Rcpp::stop("Check the grid dimensions, target coordinates and radii.");
  }
  for (int r = 0; r < scales; ++r) {
    if (!R_FINITE(radii[r]) || radii[r] <= 0 || (r > 0 && radii[r] <= radii[r - 1])) {
      Rcpp::stop("Radii must be positive and strictly increasing.");
    }
  }

  // 1. Group grid centres into square tiles as wide as the largest radius.
  const double width = radii[scales - 1];
  const Rcpp::NumericVector east = centres(Rcpp::_, 0), north = centres(Rcpp::_, 1);
  const double xmin = Rcpp::min(east), ymin = Rcpp::min(north);
  const int nx = 1 + static_cast<int>(std::floor((Rcpp::max(east) - xmin) / width));
  const int ny = 1 + static_cast<int>(std::floor((Rcpp::max(north) - ymin) / width));
  auto tile = [width](double value, double origin) {
    return static_cast<int>(std::floor((value - origin) / width));
  };
  std::vector<std::vector<int>> tiles(nx * ny);
  for (int j = 0; j < cells; ++j) {
    tiles[tile(east[j], xmin) + nx * tile(north[j], ymin)].push_back(j);
  }

  // 2. Search the target tile and its eight neighbours for cells inside the disc.
  Rcpp::NumericMatrix result(targets.nrow(), layers * 2 * scales);
  for (int i = 0; i < targets.nrow(); ++i) {
    if (i % 500 == 0) Rcpp::checkUserInterrupt();
    const double x = targets(i, 0), y = targets(i, 1);
    const int tx = tile(x, xmin), ty = tile(y, ymin);
    std::vector<std::pair<double, int>> nearby;
    for (int row = std::max(0, ty - 1); row <= std::min(ny - 1, ty + 1); ++row) {
      for (int col = std::max(0, tx - 1); col <= std::min(nx - 1, tx + 1); ++col) {
        for (const int j : tiles[col + nx * row]) {
          const double dx = east[j] - x, dy = north[j] - y;
          const double distance2 = dx * dx + dy * dy;
          if (distance2 < width * width) nearby.emplace_back(distance2, j);
        }
      }
    }
    // 3. Include all centres strictly closer than each radius, including the focal centre.
    std::sort(nearby.begin(), nearby.end());
    std::vector<size_t> end(scales);
    size_t inside = 0;
    for (int r = 0; r < scales; ++r) {
      const double squared = radii[r] * radii[r];
      while (inside < nearby.size() && nearby[inside].first < squared) ++inside;
      end[r] = inside;
    }

    // 4. Update the local mean and sample variance as each disc expands.
    for (int v = 0; v < layers; ++v) {
      std::vector<double> local(nearby.size());
      for (size_t j = 0; j < nearby.size(); ++j) local[j] = values(nearby[j].second, v);
      int n = 0;
      double mean = 0, sum_sq = 0;
      size_t start = 0;
      for (int r = 0; r < scales; ++r) {
        for (size_t j = start; j < end[r]; ++j) {
          if (!R_FINITE(local[j])) continue;
          ++n;
          const double delta = local[j] - mean;
          mean += delta / n;
          sum_sq += delta * (local[j] - mean);
        }
        start = end[r];
        if (n < 2 || sum_sq <= 0) continue;  // Both sums remain zero.
        const double sd = std::sqrt(sum_sq / (n - 1));

        // 5. Recalculate z for the entire disc and sum each tail with its sign.
        double upper = 0, lower = 0;
        for (size_t j = 0; j < end[r]; ++j) {
          if (!R_FINITE(local[j])) continue;
          const double z = (local[j] - mean) / sd;
          if (z > 2) upper += z;
          if (z < -2) lower += z;
        }
        // For each covariate, store all positive sums before the negative sums.
        result(i, v * 2 * scales + r) = upper;
        result(i, v * 2 * scales + scales + r) = lower;
      }
    }
  }
  return result;
}
