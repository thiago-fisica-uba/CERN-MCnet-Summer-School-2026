#pragma once

#include <cstddef>
#include <fstream>
#include <iomanip>
#include <string>
#include <vector>

#include "portability.h"

struct Axis {
  double low, high;
  int n_bins;
  // Bin of x. Values outside the range go to an extra bin with index n_bins.
  HOST_DEVICE int bin(double x) const {
    const double position = (x - low) / (high - low) * n_bins;
    return position >= 0 && position < n_bins ? static_cast<int>(position) : n_bins;
  }
};

struct Histogram {
  Axis axis;
  std::vector<double> sumw, sumw2;

  explicit Histogram(Axis a) : axis(a), sumw(a.n_bins + 1), sumw2(a.n_bins + 1) {}

  void add(int bin, double w, double w2) {
    sumw[bin] += w;
    sumw2[bin] += w2;
  }

  // The last line holds the entries outside the range.
  void write(const std::string& path) const {
    std::ofstream out(path);
    out << "low,high,sumw,sumw2\n" << std::setprecision(17);
    const double width = (axis.high - axis.low) / axis.n_bins;
    for (int i = 0; i < axis.n_bins; ++i)
      out << axis.low + i * width << ',' << axis.low + (i + 1) * width << ',' << sumw[i] << ',' << sumw2[i] << '\n';
    out << "nan,nan," << sumw.back() << ',' << sumw2.back() << '\n';
  }
};
