#pragma once

#include <algorithm>
#include <chrono>
#include <limits>
#include <string>
#include <vector>

class Timer {
 public:
  double elapsed() const { return std::chrono::duration<double>(Clock::now() - start_).count(); }
  void reset() { start_ = Clock::now(); }

 private:
  using Clock = std::chrono::steady_clock;
  Clock::time_point start_ = Clock::now();
};

// Time spent in a task, in seconds: sum over the batches, and the fastest batch, which is less sensitive to other
// processes on the machine.
struct Task {
  std::string name;
  double total = 0;
  double best = std::numeric_limits<double>::infinity();
  void add(double seconds) {
    total += seconds;
    best = std::min(best, seconds);
  }
};
