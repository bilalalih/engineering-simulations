#pragma once
#include <cstdint>

struct SimClock {
  double t = 0.0;
  double dt = 0.001;
  std::uint64_t step = 0;

  SimClock() = default;
  explicit SimClock(double dt_): t(0.0), dt(dt_), step(0) {}

  void tick() {
    t += dt;
    ++step;
  }
};
