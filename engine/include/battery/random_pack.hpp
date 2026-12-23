#pragma once
#include <cstdint>
#include <memory>
#include <vector>

#include "battery/pack.hpp"

namespace battery {

// Draws the same numbers on every computer, which std::normal_distribution does not promise.
class Random {
 public:
  explicit Random(std::uint64_t seed) : state_(seed) {}
  double uniform();  // from 0 to 1
  double normal();
  int below(int count) { return int(uniform() * count); }

 private:
  std::uint64_t state_;
};

// One pack as it might leave the factory: every cell a little different, the materials not quite as
// promised, and any cells may be the ones that fail.
struct RandomPack {
  PackDesign design;
  std::vector<CellVariation> cells;
  std::vector<int> failing;
  // The shared numbers as multiples of their usual value, to see which of them matter.
  double flame = 1, filler_conductivity = 1, filler_heat = 1, cooling = 1;
};
RandomPack drawPack(const PackDesign& design, std::uint64_t seed, int failures = 1);

// Peak temperatures of 14 published tests of 5 Ah nickel-rich 21700 cells, in C.
const std::vector<double>& measuredPeaks();

// Burns one random pack to the end.
Pack burnRandomPack(const RandomPack& pack, std::shared_ptr<const Chemistry> chemistry,
                    const Mesh& mesh = {3, 8, 3}, double limit_seconds = 7200);

}  // namespace battery
