#include "battery/random_pack.hpp"

#include <algorithm>
#include <cmath>

namespace battery {

double Random::uniform() {
  state_ += 0x9E3779B97F4A7C15ULL;
  std::uint64_t mixed = state_;
  mixed = (mixed ^ (mixed >> 30)) * 0xBF58476D1CE4E5B9ULL;
  mixed = (mixed ^ (mixed >> 27)) * 0x94D049BB133111EBULL;
  mixed ^= mixed >> 31;
  return double(mixed >> 11) * 0x1.0p-53;
}

double Random::normal() {
  constexpr double kTwoPi = 6.28318530717958647692;
  const double radius = std::sqrt(-2 * std::log(1 - uniform()));
  return radius * std::cos(kTwoPi * uniform());
}

const std::vector<double>& measuredPeaks() {
  static const std::vector<double> peaks = {
      762.1, 710.7, 583.5, 646.9, 707.3, 517.9,                 // Chen and others, 2020
      798.9, 741.4, 755.1, 738.1, 655.0, 695.0, 807.5, 717.4};  // Shelke and others, 2022
  return peaks;
}

RandomPack drawPack(const PackDesign& design, std::uint64_t seed, int failures) {
  // What the usual cell reaches in a calorimeter, and where its main reaction takes over.
  constexpr double kUsualPeak = 762.1;
  constexpr double kMainFrom = 143;
  // Two of the published cells began to heat themselves 5 K apart, which is a factor of 1.8 in
  // speed.
  constexpr double kSpeedSpread = 0.3;
  // The fit misses the warming in the tests by about this share.
  constexpr double kFlameSpread = 0.2;
  // Between the least and the most that cells of this type threw out in tests.
  constexpr double kLeastLost = 0.44, kMostLost = 0.79;
  constexpr double kFillerSpread = 0.15;
  constexpr double kCoolingSpread = 0.3;

  Random random(seed);
  const auto around = [&](double spread) { return std::exp(spread * random.normal()); };
  RandomPack pack;
  pack.design = design;
  pack.flame = around(kFlameSpread);
  pack.filler_conductivity = around(kFillerSpread);
  pack.filler_heat = around(kFillerSpread);
  pack.cooling = around(kCoolingSpread);
  pack.design.outburst_catch *= pack.flame;
  pack.design.filler.conductivity *= pack.filler_conductivity;
  pack.design.filler.conductivity_growth *= pack.filler_conductivity;
  pack.design.filler.heat_per_volume *= pack.filler_heat;
  pack.design.plate_transfer *= pack.cooling;

  if (design.lost_mass > 0) {
    pack.design.lost_mass = kLeastLost + (kMostLost - kLeastLost) * random.uniform();
  }

  const int count = design.columns * design.rows;
  for (int cell = 0; cell < count; ++cell) {
    const double peak = measuredPeaks()[random.below(int(measuredPeaks().size()))];
    pack.cells.push_back({(peak - kMainFrom) / (kUsualPeak - kMainFrom), around(kSpeedSpread)});
  }
  while (int(pack.failing.size()) < failures) {
    const int cell = random.below(count);
    if (std::find(pack.failing.begin(), pack.failing.end(), cell) == pack.failing.end()) {
      pack.failing.push_back(cell);
    }
  }
  return pack;
}

Pack burnRandomPack(const RandomPack& pack, std::shared_ptr<const Chemistry> chemistry,
                    const Mesh& mesh, double limit_seconds) {
  Pack burning(pack.design, CellDesign{}, std::move(chemistry), mesh, pack.cells);
  for (const int cell : pack.failing) {
    burning.ignite(shortIn(cell));
  }
  runToEnd(burning, limit_seconds);
  return burning;
}

}  // namespace battery
