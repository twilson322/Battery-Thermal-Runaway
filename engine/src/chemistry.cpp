#include "battery/chemistry.hpp"

#include <algorithm>
#include <cmath>

namespace battery {

double Arrhenius::rate(double temperature) const {
  return frequency * std::exp(-activation_energy / (kGasConstant * temperature));
}

namespace {

// What is left of a reactant after a reaction of the given order. Exact while the rate is constant.
double leftAfter(double left, double rate_times_seconds, double order) {
  if (order == 1) {
    return left * std::exp(-rate_times_seconds);
  }
  if (left <= 0) {
    return 0;
  }
  const double power = order - 1;
  return std::pow(std::pow(left, -power) + power * rate_times_seconds, -1 / power);
}

class NickelChemistry : public Chemistry {
 public:
  explicit NickelChemistry(const NickelRates& rates) : rates_(rates) {}

  Progress start(double charge) const override { return {1, 1, charge}; }

  double react(double temperature, double seconds, Progress& progress) const override {
    auto& [early_left, main_left, charge, unused_a, unused_b] = progress;
    const double early = leftAfter(early_left, rates_.early.rate(temperature) * seconds, 1);
    double heat = (early_left - early) * rates_.early_heat;
    early_left = early;
    const double main =
        leftAfter(main_left, rates_.main.rate(temperature) * seconds, rates_.main_order);
    heat += (main_left - main) * rates_.main_heat * charge;
    main_left = main;
    return heat;
  }

  double remainingHeat(const Progress& progress) const override {
    return progress[0] * rates_.early_heat + progress[1] * progress[2] * rates_.main_heat;
  }

  double burnt(const Progress& progress) const override { return 1 - progress[1]; }

 private:
  NickelRates rates_;
};

class CobaltChemistry : public Chemistry {
 public:
  explicit CobaltChemistry(const CobaltRates& rates) : rates_(rates) {}

  Progress start(double charge) const override {
    // Only the lithium that charging moved can react, so a half-charged cell holds half the fuel.
    return {rates_.film_start, rates_.anode_start * charge, rates_.cathode_start, 1, charge};
  }

  double react(double temperature, double seconds, Progress& progress) const override {
    auto& [film, anode, converted, electrolyte, charge] = progress;
    const double film_thickness = rates_.film_growth + rates_.anode_start * charge - anode;
    const double film_left = film * std::exp(-rates_.film.rate(temperature) * seconds);
    const double blocked = std::exp(-film_thickness / rates_.film_growth);
    const double shorting = temperature > rates_.sheet_melts ? 1 / rates_.short_seconds : 0;
    const double anode_left =
        anode * std::exp(-(blocked * rates_.anode.rate(temperature) + shorting) * seconds);
    const double growth = std::exp(std::min(kFastest, rates_.cathode.rate(temperature) * seconds));
    const double converted_next = converted * growth / (1 + converted * (growth - 1));
    const double electrolyte_left =
        electrolyte * std::exp(-rates_.electrolyte.rate(temperature) * seconds);

    const double before = remainingHeat(progress);
    film = film_left;
    anode = anode_left;
    converted = converted_next;
    electrolyte = electrolyte_left;
    return before - remainingHeat(progress);
  }

  double remainingHeat(const Progress& progress) const override {
    const auto& [film, anode, converted, electrolyte, charge] = progress;
    const double per_volume =
        rates_.carbon * (film * rates_.film_heat + anode * rates_.anode_heat) +
        rates_.cathode_mass * rates_.cathode_heat * charge * (1 - converted) +
        rates_.electrolyte_mass * rates_.electrolyte_heat * electrolyte;
    return per_volume / rates_.density;
  }

  double burnt(const Progress& progress) const override {
    return (progress[2] - rates_.cathode_start) / (1 - rates_.cathode_start);
  }

 private:
  static constexpr double kFastest = 600;  // keeps the growth factor below the largest number

  CobaltRates rates_;
};
}  // namespace

std::unique_ptr<Chemistry> makeNickelChemistry(const NickelRates& rates) {
  return std::make_unique<NickelChemistry>(rates);
}
std::unique_ptr<Chemistry> makeCobaltChemistry(const CobaltRates& rates) {
  return std::make_unique<CobaltChemistry>(rates);
}

}  // namespace battery
