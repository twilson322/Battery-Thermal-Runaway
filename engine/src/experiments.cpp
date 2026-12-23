#include "battery/experiments.hpp"

#include <algorithm>
#include <set>

namespace battery {
namespace {

PackDesign loneCell(double air_celsius) {
  PackDesign design;
  design.columns = design.rows = 1;
  design.plate_transfer = 0;
  design.still_air = true;
  design.air_temperature = air_celsius + kZeroCelsius;
  return design;
}

std::shared_ptr<const Chemistry> nickel() {
  static const std::shared_ptr<const Chemistry> chemistry = makeNickelChemistry();
  return chemistry;
}
}  // namespace

const std::vector<HeaterTest>& heaterTests() {
  // Chen and others measured how much of the heater's power reaches the cell. The second group used
  // the same kind of wire, so it gets the same share.
  constexpr double kPatchShare = 0.745, kWireShare = 0.722;
  static const std::vector<HeaterTest> tests = {
      {"Chen", 20.74 * kPatchShare, 28.7, 14.6, true, 937.8},
      {"Chen", 20.86 * kPatchShare, 9.6, 9.1, true, 1063.4},
      {"Chen", 20.92 * kPatchShare, 11.0, 9.9, true, 1078.4},
      {"Chen", 20.20 * kWireShare, 11.7, 9.9, false, 1219.0},
      {"Shelke", 30.66 * kWireShare, 20, 20, false, 524.4},
      {"Shelke", 40.46 * kWireShare, 20, 20, false, 351.4},
      {"Shelke", 59.85 * kWireShare, 20, 20, false, 260.2},
      {"Shelke", 92.14 * kWireShare, 20, 20, false, 171.2},
      {"Shelke", 101.05 * kWireShare, 20, 20, false, 107.0}};
  return tests;
}

double secondsToFire(const HeaterTest& test, const Mesh& mesh) {
  const CellDesign cell;
  Pack pack(loneCell(test.air), cell, nickel(), mesh);
  Start start;
  start.trigger = Trigger::kHeater;
  start.heater_power = test.power;
  if (test.patch) {
    // The square patch reaches around three quarters of the cell and covers its middle.
    start.patch = {0, 3 * mesh.sectors / 4, mesh.layers / 4, mesh.layers - mesh.layers / 4};
  }
  pack.ignite(start);
  constexpr double kGiveUp = 4000;
  while (pack.result(0).burnt_at < 0 && pack.time() < kGiveUp) {
    pack.advance(1);
  }
  // A cell that starts warmer than the air is ahead by the time the heater would have needed.
  const double head_start =
      (test.cell_start - test.air) * cell.mass * cell.heat_capacity / test.power;
  return pack.result(0).burnt_at - head_start;
}

const std::vector<PairTest>& pairTests() {
  static const std::vector<PairTest> tests = {
      {1.0, 0.002, true, 109, 546.6}, {1.0, 0.004, false, -1, 140.1},
      {1.0, 0.006, false, -1, 56.3},  {0.8, 0.002, true, 145, 587.6},
      {0.5, 0.002, false, -1, 105.5}, {0.3, 0.002, false, -1, 70.7}};
  return tests;
}

PairResult burnPair(const PairTest& test, const Mesh& mesh) {
  PackDesign design = loneCell(20);
  design.columns = 2;
  design.spacing = test.spacing;
  design.charge = test.charge;
  design.strip_width = 0;
  design.tray_conductivity = 0;
  Pack pack(design, CellDesign{}, nickel(), mesh);
  Start start;
  start.trigger = Trigger::kHeater;
  start.heater_power = 30;  // W, so that the first cell burns after 6 minutes as it did in the test
  pack.ignite(start);
  while (pack.result(0).burnt_at < 0) {
    pack.advance(1);
  }
  const double first = pack.result(0).burnt_at;
  constexpr double kWatch = 900;  // s
  while (pack.time() < first + kWatch && pack.result(1).burnt_at < 0) {
    pack.advance(1);
  }
  const double second = pack.result(1).burnt_at;
  return {second < 0 ? -1 : second - first, pack.result(1).hottest - kZeroCelsius};
}

const std::vector<StackTest>& stackTests() {
  const auto stack = [](double charge, double plate_mm, const Metal& metal) {
    StackDesign design;
    design.charge = charge;
    design.plate_thickness = plate_mm / 1000;
    design.plate = metal;
    return design;
  };
  static const std::vector<StackTest> tests = {
      {"Full, no plates", stack(1, 0, kAluminum), 5, 650},
      {"Full, 0.8 mm aluminum", stack(1, 0.8, kAluminum), 5, 620},
      {"Full, 0.8 mm copper", stack(1, 0.8, kCopper), 5, 600},
      {"Full, 1.6 mm aluminum", stack(1, 1.6, kAluminum), 2, 0},
      {"Full, 1.6 mm copper", stack(1, 1.6, kCopper), 2, 0},
      {"Full, 3.2 mm aluminum", stack(1, 3.2, kAluminum), 1, 0},
      {"Full, 3.2 mm copper", stack(1, 3.2, kCopper), 1, 0},
      {"80% charged, no plates", stack(0.8, 0, kAluminum), 0, 560},  // 2 of 4 stacks burned
      {"75% charged, no plates", stack(0.75, 0, kAluminum), 2, 0},
      {"50% charged, no plates", stack(0.5, 0, kAluminum), 1, 0}};
  return tests;
}

std::vector<std::pair<int, int>> differentPairs(int columns, int rows) {
  const int cells = columns * rows;
  const auto mirrored = [&](int cell, bool sideways, bool upright) {
    const int column = cell % columns;
    const int row = cell / columns;
    return (upright ? rows - 1 - row : row) * columns + (sideways ? columns - 1 - column : column);
  };
  std::set<std::pair<int, int>> pairs;
  for (int first = 0; first < cells; ++first) {
    for (int second = first + 1; second < cells; ++second) {
      std::pair<int, int> smallest = {first, second};
      for (const bool sideways : {false, true}) {
        for (const bool upright : {false, true}) {
          const auto [low, high] = std::minmax(
              {mirrored(first, sideways, upright), mirrored(second, sideways, upright)});
          smallest = std::min(smallest, {low, high});
        }
      }
      pairs.insert(smallest);
    }
  }
  return {pairs.begin(), pairs.end()};
}

double secondsInOven(double oven_celsius, const Mesh& mesh) {
  Pack pack(loneCell(oven_celsius), CellDesign{}, nickel(), mesh);
  pack.setTemperature(25 + kZeroCelsius);
  constexpr double kLongest = 6 * 3600;
  while (pack.result(0).burnt_at < 0 && pack.time() < kLongest) {
    pack.advance(10);
  }
  return pack.result(0).burnt_at;
}

}  // namespace battery
