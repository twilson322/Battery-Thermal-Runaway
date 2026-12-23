#pragma once
#include <memory>
#include <string>
#include <utility>
#include <vector>

#include "battery/pack.hpp"
#include "battery/stack.hpp"

namespace battery {

// Published tests of single cells that were heated until they burned.
struct HeaterTest {
  std::string source;
  double power;            // W that reach the cell
  double cell_start, air;  // C
  bool patch;              // a patch on one side, otherwise a wire all around
  double measured_seconds;
};
const std::vector<HeaterTest>& heaterTests();
double secondsToFire(const HeaterTest& test, const Mesh& mesh = {});

// Published tests with a burning cell next to a second one (Chen Long and others, 2023).
struct PairTest {
  double charge, spacing;  // share, m
  bool measured_spread;
  double measured_seconds;  // between the two fires, -1 without a second one
  double measured_peak;     // C, of the second cell
};
struct PairResult {
  double seconds = -1, peak = 0;  // C
};
const std::vector<PairTest>& pairTests();
PairResult burnPair(const PairTest& test, const Mesh& mesh = {});

// Published stacks of five flat cells (Torres-Castro and others, 2020).
struct StackTest {
  std::string name;
  StackDesign design;
  int measured_burnt;    // cells, of five
  double measured_peak;  // C, 0 if not reported
};
const std::vector<StackTest>& stackTests();

// The pairs of cells that can fail together, leaving out mirror images of one another.
std::vector<std::pair<int, int>> differentPairs(int columns, int rows);

// Whether a cell burns in an oven, and after how many seconds. -1 if it never does.
double secondsInOven(double oven_celsius, const Mesh& mesh = {3, 4, 3});

}  // namespace battery
