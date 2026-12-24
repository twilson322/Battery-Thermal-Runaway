#include <chrono>
#include <cmath>
#include <cstdio>
#include <functional>
#include <string>
#include <vector>

#include "battery/experiments.hpp"
#include "battery/random_pack.hpp"

using namespace battery;

namespace {
bool passed = true;

void check(bool condition, const char* what, double value) {
  if (!condition) {
    std::printf("    %s (%g)\n", what, value);
    passed = false;
  }
}

std::shared_ptr<const Chemistry> nickel() {
  return makeNickelChemistry();
}

Pack burningPack(PackDesign design, const Mesh& mesh = {3, 8, 3}) {
  Pack pack(design, CellDesign{}, nickel(), mesh);
  pack.ignite(shortIn(8));
  return pack;
}

// A chemistry that never reacts leaves pure heat flow to test.
class Inert : public Chemistry {
 public:
  Progress start(double) const override { return {}; }
  double react(double, double, Progress&) const override { return 0; }
  double remainingHeat(const Progress&) const override { return 0; }
  double burnt(const Progress&) const override { return 0; }
};

void reactionsReleaseTheHeatTheyLose() {
  for (const auto& chemistry : {makeNickelChemistry(), makeCobaltChemistry()}) {
    Progress progress = chemistry->start(1);
    const double before = chemistry->remainingHeat(progress);
    double released = 0;
    for (int step = 0; step < 2000; ++step) {
      released += chemistry->react(400 + 0.3 * step, 0.5, progress);
    }
    const double error = (before - chemistry->remainingHeat(progress) - released) / before;
    check(std::abs(error) < 1e-12, "heat appeared or vanished", error);
    check(released > 0.9 * before, "most of the cell did not react", released / before);
  }
}

void oneLongStepEqualsManyShortOnes() {
  const auto chemistry = makeNickelChemistry();
  Progress once = chemistry->start(1);
  Progress often = once;
  chemistry->react(450, 100, once);
  for (int step = 0; step < 1000; ++step) {
    chemistry->react(450, 0.1, often);
  }
  for (int part = 0; part < 2; ++part) {
    check(std::abs(once[part] - often[part]) < 1e-9, "progress depends on the step",
          once[part] - often[part]);
  }
}

// Heat flow between two cells of a wide pack, solved on a fine grid. Mirror lines run halfway to
// the next row, so a quarter of the space around the pair is enough. In W/(m K) per W/(m K) and K.
double solvedShapeFactor(double radius, double spacing) {
  constexpr int kAcross = 140;
  constexpr int kUp = kAcross / 2;
  const double pitch = 2 * radius + spacing;
  const double width = pitch / kAcross;
  const auto fixedAt = [&](int x, int y) {
    const double up = (y + 0.5) * width;
    const double from_first = std::hypot((x + 0.5) * width, up);
    const double from_second = std::hypot(pitch - (x + 0.5) * width, up);
    return from_first < radius ? 1 : from_second < radius ? 0 : -1;
  };
  std::vector<double> value(kAcross * kUp, 0.5);
  const auto at = [&](int x, int y) -> double& { return value[y * kAcross + x]; };
  for (int sweep = 0; sweep < 6000; ++sweep) {
    for (int y = 0; y < kUp; ++y) {
      for (int x = 0; x < kAcross; ++x) {
        const int fixed = fixedAt(x, y);
        if (fixed >= 0) {
          at(x, y) = fixed;
          continue;
        }
        const double around = at(std::max(x - 1, 0), y) + at(std::min(x + 1, kAcross - 1), y) +
                              at(x, std::max(y - 1, 0)) + at(x, std::min(y + 1, kUp - 1));
        constexpr double kSpeedUp = 1.9;
        at(x, y) += kSpeedUp * (around / 4 - at(x, y));
      }
    }
  }
  double flow = 0;
  for (int y = 0; y < kUp; ++y) {
    flow += at(kAcross / 2 - 1, y) - at(kAcross / 2, y);
  }
  return 2 * flow;
}

void gapBetweenRoundCellsMatchesAFineGrid() {
  for (const double spacing : {0.001, 0.002, 0.004}) {
    PackDesign design;
    design.columns = 2;
    design.rows = 1;
    design.spacing = spacing;
    design.filler = {"block", 0.2, 0, 0, false};
    design.plate_transfer = design.air_transfer = 0;
    design.strip_width = design.tray_conductivity = 0;
    CellDesign even;  // the same temperature everywhere inside each cell
    even.across_layers = even.along_layers = 400;
    even.emissivity = 0;
    Pack pack(design, even, std::make_shared<Inert>(), {2, 16, 1});
    Start start;
    start.trigger = Trigger::kHeater;
    start.heater_power = 5;
    pack.ignite(start);
    pack.advance(6000);
    // Once both cells warm at the same pace, half of the power crosses the gap.
    const double difference = pack.averageTemperature(0) - pack.averageTemperature(1);
    const double measured = 0.5 * start.heater_power / difference;
    const double solved =
        design.filler.conductivity * even.height * solvedShapeFactor(even.radius, spacing);
    check(std::abs(measured / solved - 1) < 0.1, "gap conductance is off", measured / solved - 1);
  }
}

void heatLeavesACellAtTheRightPace() {
  // A cell in moving air cools like a single lump, with a known time constant.
  PackDesign design;
  design.columns = design.rows = 1;
  design.plate_transfer = 0;
  design.air_transfer = 5;
  CellDesign cell;
  cell.emissivity = 0;
  Pack pack(design, cell, std::make_shared<Inert>());
  pack.setTemperature(design.air_temperature + 50);
  const double kPi = 3.14159265358979;
  const double area = 2 * kPi * cell.radius * cell.height + kPi * cell.radius * cell.radius;
  const double constant = cell.mass * cell.heat_capacity / (design.air_transfer * area);
  pack.advance(constant);
  const double left = (pack.averageTemperature(0) - design.air_temperature) / 50;
  check(std::abs(left - std::exp(-1)) < 0.01, "cooling is off", left - std::exp(-1));
}

void allHeatIsAccountedFor() {
  for (const Filler& filler : {air(), plasticFoam(), aerogel()}) {
    Pack pack = burningPack(packWith(filler, 2, true));
    runToEnd(pack);
    check(pack.ledger().error() < 1e-6, "heat went missing", pack.ledger().error());
  }
}

void aMirroredPackBurnsTheSame() {
  PackDesign design;
  const auto burn = [&](int cell) {
    Pack pack(design, CellDesign{}, nickel());
    pack.ignite(shortIn(cell));
    runToEnd(pack);
    return pack;
  };
  const Pack first = burn(0);
  const Pack last = burn(23);
  for (int cell = 0; cell < 24; ++cell) {
    const double apart = first.result(cell).burnt_at - last.result(23 - cell).burnt_at;
    check(std::abs(apart) < 0.5, "the mirror image burns differently", apart);
  }
}

void aFinerMeshGivesTheSameFire() {
  const PackDesign design = packWith(plasticFoam(), 2, false);
  const auto neighbour = [&](const Mesh& mesh) {
    Pack pack = burningPack(design, mesh);
    runToEnd(pack);
    check(pack.burntCells() == 1, "the fire spread", pack.burntCells());
    return pack.result(14).hottest;
  };
  const double apart = neighbour({3, 8, 3}) - neighbour({5, 16, 6});
  check(std::abs(apart) < 5, "neighbour temperature changes with the mesh", apart);
}

// Calorimeter tests of this type of cell found 17% of all heat in the cell itself (Darst and
// others, 2021).
void mostHeatLeavesTheCell() {
  PackDesign design;
  design.columns = design.rows = 1;
  design.plate_transfer = 0;
  Pack pack(design, CellDesign{}, nickel());
  pack.ignite(shortIn(0));
  runToEnd(pack);
  const HeatLedger ledger = pack.ledger();
  const double in_cell = ledger.electrical + ledger.released - ledger.thrown_out;
  const double all = ledger.electrical + ledger.released + ledger.vented;
  check(in_cell / all > 0.17 && in_cell / all < 0.35, "a cell keeps the wrong share", in_cell / all);
}

void theFireJumpsWhereItDidInTests() {
  for (const PairTest& test : pairTests()) {
    const PairResult result = burnPair(test);
    check((result.seconds >= 0) == test.measured_spread, "a pair ends differently", test.spacing);
    if (test.measured_spread) {
      check(std::abs(std::log(result.seconds / test.measured_seconds)) < 0.4,
            "the jump takes the wrong time", result.seconds);
    } else {
      check(std::abs(result.peak - test.measured_peak) < 30, "a peak is off", result.peak);
    }
  }
}

void aCellBetweenTwoFiresBurns() {
  const PackDesign design = packWith(plasticFoam(), 2, false);
  const auto burnt = [&](int first, int second) {
    Pack pack(design, CellDesign{}, nickel());
    pack.ignite(shortIn(first));
    pack.ignite(shortIn(second));
    runToEnd(pack);
    return pack.burntCells();
  };
  check(burnt(8, 9) == 2, "two fires side by side spread", burnt(8, 9));
  check(burnt(8, 10) == 24, "the cell between two fires stayed whole", burnt(8, 10));
}

void pairsLeaveOutMirrorImages() {
  // Of the 276 pairs in 6 by 4 cells, each of the three mirrorings leaves 12 as they are.
  check(differentPairs(6, 4).size() == (276 + 3 * 12) / 4, "wrong number of pairs",
        double(differentPairs(6, 4).size()));
}

void aCellFailsOnlyOnce() {
  PackDesign design;
  const auto heatOfTheShort = [&](int times) {
    Pack pack(design, CellDesign{}, nickel());
    for (int turn = 0; turn < times; ++turn) {
      pack.ignite(shortIn(8));
    }
    pack.advance(20);
    return pack.ledger().electrical;
  };
  check(heatOfTheShort(1) == heatOfTheShort(3), "one cell had several shorts",
        heatOfTheShort(3) - heatOfTheShort(1));
}

void ovenLimitMatchesThePublishedOne() {
  check(secondsInOven(126) < 0, "a cell burned at 126 C", secondsInOven(126));
  check(secondsInOven(130) > 0, "no fire at 130 C", secondsInOven(130));
}

void heatedCellsBurnWhenTheyDidInTests() {
  double total = 0;
  for (const HeaterTest& test : heaterTests()) {
    const double error = std::abs(secondsToFire(test) / test.measured_seconds - 1);
    check(error < 0.2, "a heater test is off by over 20%", error);
    total += error / heaterTests().size();
  }
  check(total < 0.09, "average error over 9%", total);
}

void stacksStopWhereTheyDidInTests() {
  const auto chemistry = makeCobaltChemistry();
  int right = 0;
  for (const StackTest& test : stackTests()) {
    const StackResult result = burnStack(test.design, *chemistry);
    const bool all = result.burntCells() == test.design.cells;
    const bool measured_all = test.measured_burnt == test.design.cells;
    // In one case two stacks of four burned through, so either answer is right.
    right += test.measured_burnt == 0 || all == measured_all;
    check(result.heat_error < 1e-9, "heat went missing in a stack", result.heat_error);
  }
  check(right >= 9, "too few stacks end as measured", right);
}

void randomPacksRepeatExactly() {
  PackDesign design;
  const RandomPack first = drawPack(design, 7);
  const RandomPack again = drawPack(design, 7);
  const RandomPack other = drawPack(design, 8);
  check(first.flame == again.flame && first.cells[5].heat == again.cells[5].heat,
        "the same seed gave another pack", first.flame - again.flame);
  check(first.flame != other.flame, "two seeds gave the same pack", first.flame);
  Random random(1);
  double sum = 0;
  double squares = 0;
  constexpr int kDraws = 200000;
  for (int draw = 0; draw < kDraws; ++draw) {
    const double value = random.normal();
    sum += value / kDraws;
    squares += value * value / kDraws;
  }
  check(std::abs(sum) < 0.01, "draws are not centered", sum);
  check(std::abs(squares - 1) < 0.02, "draws have the wrong spread", squares);
}

void lessChargeMeansLessFire() {
  PackDesign design;
  double before = 1e9;
  for (const double charge : {1.0, 0.7, 0.4}) {
    design.charge = charge;
    Pack pack = burningPack(design);
    runToEnd(pack);
    check(pack.ledger().released < before, "less charge released more heat",
          pack.ledger().released);
    before = pack.ledger().released;
  }
}
}  // namespace

int main() {
  const std::vector<std::pair<const char*, void (*)()>> tests = {
      {"reactionsReleaseTheHeatTheyLose", reactionsReleaseTheHeatTheyLose},
      {"oneLongStepEqualsManyShortOnes", oneLongStepEqualsManyShortOnes},
      {"gapBetweenRoundCellsMatchesAFineGrid", gapBetweenRoundCellsMatchesAFineGrid},
      {"heatLeavesACellAtTheRightPace", heatLeavesACellAtTheRightPace},
      {"allHeatIsAccountedFor", allHeatIsAccountedFor},
      {"aMirroredPackBurnsTheSame", aMirroredPackBurnsTheSame},
      {"aFinerMeshGivesTheSameFire", aFinerMeshGivesTheSameFire},
      {"mostHeatLeavesTheCell", mostHeatLeavesTheCell},
      {"theFireJumpsWhereItDidInTests", theFireJumpsWhereItDidInTests},
      {"aCellBetweenTwoFiresBurns", aCellBetweenTwoFiresBurns},
      {"pairsLeaveOutMirrorImages", pairsLeaveOutMirrorImages},
      {"aCellFailsOnlyOnce", aCellFailsOnlyOnce},
      {"ovenLimitMatchesThePublishedOne", ovenLimitMatchesThePublishedOne},
      {"heatedCellsBurnWhenTheyDidInTests", heatedCellsBurnWhenTheyDidInTests},
      {"stacksStopWhereTheyDidInTests", stacksStopWhereTheyDidInTests},
      {"randomPacksRepeatExactly", randomPacksRepeatExactly},
      {"lessChargeMeansLessFire", lessChargeMeansLessFire}};
  std::string report;
  int failures = 0;
  for (const auto& [name, test] : tests) {
    passed = true;
    const auto begin = std::chrono::steady_clock::now();
    test();
    const double seconds =
        std::chrono::duration<double>(std::chrono::steady_clock::now() - begin).count();
    failures += !passed;
    char line[160];
    std::snprintf(line, sizeof line, "%-48s %s  (%.1f s)\n", name, passed ? "PASS" : "FAIL",
                  seconds);
    std::printf("%s", line);
    report += line;
  }
  std::printf("%zu of %zu tests passed\n", tests.size() - failures, tests.size());
  if (FILE* file = std::fopen("results/tests_engine.txt", "w")) {
    std::fputs(report.c_str(), file);
    std::fclose(file);
  }
  return failures == 0 ? 0 : 1;
}
