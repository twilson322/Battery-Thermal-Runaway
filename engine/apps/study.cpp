// Runs the published studies and writes results/<name>.json. Usage: study [name]
#include <algorithm>
#include <atomic>
#include <cmath>
#include <cstdio>
#include <fstream>
#include <functional>
#include <numeric>
#include <sstream>
#include <string>
#include <thread>
#include <vector>

#include "battery/experiments.hpp"
#include "battery/random_pack.hpp"

using namespace battery;

namespace {

constexpr int kColumns = 6;
constexpr int kMiddleCell = 8;
constexpr Mesh kStudyMesh = {3, 8, 3};

void inParallel(int count, const std::function<void(int)>& job) {
  std::atomic<int> next{0};
  const auto work = [&] {
    for (int index; (index = next++) < count;) {
      job(index);
    }
  };
  std::vector<std::thread> threads;
  for (unsigned index = 1; index < std::max(1u, std::thread::hardware_concurrency()); ++index) {
    threads.emplace_back(work);
  }
  work();
  for (auto& thread : threads) {
    thread.join();
  }
}

// One object of a results file.
class Row {
 public:
  Row& add(const char* key, double value) { return raw(key, number(value)); }
  Row& add(const char* key, const std::string& value) { return raw(key, "\"" + value + "\""); }
  Row& add(const char* key, const std::vector<double>& values) {
    std::string out = "[";
    for (size_t index = 0; index < values.size(); ++index) {
      out += (index ? ", " : "") + number(values[index]);
    }
    return raw(key, out + "]");
  }
  std::string text() const { return "{" + out_ + "}"; }

 private:
  static std::string number(double value) {
    std::ostringstream out;
    out.precision(7);
    out << value;
    return out.str();
  }
  Row& raw(const char* key, const std::string& value) {
    out_ += (out_.empty() ? "\"" : ", \"") + std::string(key) + "\": " + value;
    return *this;
  }
  std::string out_;
};

void save(const std::string& name, const std::vector<Row>& rows) {
  std::ofstream file("results/" + name + ".json");
  file << "[\n";
  for (size_t index = 0; index < rows.size(); ++index) {
    file << "  " << rows[index].text() << (index + 1 < rows.size() ? ",\n" : "\n");
  }
  file << "]\n";
  std::printf("results/%s.json: %zu rows\n", name.c_str(), rows.size());
  std::fflush(stdout);
}

std::shared_ptr<const Chemistry> nickel() {
  static const std::shared_ptr<const Chemistry> chemistry = makeNickelChemistry();
  return chemistry;
}

PackDesign packWith(const Filler& filler, double spacing_mm, bool cooled) {
  PackDesign design;
  design.columns = kColumns;
  design.filler = filler;
  design.spacing = spacing_mm / 1000;
  design.plate_transfer = cooled ? design.plate_transfer : 0;
  return design;
}

Pack burn(const PackDesign& design, const std::vector<int>& failing) {
  Pack pack(design, CellDesign{}, nickel(), kStudyMesh);
  for (const int cell : failing) {
    pack.ignite(shortIn(cell));
  }
  runToEnd(pack, 7200);
  return pack;
}

double celsius(double kelvin) {
  return kelvin - kZeroCelsius;
}

double hottestUnburnt(const Pack& pack) {
  double hottest = 0;
  for (int cell = 0; cell < pack.cells(); ++cell) {
    if (pack.result(cell).burnt_at < 0) {
      hottest = std::max(hottest, celsius(pack.result(cell).hottest));
    }
  }
  return hottest;
}

double lastFire(const Pack& pack) {
  double last = 0;
  for (int cell = 0; cell < pack.cells(); ++cell) {
    last = std::max(last, pack.result(cell).burnt_at);
  }
  return last;
}

// Seconds until each heated cell burned, next to a model with one temperature per cell.
void heaters() {
  const std::vector<HeaterTest>& tests = heaterTests();
  std::vector<Row> rows(tests.size());
  inParallel(int(tests.size()), [&](int index) {
    const HeaterTest& test = tests[index];
    rows[index]
        .add("source", test.source)
        .add("power", test.power)
        .add("measured", test.measured_seconds)
        .add("model", secondsToFire(test))
        .add("single_ring", secondsToFire(test, {1, 4, 1}));
  });
  save("heaters", rows);
}

void oven() {
  const std::vector<double> temperatures = {115, 120, 124, 126, 127, 128, 129,
                                            130, 135, 140, 145, 150, 160};
  std::vector<Row> rows(temperatures.size());
  inParallel(int(rows.size()), [&](int index) {
    rows[index].add("oven", temperatures[index]).add("seconds", secondsInOven(temperatures[index]));
  });
  save("oven", rows);
}

void pairs() {
  std::vector<Row> rows;
  for (const PairTest& test : pairTests()) {
    const PairResult result = burnPair(test);
    rows.push_back(Row()
                       .add("charge", test.charge)
                       .add("spacing", 1000 * test.spacing)
                       .add("measured_spread", test.measured_spread)
                       .add("measured_seconds", test.measured_seconds)
                       .add("measured_peak", test.measured_peak)
                       .add("seconds", result.seconds)
                       .add("peak", result.peak));
  }
  save("pairs", rows);
}

void stacks() {
  const auto cobalt = makeCobaltChemistry();
  std::vector<Row> rows;
  for (const StackTest& test : stackTests()) {
    const StackResult result = burnStack(test.design, *cobalt);
    rows.push_back(Row()
                       .add("name", test.name)
                       .add("measured_burnt", test.measured_burnt)
                       .add("measured_peak", test.measured_peak)
                       .add("burnt", result.burntCells())
                       .add("last", result.burnt_at.back())
                       .add("peak", celsius(result.hottest)));
  }
  save("stacks", rows);
}

// Every filler at every spacing, with the failure in a corner, at an edge and in the middle.
void designs() {
  struct Case {
    Filler filler;
    double spacing;
    bool cooled;
    int cell;
  };
  std::vector<Case> cases;
  for (const Filler& filler : {air(), plasticFoam(), aerogel()}) {
    for (const bool cooled : {true, false}) {
      for (const double spacing : {1, 2, 3, 4, 6, 8}) {
        for (const int cell : {0, 2, kMiddleCell}) {
          cases.push_back({filler, spacing, cooled, cell});
        }
      }
    }
  }
  std::vector<Row> rows(cases.size());
  inParallel(int(cases.size()), [&](int index) {
    const Case& one = cases[index];
    const Pack pack = burn(packWith(one.filler, one.spacing, one.cooled), {one.cell});
    rows[index]
        .add("filler", one.filler.name)
        .add("spacing", one.spacing)
        .add("cooled", one.cooled)
        .add("cell", one.cell)
        .add("burnt", pack.burntCells())
        .add("last", lastFire(pack))
        .add("hottest_unburnt", hottestUnburnt(pack))
        .add("heat_error", pack.ledger().error());
  });
  save("designs", rows);
}

// Every pair of cells that can fail together, and how many cells burn.
void together() {
  const std::vector<std::pair<int, int>> failing = differentPairs(kColumns, PackDesign{}.rows);
  std::vector<Row> rows;
  for (const Filler& filler : {plasticFoam(), aerogel()}) {
    for (const bool cooled : {true, false}) {
      for (const double spacing : {1, 2, 4, 6, 8, 10}) {
        std::vector<double> first, second;
        std::vector<double> burnt(failing.size());
        inParallel(int(failing.size()), [&](int index) {
          const auto [a, b] = failing[index];
          burnt[index] = burn(packWith(filler, spacing, cooled), {a, b}).burntCells();
        });
        for (const auto& [a, b] : failing) {
          first.push_back(a);
          second.push_back(b);
        }
        rows.push_back(Row()
                           .add("filler", filler.name)
                           .add("spacing", spacing)
                           .add("cooled", cooled)
                           .add("first", first)
                           .add("second", second)
                           .add("burnt", burnt));
      }
    }
  }
  save("together", rows);
}

// How often the fire spreads among packs that all differ a little.
void chance() {
  constexpr int kPacks = 500;
  std::vector<Row> rows;
  for (const Filler& filler : {air(), plasticFoam(), aerogel()}) {
    for (const bool cooled : {true, false}) {
      for (const double spacing : {1, 2, 4, 8}) {
        for (const int failures : {1, 2}) {
          std::vector<double> burnt(kPacks);
          inParallel(kPacks, [&](int index) {
            const RandomPack random =
                drawPack(packWith(filler, spacing, cooled), 1000 + index, failures);
            burnt[index] = burnRandomPack(random, nickel()).burntCells();
          });
          const auto spread = std::count_if(burnt.begin(), burnt.end(),
                                            [&](double cells) { return cells > failures; });
          rows.push_back(
              Row()
                  .add("filler", filler.name)
                  .add("spacing", spacing)
                  .add("cooled", cooled)
                  .add("failures", failures)
                  .add("packs", kPacks)
                  .add("spread", double(spread))
                  .add("cells", std::accumulate(burnt.begin(), burnt.end(), 0.0) / kPacks));
        }
      }
    }
    save("chance", rows);
  }
}

std::vector<double> ranks(const std::vector<double>& values) {
  std::vector<int> order(values.size());
  std::iota(order.begin(), order.end(), 0);
  std::sort(order.begin(), order.end(), [&](int a, int b) { return values[a] < values[b]; });
  std::vector<double> out(values.size());
  for (size_t place = 0; place < order.size(); ++place) {
    out[order[place]] = double(place);
  }
  return out;
}

// Spearman's rank correlation: 1 if both always rise together, 0 if they have nothing in common.
double correlation(const std::vector<double>& first, const std::vector<double>& second) {
  const std::vector<double> a = ranks(first);
  const std::vector<double> b = ranks(second);
  const double middle = 0.5 * (a.size() - 1);
  double together = 0;
  double alone = 0;
  for (size_t index = 0; index < a.size(); ++index) {
    together += (a[index] - middle) * (b[index] - middle);
    alone += (a[index] - middle) * (a[index] - middle);
  }
  return together / alone;
}

// Which unknown decides how hot the neighbours get.
void influence() {
  constexpr int kPacks = 1000;
  std::vector<Row> rows;
  for (const Filler& filler : {plasticFoam(), aerogel()}) {
    std::vector<RandomPack> packs;
    for (int index = 0; index < kPacks; ++index) {
      packs.push_back(drawPack(packWith(filler, 2, false), 50000 + index));
    }
    std::vector<double> neighbour(kPacks);
    inParallel(kPacks, [&](int index) {
      const Pack pack = burnRandomPack(packs[index], nickel());
      double hottest = 0;
      for (int cell = 0; cell < pack.cells(); ++cell) {
        if (cell != packs[index].failing[0]) {
          hottest = std::max(hottest, celsius(pack.result(cell).hottest));
        }
      }
      neighbour[index] = hottest;
    });
    const auto against = [&](const std::function<double(const RandomPack&)>& input) {
      std::vector<double> values;
      for (const RandomPack& pack : packs) {
        values.push_back(input(pack));
      }
      return correlation(values, neighbour);
    };
    rows.push_back(
        Row()
            .add("filler", filler.name)
            .add("heat of the first cell",
                 against([](const RandomPack& pack) { return pack.cells[pack.failing[0]].heat; }))
            .add("flame", against([](const RandomPack& pack) { return pack.flame; }))
            .add("filler conductivity",
                 against([](const RandomPack& pack) { return pack.filler_conductivity; }))
            .add("filler heat storage",
                 against([](const RandomPack& pack) { return pack.filler_heat; }))
            .add("cells around it", against([](const RandomPack& pack) {
                   const int column = pack.failing[0] % pack.design.columns;
                   const int row = pack.failing[0] / pack.design.columns;
                   return 4.0 - (column == 0) - (column + 1 == pack.design.columns) - (row == 0) -
                          (row + 1 == pack.design.rows);
                 })));
  }
  save("influence", rows);
}

// One healthy cell in a foam-filled pack while the cell next to it burns, or the cells on both
// sides.
void history() {
  constexpr int kHealthy = kMiddleCell + 1;
  std::vector<Row> rows;
  for (const std::vector<int>& failing :
       std::vector<std::vector<int>>{{kMiddleCell}, {kMiddleCell, kHealthy + 1}}) {
    Pack pack(packWith(plasticFoam(), 2, false), CellDesign{}, nickel(), kStudyMesh);
    for (const int cell : failing) {
      pack.ignite(shortIn(cell));
    }
    std::vector<double> time, healthy, burnt;
    constexpr int kSamples = 240;
    constexpr double kInterval = 5;  // s
    for (int sample = 0; sample <= kSamples; ++sample) {
      time.push_back(pack.time());
      healthy.push_back(celsius(pack.averageTemperature(kHealthy)));
      burnt.push_back(pack.burntCells());
      pack.advance(kInterval);
    }
    rows.push_back(Row()
                       .add("failures", double(failing.size()))
                       .add("time", time)
                       .add("healthy", healthy)
                       .add("burnt", burnt));
  }
  save("history", rows);
}

// The same pack with less charge, or with one path for the heat closed.
void changes() {
  const PackDesign usual = packWith(plasticFoam(), 2, false);
  std::vector<std::pair<std::string, PackDesign>> cases = {{"as designed", usual}};
  const auto add = [&](const std::string& name, const std::function<void(PackDesign&)>& change) {
    cases.push_back({name, usual});
    change(cases.back().second);
  };
  add("no flame", [](PackDesign& design) { design.flame_catch = 0; });
  add("no metal strips", [](PackDesign& design) { design.strip_width = 0; });
  add("no plastic trays", [](PackDesign& design) { design.tray_conductivity = 0; });
  add("no filler", [](PackDesign& design) {
    design.filler.conductivity = design.filler.conductivity_growth = 0;
  });
  add("cooling plate", [](PackDesign& design) { design.plate_transfer = 200; });
  for (const double charge : {0.9, 0.8, 0.7, 0.6, 0.5}) {
    add("charge " + std::to_string(int(std::lround(100 * charge))),
        [&](PackDesign& design) { design.charge = charge; });
  }
  for (const double charge : {1.0, 0.9, 0.8, 0.7, 0.6, 0.5, 0.4, 0.3}) {
    PackDesign open = packWith(air(), 2, false);
    open.charge = charge;
    cases.push_back({"open " + std::to_string(int(std::lround(100 * charge))), open});
  }
  std::vector<Row> rows(cases.size());
  inParallel(int(cases.size()), [&](int index) {
    const Pack pack = burn(cases[index].second, {kMiddleCell});
    double neighbour = 0;
    for (int cell = 0; cell < pack.cells(); ++cell) {
      if (cell != kMiddleCell) {
        neighbour = std::max(neighbour, celsius(pack.result(cell).hottest));
      }
    }
    rows[index]
        .add("change", cases[index].first)
        .add("burnt", pack.burntCells())
        .add("last", lastFire(pack))
        .add("neighbour", neighbour);
  });
  save("changes", rows);
}

// The same two fires in foam on finer meshes and with shorter steps: one cell, and two cells with a
// healthy one between them.
void meshes() {
  struct Case {
    const char* name;
    Mesh mesh;
    double step_share;
  };
  const std::vector<Case> cases = {{"one point per cell", {1, 4, 1}, 0.4},
                                   {"study", kStudyMesh, 0.4},
                                   {"half step", kStudyMesh, 0.2},
                                   {"finer", {4, 12, 6}, 0.4},
                                   {"finest", {6, 16, 8}, 0.4}};
  std::vector<Row> rows(2 * cases.size());
  inParallel(int(rows.size()), [&](int index) {
    const Case& one = cases[index / 2];
    const bool two_fires = index % 2 == 1;
    Pack pack(packWith(plasticFoam(), 2, false), CellDesign{}, nickel(), one.mesh);
    pack.setStepShare(one.step_share);
    pack.ignite(shortIn(kMiddleCell));
    if (two_fires) {
      pack.ignite(shortIn(kMiddleCell + 2));
    }
    runToEnd(pack, 7200);
    rows[index]
        .add("mesh", one.name)
        .add("failures", two_fires ? 2 : 1)
        .add("nodes", one.mesh.rings * one.mesh.sectors * one.mesh.layers)
        .add("burnt", pack.burntCells())
        .add("between_burnt_at", pack.result(kMiddleCell + 1).burnt_at)
        .add("last", lastFire(pack))
        .add("hottest_unburnt", hottestUnburnt(pack));
  });
  save("meshes", rows);
}
}  // namespace

int main(int argc, char** argv) {
  const std::vector<std::pair<std::string, void (*)()>> studies = {
      {"heaters", heaters},   {"oven", oven},           {"pairs", pairs},     {"stacks", stacks},
      {"designs", designs},   {"history", history},     {"changes", changes}, {"meshes", meshes},
      {"together", together}, {"influence", influence}, {"chance", chance}};
  bool found = false;
  for (const auto& [name, run] : studies) {
    if (argc < 2 || name == argv[1]) {
      run();
      found = true;
    }
  }
  if (!found) {
    std::fprintf(stderr, "unknown study %s\n", argv[1]);
    return 1;
  }
}
