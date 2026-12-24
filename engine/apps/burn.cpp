// Shorts one or more cells of a pack and prints what happens.
// Example: burn --filler foam --spacing 2 --cell 8 --cell 9 --no-cooling
#include <algorithm>
#include <cstdio>
#include <cstdlib>
#include <cstring>

#include "battery/pack.hpp"

using namespace battery;

namespace {
struct Options {
  Filler filler = air();
  double spacing = 2;  // mm
  double charge = 1;
  bool cooled = true;
  std::vector<int> cells;

  PackDesign design() const {
    PackDesign design = packWith(filler, spacing, cooled);
    design.charge = charge;
    return design;
  }
};

bool readOptions(int argc, char** argv, Options& options) {
  for (int index = 1; index < argc; ++index) {
    const auto is = [&](const char* flag) { return std::strcmp(argv[index], flag) == 0; };
    if (is("--no-cooling")) {
      options.cooled = false;
      continue;
    }
    if (index + 1 >= argc) {
      return false;
    }
    const char* value = argv[index + 1];
    if (is("--spacing")) {
      options.spacing = std::atof(value);
    } else if (is("--charge")) {
      options.charge = std::atof(value) / 100;
    } else if (is("--cell")) {
      options.cells.push_back(std::atoi(value));
    } else if (is("--filler")) {
      const bool foam = std::strcmp(value, "foam") == 0;
      const bool gel = std::strcmp(value, "aerogel") == 0;
      options.filler = foam ? plasticFoam() : gel ? aerogel() : air();
    } else {
      return false;
    }
    ++index;
  }
  const PackDesign usual;
  const int count = usual.columns * usual.rows;
  if (options.cells.empty()) {
    options.cells = {8};
  }
  return options.spacing > 0 && std::all_of(options.cells.begin(), options.cells.end(),
                                            [&](int cell) { return cell >= 0 && cell < count; });
}
}  // namespace

int main(int argc, char** argv) {
  Options options;
  if (!readOptions(argc, argv, options)) {
    std::fprintf(stderr,
                 "burn [--filler air|foam|aerogel] [--spacing mm] [--charge percent] "
                 "[--cell 0..23]... [--no-cooling]\n");
    return 1;
  }
  Pack pack(options.design(), CellDesign{}, makeNickelChemistry());
  for (const int cell : options.cells) {
    pack.ignite(shortIn(cell));
  }
  runToEnd(pack, 7200);
  std::printf("%d of %d cells burned\n", pack.burntCells(), pack.cells());
  for (int cell = 0; cell < pack.cells(); ++cell) {
    const CellResult& result = pack.result(cell);
    if (result.burnt_at >= 0) {
      std::printf("cell %2d burned after %5.0f s\n", cell, result.burnt_at);
    } else {
      std::printf("cell %2d stayed whole, %.0f C at its hottest\n", cell,
                  result.hottest - kZeroCelsius);
    }
  }
}
