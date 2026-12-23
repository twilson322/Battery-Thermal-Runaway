#pragma once
#include <memory>
#include <vector>

#include "battery/chemistry.hpp"

namespace battery {

struct Metal {
  double conductivity;     // W/(m K)
  double heat_per_volume;  // J/(m3 K)
};
constexpr Metal kAluminum = {237, 2707.0 * 903};
constexpr Metal kCopper = {401, 8933.0 * 395};

// Five flat 3 Ah cells pressed together, with or without metal plates between them. Sizes, heat
// properties and contact resistances were measured at Sandia (Torres-Castro and others, 2020).
struct StackDesign {
  int cells = 5;
  double charge = 1;
  double plate_thickness = 0;  // m
  Metal plate = kAluminum;

  double cell_thickness = 0.0074, cell_width = 0.036, cell_length = 0.130;
  double cell_conductivity = 0.5, cell_density = 1816, cell_heat_capacity = 778;
  double cell_to_cell = 12.3e-3, cell_to_plate = 4.8e-3;  // m2 K/W

  double board_thickness = 0.0064, board_conductivity = 0.25, board_heat_per_volume = 1.4e6;
  double edge_transfer = 15;  // W/(m2 K) from the edges to the holder
  double air_temperature = 25 + kZeroCelsius;

  // A nail shorts the first cell, which turns part of its own energy into heat.
  double nail_energy = 9000, nail_seconds = 5;  // J, s
  // Hot gas takes the rest of the heat with it. Fitted to the peak of the plain stack.
  double retained_heat = 0.75;
};

struct StackResult {
  std::vector<double> burnt_at;  // s, -1 for a cell that never burned
  std::vector<double> crossing;  // s for the reaction to cross a cell
  double hottest = 0;            // K, average over the hottest cell
  double heat_error = 0;         // share of the heat that went missing
  int burntCells() const;
};

StackResult burnStack(const StackDesign& design, const Chemistry& chemistry, double seconds = 1200,
                      int points_per_cell = 12);

}  // namespace battery
