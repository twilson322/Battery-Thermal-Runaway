#pragma once
#include <memory>
#include <string>
#include <vector>

#include "battery/chemistry.hpp"

namespace battery {

// A 5 Ah 21700 cell. Sizes in m, heat properties measured by Chen and others (2020).
struct CellDesign {
  double radius = 0.0105;
  double height = 0.070;
  double mass = 0.0687;          // kg
  double heat_capacity = 813;    // J/(kg K), core and steel can together
  double across_layers = 0.998;  // W/(m K), from the core outward
  double along_layers = 25.8;    // W/(m K), up the cell and around it
  double can_thickness = 2e-4;
  double can_conductivity = 14;
  double emissivity = 0.8;
  double energy = 5.0 * 3.63 * 3600;  // J of electricity at full charge
};

// What fills the space between the cells.
struct Filler {
  std::string name;
  double conductivity;         // W/(m K) at 25 C
  double conductivity_growth;  // W/(m K) for every K above that
  double heat_per_volume;      // J/(m3 K)
  bool see_through;            // cells also radiate to each other
};
Filler air();
Filler plasticFoam();
Filler aerogel();

// How finely one cell is divided.
struct Mesh {
  int rings = 4;
  int sectors = 8;
  int layers = 4;
};

struct PackDesign {
  int columns = 6;
  int rows = 4;
  double spacing = 0.002;  // m between neighbouring cells
  Filler filler = air();
  double charge = 1;  // from 0 to 1

  // Plastic trays hold the cells at both ends.
  double tray_thickness = 0.005;
  double tray_conductivity = 0.2;

  // Welded strips on top join the cells of a column to one aluminum bar.
  double strip_width = 0.008, strip_thickness = 2e-4, strip_length = 0.008;
  double strip_conductivity = 90;
  double bar_section = 20e-6, bar_conductivity = 200;  // m2, W/(m K)
  double bar_heat_capacity = 2.4e6;                    // J/(m3 K)

  double plate_transfer = 200;  // W/(m2 K) from the cell floor to the cooling plate, 0 for none
  double plate_temperature = 25 + kZeroCelsius;
  double air_transfer = 8;  // W/(m2 K) from the outside of the pack to the air
  bool still_air = false;   // instead, let warm air rise past a single cell
  double air_temperature = 25 + kZeroCelsius;

  // A burning cell throws out most of what it is made of. Tests of this type of cell found 44% to
  // 79% (Sharp and others, 2022), and this is the middle.
  double lost_mass = 0.61;
  // The gas that leaves burns outside, with this much heat for every joule the reactions release.
  double vented_per_released = 1.0;
  // How much of the outburst that points at a neighbour heats it, and how that fades with the space
  // in between. Fitted in cell/ to tests of cells side by side.
  double outburst_catch = 1.57;
  double outburst_reach = 0.00412;  // m
  double outburst_seconds = 138;    // for about two thirds of it to arrive
};

// The usual pack with this filler. No test shows how much a burning cell throws out of a filled
// pack, so there every cell is assumed to keep all its hot material inside, which is the worst case
// for the cells around it.
PackDesign packWith(const Filler& filler, double spacing_mm, bool cooled);

enum class Trigger { kHeater, kShort, kNone };

// The part of a cell's side that a heater covers.
struct HeaterPatch {
  int first_sector = 0, sectors = 1000, first_layer = 0, layers = 1000;
};

struct Start {
  int cell = 0;
  Trigger trigger = Trigger::kNone;
  double heater_power = 200;  // W, until the cell burns
  HeaterPatch patch;
  double short_energy = 0.12;  // share of the stored electricity that a short turns into heat
  double short_seconds = 10;
  double begins = 0;  // s, filled in by Pack::ignite
};
Start shortIn(int cell);

// How one cell differs from the published one.
struct CellVariation {
  double heat = 1;   // retained heat
  double speed = 1;  // reaction speed
};

struct CellResult {
  double burnt_at = -1;  // s, or -1 if it never burned
  double hottest = 0;    // K, average over the cell
};

struct HeatLedger {
  double released = 0, heater = 0, electrical = 0, caught = 0;  // J into the pack
  double cooled = 0, thrown_out = 0;                            // J out of it
  double vented = 0;     // J that burning gas and pieces release outside the cells
  double stored = 0;     // J more than at the start
  double error() const;  // share of the heat that went missing
};

class Pack {
 public:
  Pack(const PackDesign& design, const CellDesign& cell, std::shared_ptr<const Chemistry> chemistry,
       const Mesh& mesh = {}, std::vector<CellVariation> variations = {});

  // Everything starts at this temperature instead of the air's.
  void setTemperature(double kelvin);
  // Can be called for several cells. A cell that burns or has a short already is left alone.
  void ignite(Start start);
  void advance(double seconds);

  double time() const { return time_; }
  int cells() const { return cell_count_; }
  int burntCells() const;
  // True once nothing more can catch fire.
  bool settled() const;
  const CellResult& result(int cell) const { return results_[cell]; }
  double averageTemperature(int cell) const;
  double burntShare(int cell) const;
  // Heat around this cell that has not arrived anywhere yet, as a share of what a full cell can
  // release.
  double flame(int cell) const;
  // Temperature at one point of a cell. Ring 0 is the core, layer 0 the floor.
  double temperature(int cell, int ring, int sector, int layer) const;
  const Mesh& mesh() const { return mesh_; }
  HeatLedger ledger() const;
  double longestStep() const { return step_; }
  // Shortens every step to this share of the longest stable one.
  void setStepShare(double share);

 private:
  struct Link {
    int first, second;
    double conductance;         // W/K
    double growth = 0;          // W/K for every K
    double radiating_area = 0;  // m2 times the effective emissivity
    bool inside = false;        // both ends are parts of one cell
  };
  // The space between one sector of a cell and its neighbour, seen from above.
  struct Gap {
    double width_over_length = 0;
    double section = 0;       // m2
    double facing_width = 0;  // m that radiate straight at the neighbour
  };
  struct Outlet {
    int node;
    double conductance;     // W/K
    double temperature;     // K
    double radiating_area;  // m2 times the emissivity
    bool rising_air;        // conductance is then an area in m2
  };

  int node(int cell, int ring, int sector, int layer) const {
    return ((cell * mesh_.layers + layer) * mesh_.sectors + sector) * mesh_.rings + ring;
  }
  int cellAt(int column, int row) const { return row * design_.columns + column; }
  void addCell(int cell);
  void joinInside(int here, int there, double conductance);
  void joinSides(int cell, int neighbour, int direction);
  void fillGap(int here, int there, const Gap& gap);
  void addBars();
  void addOutside();
  void chooseStep();
  void conduct(double seconds);
  void burn(double seconds);
  double react(int cell, int index, double seconds);
  void heatFromOutside(double seconds);
  void warmEvenly(const std::vector<int>& nodes, double heat);
  double throwOut(int index);
  void spreadOutburst(int cell, double seconds);
  void warmByFlame(int cell, int neighbour, double heat);
  std::vector<int> neighbours(int cell) const;

  PackDesign design_;
  CellDesign cell_;
  std::shared_ptr<const Chemistry> chemistry_;
  Mesh mesh_;
  int cell_count_, nodes_per_cell_;
  std::vector<CellVariation> variations_;
  std::vector<Link> links_;
  std::vector<Outlet> outlets_;
  std::vector<double> temperature_, capacity_, node_mass_, flow_;
  std::vector<double> full_capacity_;
  std::vector<double> start_temperature_;
  std::vector<Progress> progress_;
  std::vector<CellResult> results_;
  std::vector<double> outburst_;   // J that left each cell and has not arrived anywhere yet
  std::vector<double> mass_left_;  // share of every node that is still there
  std::vector<Start> starts_;
  double time_ = 0, step_ = 0, step_share_ = 0.4;
  HeatLedger ledger_;
};

// Splits the time until a pack has settled into steps and stops there or at the limit.
void runToEnd(Pack& pack, double limit_seconds = 3600);

}  // namespace battery
