#pragma once
#include <array>
#include <memory>

namespace battery {

constexpr double kGasConstant = 8.314462618;  // J/(mol K)
constexpr double kStefanBoltzmann = 5.670374419e-8;
constexpr double kZeroCelsius = 273.15;

// How far each reaction has come at one point of a cell. A chemistry uses as many entries as it
// needs.
using Progress = std::array<double, 5>;

struct Arrhenius {
  double frequency;          // 1/s
  double activation_energy;  // J/mol
  double rate(double temperature) const;
};

// The reactions that heat a cell from the inside once it is too hot.
class Chemistry {
 public:
  virtual ~Chemistry() = default;
  virtual Progress start(double charge) const = 0;
  // Lets the reactions run at a fixed temperature and returns the heat they release, in J per kg of
  // cell.
  virtual double react(double temperature, double seconds, Progress& progress) const = 0;
  // Heat still to come from here on, in J/kg.
  virtual double remainingHeat(const Progress& progress) const = 0;
  // From 0 (untouched) to 1 (burnt out), counting only the main reactions.
  virtual double burnt(const Progress& progress) const = 0;
};

// Two reactions fitted to calorimeter tests of a 5 Ah 21700 cell with a nickel-rich cathode
// (Chen and others, 2020).
struct NickelRates {
  Arrhenius early = {1.124e14, 1.351e5};
  Arrhenius main = {6.387e11, 1.316e5};
  double main_order = 7.5;
  double early_heat = 813.0 * 55.0;          // J per kg of cell
  double main_heat = 1.136 * 813.0 * 619.1;  // J per kg of cell at full charge
};

// Four reactions of a cobalt-oxide cell (Hatchard and others, 2001, and Kim and others, 2007).
struct CobaltRates {
  Arrhenius film = {1.667e15, 1.3508e5};
  Arrhenius anode = {2.5e13, 1.3508e5};
  Arrhenius cathode = {6.667e13, 1.396e5};
  Arrhenius electrolyte = {5.14e25, 2.74e5};
  double film_heat = 2.57e5, anode_heat = 1.714e6;                         // J per kg of carbon
  double cathode_heat = 3.14e5, electrolyte_heat = 1.55e5;                 // J per kg of each
  double carbon = 610.4, cathode_mass = 1221.0, electrolyte_mass = 406.9;  // kg per m3 of cell
  double film_start = 0.15, anode_start = 0.75, cathode_start = 0.04;
  double film_growth = 0.033;  // sets how the growing film slows the anode reaction
  double density = 1816;       // kg/m3 of cell
  // Above this temperature the sheet between the electrodes melts. The cell shorts and uses up its
  // charge within this time, which is fitted to one of Sandia's stack tests.
  double sheet_melts = 180 + kZeroCelsius;  // K
  double short_seconds = 7;
};

std::unique_ptr<Chemistry> makeNickelChemistry(const NickelRates& rates = {});
std::unique_ptr<Chemistry> makeCobaltChemistry(const CobaltRates& rates = {});

}  // namespace battery
