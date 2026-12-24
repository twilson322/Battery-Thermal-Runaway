#include "battery/pack.hpp"

#include <algorithm>
#include <cmath>

namespace battery {
namespace {
constexpr double kPi = 3.14159265358979323846;
constexpr double kRoom = 25 + kZeroCelsius;
constexpr double kBurnt = 0.3;  // share of the main reaction that counts as burnt

}  // namespace

Filler air() {
  return {"air", 0.026, 5.5e-5, 0, true};
}
Filler plasticFoam() {
  return {"foam", 0.12, 0, 6e5, false};
}
Filler aerogel() {
  return {"aerogel", 0.02, 5e-5, 1.5e5, false};
}

PackDesign packWith(const Filler& filler, double spacing_mm, bool cooled) {
  PackDesign design;
  design.filler = filler;
  design.spacing = spacing_mm / 1000;
  design.plate_transfer = cooled ? design.plate_transfer : 0;
  design.lost_mass = filler.see_through ? design.lost_mass : 0;
  return design;
}

double HeatLedger::error() const {
  const double in = released + heater + electrical + caught;
  return in > 0 ? std::abs(in - cooled - thrown_out - stored) / in : 0;
}

Pack::Pack(const PackDesign& design, const CellDesign& cell,
           std::shared_ptr<const Chemistry> chemistry, const Mesh& mesh,
           std::vector<CellVariation> variations)
    : design_(design),
      cell_(cell),
      chemistry_(std::move(chemistry)),
      mesh_(mesh),
      cell_count_(design.columns * design.rows),
      nodes_per_cell_(mesh.rings * mesh.sectors * mesh.layers),
      variations_(std::move(variations)),
      results_(cell_count_),
      outburst_(cell_count_),
      mass_left_(cell_count_ * nodes_per_cell_, 1.0) {
  variations_.resize(cell_count_);
  progress_.assign(cell_count_ * nodes_per_cell_, chemistry_->start(design_.charge));
  for (int index = 0; index < cell_count_; ++index) {
    addCell(index);
  }
  for (int row = 0; row < design_.rows; ++row) {
    for (int column = 0; column < design_.columns; ++column) {
      if (column + 1 < design_.columns) {
        joinSides(cellAt(column, row), cellAt(column + 1, row), 0);
      }
      if (row + 1 < design_.rows) {
        joinSides(cellAt(column, row), cellAt(column, row + 1), 1);
      }
    }
  }
  addBars();
  addOutside();
  full_capacity_ = capacity_;
  temperature_.assign(capacity_.size(), design_.air_temperature);
  start_temperature_ = temperature_;
  flow_.resize(capacity_.size());
  chooseStep();
}

// Divides one cell into rings, sectors and layers and joins them inside the cell.
void Pack::addCell(int cell) {
  const double ring_width = cell_.radius / mesh_.rings;
  const double angle = 2 * kPi / mesh_.sectors;
  const double layer_height = cell_.height / mesh_.layers;
  const double volume = kPi * cell_.radius * cell_.radius * cell_.height;
  for (int layer = 0; layer < mesh_.layers; ++layer) {
    for (int sector = 0; sector < mesh_.sectors; ++sector) {
      for (int ring = 0; ring < mesh_.rings; ++ring) {
        const double inner = ring * ring_width;
        const double outer = inner + ring_width;
        const double area = 0.5 * angle * (outer * outer - inner * inner);
        const double mass = cell_.mass * area * layer_height / volume;
        const int here = node(cell, ring, sector, layer);
        node_mass_.push_back(mass);
        capacity_.push_back(mass * cell_.heat_capacity);

        const bool outermost = ring + 1 == mesh_.rings;
        const double can = outermost ? cell_.can_thickness * cell_.can_conductivity : 0;
        if (!outermost) {
          const double between = std::log((outer + 0.5 * ring_width) / (inner + 0.5 * ring_width));
          joinInside(here, node(cell, ring + 1, sector, layer),
                     cell_.across_layers * angle * layer_height / between);
        }
        const double middle = 0.5 * (inner + outer);
        // The core evens out within milliseconds. Slowing that down changes nothing but the step.
        const double slowed = ring == 0 ? 0.1 : 1;
        const double around =
            slowed * (cell_.along_layers * ring_width + can) * layer_height / (middle * angle);
        joinInside(here, node(cell, ring, (sector + 1) % mesh_.sectors, layer), around);
        if (layer + 1 < mesh_.layers) {
          const double up = (cell_.along_layers * area + can * outer * angle) / layer_height;
          joinInside(here, node(cell, ring, sector, layer + 1), up);
        }
      }
    }
  }
}

void Pack::joinInside(int here, int there, double conductance) {
  Link link{here, there, conductance};
  link.inside = true;
  links_.push_back(link);
}

// Heat crosses from one cell's side to the next through the filler, in straight strips. The curved
// walls are closest in the middle, so every strip has a length of its own.
void Pack::joinSides(int cell, int neighbour, int direction) {
  constexpr int kSlices = 24;
  const double angle = 2 * kPi / mesh_.sectors;
  const double facing = direction * 0.5 * kPi;
  const double pitch = 2 * cell_.radius + design_.spacing;

  std::vector<Gap> gaps(mesh_.sectors);
  double total_width_over_length = 0;
  double total_section = 0;
  for (int sector = 0; sector < mesh_.sectors; ++sector) {
    for (int slice = 0; slice < kSlices; ++slice) {
      const double position = (sector - 0.5 + (slice + 0.5) / kSlices) * angle - facing;
      const double toward = std::cos(position);
      if (toward <= 0) {
        continue;
      }
      const double length = design_.spacing + 2 * cell_.radius * (1 - toward);
      const double width = cell_.radius * angle / kSlices * toward;
      gaps[sector].width_over_length += width / length;
      gaps[sector].section += width * length;
      total_width_over_length += width / length;
      total_section += width * length;
      // Beyond 45 degrees a cell sees its other neighbours.
      gaps[sector].facing_width += toward > std::sqrt(0.5) ? width : 0;
    }
  }
  // The straight channel above and below the two cells carries heat too, and the corners of the
  // space around a cell are shared between its neighbours.
  const double channel = design_.spacing / pitch;
  const double section = 0.5 * (pitch * pitch - kPi * cell_.radius * cell_.radius);
  for (Gap& gap : gaps) {
    gap.width_over_length *= 1 + channel / total_width_over_length;
    gap.section *= section / total_section;
  }

  const int across = mesh_.sectors / 2;
  const int quarter = direction * mesh_.sectors / 4;
  for (int sector = 0; sector < mesh_.sectors; ++sector) {
    const Gap& gap = gaps[sector];
    if (gap.width_over_length == 0) {
      continue;
    }
    const int mirrored = (2 * mesh_.sectors + across + 2 * quarter - sector) % mesh_.sectors;
    for (int layer = 0; layer < mesh_.layers; ++layer) {
      const int here = node(cell, mesh_.rings - 1, sector, layer);
      const int there = node(neighbour, mesh_.rings - 1, mirrored, layer);
      fillGap(here, there, gap);
      if (layer == 0 || layer + 1 == mesh_.layers) {
        links_.push_back(
            {here, there,
             design_.tray_conductivity * design_.tray_thickness * gap.width_over_length});
      }
    }
  }
}

void Pack::fillGap(int here, int there, const Gap& gap) {
  const Filler& filler = design_.filler;
  const double height = cell_.height / mesh_.layers;
  const double conductance = filler.conductivity * height * gap.width_over_length;
  const double growth = filler.conductivity_growth * height * gap.width_over_length;
  if (filler.heat_per_volume == 0) {
    const double emissivity = filler.see_through ? 1 / (2 / cell_.emissivity - 1) : 0;
    links_.push_back({here, there, conductance, growth, emissivity * gap.facing_width * height});
    return;
  }
  // A filler that stores heat gets a node of its own halfway across.
  const int middle = int(capacity_.size());
  capacity_.push_back(filler.heat_per_volume * gap.section * height);
  links_.push_back({here, middle, 2 * conductance, 2 * growth});
  links_.push_back({middle, there, 2 * conductance, 2 * growth});
}

// One aluminum bar runs along every column of cells, and a thin strip welds each cell to it.
void Pack::addBars() {
  if (cell_count_ == 1) {
    return;
  }
  const double pitch = 2 * cell_.radius + design_.spacing;
  const double strip = design_.strip_conductivity * design_.strip_width * design_.strip_thickness /
                       design_.strip_length;
  const int first_bar = int(capacity_.size());
  for (int index = 0; index < cell_count_; ++index) {
    capacity_.push_back(design_.bar_section * pitch * design_.bar_heat_capacity);
    for (int sector = 0; sector < mesh_.sectors; ++sector) {
      links_.push_back(
          {first_bar + index, node(index, 0, sector, mesh_.layers - 1), strip / mesh_.sectors});
    }
    if (index + design_.columns < cell_count_) {
      links_.push_back({first_bar + index, first_bar + index + design_.columns,
                        design_.bar_conductivity * design_.bar_section / pitch});
    }
  }
}

// Heat leaves through the cooling plate, the tops and the sides that face no neighbour.
void Pack::addOutside() {
  const double angle = 2 * kPi / mesh_.sectors;
  const double ring_width = cell_.radius / mesh_.rings;
  const double layer_height = cell_.height / mesh_.layers;
  const auto toAir = [&](int index, double area) {
    outlets_.push_back({index, design_.still_air ? area : design_.air_transfer * area,
                        design_.air_temperature, cell_.emissivity * area, design_.still_air});
  };
  for (int cell = 0; cell < cell_count_; ++cell) {
    const int column = cell % design_.columns;
    const int row = cell / design_.columns;
    const std::array<bool, 4> open = {column + 1 == design_.columns, row + 1 == design_.rows,
                                      column == 0, row == 0};
    for (int sector = 0; sector < mesh_.sectors; ++sector) {
      for (int ring = 0; ring < mesh_.rings; ++ring) {
        const double area = 0.5 * angle * ring_width * ring_width * (2 * ring + 1);
        toAir(node(cell, ring, sector, mesh_.layers - 1), area);
        if (design_.plate_transfer > 0) {
          outlets_.push_back({node(cell, ring, sector, 0), design_.plate_transfer * area,
                              design_.plate_temperature, 0, false});
        }
      }
      const int side = int(std::lround(4.0 * sector / mesh_.sectors)) % 4;
      if (open[side]) {
        for (int layer = 0; layer < mesh_.layers; ++layer) {
          toAir(node(cell, mesh_.rings - 1, sector, layer), cell_.radius * angle * layer_height);
        }
      }
    }
  }
}

// The longest step that keeps heat from overshooting between two nodes, at the hottest it gets.
void Pack::chooseStep() {
  constexpr double kHottest = 1200;  // K
  const double radiated = 4 * kStefanBoltzmann * kHottest * kHottest * kHottest;
  std::vector<double> total(capacity_.size());
  for (const Link& link : links_) {
    const double most =
        link.conductance + link.growth * (kHottest - kRoom) + radiated * link.radiating_area;
    total[link.first] += most;
    total[link.second] += most;
  }
  for (const Outlet& outlet : outlets_) {
    constexpr double kFastestAir = 40;  // W/(m2 K)
    const double most = outlet.rising_air ? kFastestAir * outlet.conductance : outlet.conductance;
    total[outlet.node] += most + radiated * outlet.radiating_area;
  }
  step_ = 1e9;
  for (size_t index = 0; index < total.size(); ++index) {
    step_ = std::min(step_, step_share_ * capacity_[index] / total[index]);
  }
}

void Pack::setStepShare(double share) {
  step_share_ = share;
  chooseStep();
}

void Pack::setTemperature(double kelvin) {
  temperature_.assign(capacity_.size(), kelvin);
  start_temperature_ = temperature_;
}

Start shortIn(int cell) {
  Start start;
  start.cell = cell;
  start.trigger = Trigger::kShort;
  return start;
}

void Pack::ignite(Start start) {
  const auto same = [&](const Start& other) { return other.cell == start.cell; };
  if (results_[start.cell].burnt_at >= 0 || std::any_of(starts_.begin(), starts_.end(), same)) {
    return;
  }
  start.begins = time_;
  if (start.trigger == Trigger::kShort) {
    // The short spends part of the cell's own charge, so that part cannot burn later.
    const double total = cell_.mass * chemistry_->remainingHeat(chemistry_->start(design_.charge));
    variations_[start.cell].heat -= start.short_energy * cell_.energy * design_.charge / total;
  }
  starts_.push_back(start);
}

void Pack::advance(double seconds) {
  const int steps = std::max(1, int(std::ceil(seconds / step_)));
  const double step = seconds / steps;
  for (int index = 0; index < steps; ++index) {
    conduct(step);
    heatFromOutside(step);
    burn(step);
    time_ += step;
  }
}

void Pack::conduct(double seconds) {
  std::fill(flow_.begin(), flow_.end(), 0.0);
  const auto fourth = [](double value) { return value * value * value * value; };
  for (const Link& link : links_) {
    const double first = temperature_[link.first];
    const double second = temperature_[link.second];
    double conductance = link.conductance;
    if (link.growth > 0) {
      conductance += link.growth * (0.5 * (first + second) - kRoom);
    }
    if (link.inside) {
      // What is left of a burnt cell conducts less.
      conductance *= 0.5 * (mass_left_[link.first] + mass_left_[link.second]);
    }
    double flow = conductance * (first - second);
    if (link.radiating_area > 0) {
      flow += kStefanBoltzmann * link.radiating_area * (fourth(first) - fourth(second));
    }
    flow_[link.first] -= flow;
    flow_[link.second] += flow;
  }
  for (const Outlet& outlet : outlets_) {
    const double hot = temperature_[outlet.node];
    const double difference = hot - outlet.temperature;
    double conductance = outlet.conductance;
    if (outlet.rising_air) {
      // Warm air rising along a short vertical cylinder.
      conductance *= 0.941145 * std::pow(std::abs(difference) / cell_.height, 0.35);
    }
    const double flow = conductance * difference + kStefanBoltzmann * outlet.radiating_area *
                                                       (fourth(hot) - fourth(outlet.temperature));
    flow_[outlet.node] -= flow;
    ledger_.cooled += flow * seconds;
  }
  for (size_t index = 0; index < temperature_.size(); ++index) {
    temperature_[index] += flow_[index] * seconds / capacity_[index];
  }
}

void Pack::warmEvenly(const std::vector<int>& nodes, double heat) {
  double mass = 0;
  for (const int index : nodes) {
    mass += node_mass_[index];
  }
  for (const int index : nodes) {
    temperature_[index] += heat * node_mass_[index] / mass / capacity_[index];
  }
}

void Pack::heatFromOutside(double seconds) {
  for (const Start& start : starts_) {
    std::vector<int> nodes;
    if (start.trigger == Trigger::kHeater && results_[start.cell].burnt_at < 0) {
      const HeaterPatch& patch = start.patch;
      const int last_sector = std::min(mesh_.sectors, patch.first_sector + patch.sectors);
      const int last_layer = std::min(mesh_.layers, patch.first_layer + patch.layers);
      for (int layer = patch.first_layer; layer < last_layer; ++layer) {
        for (int sector = patch.first_sector; sector < last_sector; ++sector) {
          nodes.push_back(node(start.cell, mesh_.rings - 1, sector, layer));
        }
      }
      warmEvenly(nodes, start.heater_power * seconds);
      ledger_.heater += start.heater_power * seconds;
    }
    if (start.trigger == Trigger::kShort && time_ < start.begins + start.short_seconds) {
      for (int layer = 0; layer < mesh_.layers; ++layer) {
        for (int sector = 0; sector < mesh_.sectors; ++sector) {
          nodes.push_back(node(start.cell, 0, sector, layer));
        }
      }
      const double heat =
          start.short_energy * cell_.energy * design_.charge * seconds / start.short_seconds;
      warmEvenly(nodes, heat);
      ledger_.electrical += heat;
    }
  }
}

void Pack::burn(double seconds) {
  for (int cell = 0; cell < cell_count_; ++cell) {
    double weighted = 0;
    double burnt = 0;
    for (int index = cell * nodes_per_cell_; index < (cell + 1) * nodes_per_cell_; ++index) {
      const double released = react(cell, index, seconds);
      // Pieces that have left the cell burn outside, and so does the gas.
      const double left = mass_left_[index];
      const double vented = released * (1 - left + design_.vented_per_released);
      ledger_.released += released * left;
      ledger_.vented += vented;
      outburst_[cell] += vented + throwOut(index);
      weighted += temperature_[index] * node_mass_[index];
      burnt += chemistry_->burnt(progress_[index]) * node_mass_[index];
    }
    CellResult& result = results_[cell];
    result.hottest = std::max(result.hottest, weighted / cell_.mass);
    if (result.burnt_at < 0 && burnt > kBurnt * cell_.mass) {
      result.burnt_at = time_;
    }
  }
  // Only once every cell has reacted, so that the order of the cells makes no difference.
  for (int cell = 0; cell < cell_count_; ++cell) {
    spreadOutburst(cell, seconds);
  }
}

// Makes a part of a cell lighter as it burns. Returns the heat that the lost pieces take along.
double Pack::throwOut(int index) {
  mass_left_[index] = 1 - design_.lost_mass * chemistry_->burnt(progress_[index]);
  const double before = capacity_[index];
  capacity_[index] = full_capacity_[index] * mass_left_[index];
  const double heat =
      (before - capacity_[index]) * (temperature_[index] - start_temperature_[index]);
  ledger_.thrown_out += heat;
  return heat;
}

// Runs the reactions at one node. A hot node heats itself further, so the step is cut until the
// temperature changes only a little in each part.
double Pack::react(int cell, int index, double seconds) {
  constexpr double kLargestRise = 4;  // K in one part of a step
  constexpr double kCold = 330;       // K, below which nothing reacts
  double& temperature = temperature_[index];
  if (temperature < kCold) {
    return 0;
  }
  const CellVariation& variation = variations_[cell];
  double released = 0;
  double left = seconds;
  double part = seconds;
  while (left > 1e-12) {
    part = std::min(part, left);
    Progress next = progress_[index];
    const double heat =
        chemistry_->react(temperature, part * variation.speed, next) * variation.heat;
    const double rise = heat / cell_.heat_capacity;
    if (rise > kLargestRise * 10 * step_share_ / 4 && part > 1e-9) {
      part *= 0.5;
      continue;
    }
    progress_[index] = next;
    temperature += rise;
    released += heat * node_mass_[index];
    left -= part;
    part *= 1.5;
  }
  return released;
}

// An outburst spreads in all directions around the burning cell and fades with the distance. Each
// neighbour meets the slice that it covers as seen from there.
void Pack::spreadOutburst(int cell, double seconds) {
  const double heat = outburst_[cell] * (1 - std::exp(-seconds / design_.outburst_seconds));
  outburst_[cell] -= heat;
  const double pitch = 2 * cell_.radius + design_.spacing;
  for (const int neighbour : neighbours(cell)) {
    const int columns_apart = std::abs(neighbour % design_.columns - cell % design_.columns);
    const int rows_apart = std::abs(neighbour / design_.columns - cell / design_.columns);
    const double distance = pitch * std::hypot(columns_apart, rows_apart);
    const double slice = std::asin(cell_.radius / distance) / kPi;
    const double faded = (distance - 2 * cell_.radius) / design_.outburst_reach;
    warmByFlame(cell, neighbour, heat * design_.outburst_catch * slice * std::exp(-faded * faded));
  }
}

void Pack::warmByFlame(int cell, int neighbour, double heat) {
  const double top = kPi * cell_.radius * cell_.radius;
  const double side = 2 * cell_.radius * cell_.height;
  const double top_share = top / (top + side);
  const auto warm = [&](int index, double amount) {
    temperature_[index] += amount / capacity_[index];
    ledger_.caught += amount;
  };
  for (int sector = 0; sector < mesh_.sectors; ++sector) {
    for (int ring = 0; ring < mesh_.rings; ++ring) {
      const int index = node(neighbour, ring, sector, mesh_.layers - 1);
      warm(index, heat * top_share * node_mass_[index] * mesh_.layers / cell_.mass);
    }
  }
  if (!design_.filler.see_through) {
    return;  // a filled gap keeps the flame off the sides
  }
  const double facing = std::atan2(cell / design_.columns - neighbour / design_.columns,
                                   cell % design_.columns - neighbour % design_.columns);
  std::vector<double> weights(mesh_.sectors);
  double total = 0;
  for (int sector = 0; sector < mesh_.sectors; ++sector) {
    weights[sector] = std::max(0.0, std::cos(2 * kPi * sector / mesh_.sectors - facing));
    total += weights[sector];
  }
  for (int sector = 0; sector < mesh_.sectors; ++sector) {
    for (int layer = 0; layer < mesh_.layers; ++layer) {
      warm(node(neighbour, mesh_.rings - 1, sector, layer),
           heat * (1 - top_share) * weights[sector] / total / mesh_.layers);
    }
  }
}

std::vector<int> Pack::neighbours(int cell) const {
  std::vector<int> found;
  const int column = cell % design_.columns;
  const int row = cell / design_.columns;
  for (int other_row = std::max(0, row - 1); other_row <= std::min(design_.rows - 1, row + 1);
       ++other_row) {
    for (int other = std::max(0, column - 1); other <= std::min(design_.columns - 1, column + 1);
         ++other) {
      if (cellAt(other, other_row) != cell) {
        found.push_back(cellAt(other, other_row));
      }
    }
  }
  return found;
}

int Pack::burntCells() const {
  return int(std::count_if(results_.begin(), results_.end(),
                           [](const CellResult& result) { return result.burnt_at >= 0; }));
}

bool Pack::settled() const {
  // Cells of this kind stay safe in any oven below 127 C, so nothing cooler can light another one.
  constexpr double kSafe = 120 + kZeroCelsius;
  if (burntCells() == cell_count_) {
    return true;
  }
  const auto still_heating = [&](const Start& start) {
    return start.trigger == Trigger::kHeater ? results_[start.cell].burnt_at < 0
                                             : time_ < start.begins + start.short_seconds;
  };
  if (std::any_of(starts_.begin(), starts_.end(), still_heating)) {
    return false;
  }
  constexpr double kFlameOut = 500;  // J
  if (*std::max_element(outburst_.begin(), outburst_.end()) > kFlameOut) {
    return false;
  }
  return *std::max_element(temperature_.begin(),
                           temperature_.begin() + cell_count_ * nodes_per_cell_) < kSafe;
}

double Pack::averageTemperature(int cell) const {
  double weighted = 0;
  for (int index = cell * nodes_per_cell_; index < (cell + 1) * nodes_per_cell_; ++index) {
    weighted += temperature_[index] * node_mass_[index];
  }
  return weighted / cell_.mass;
}

double Pack::burntShare(int cell) const {
  double weighted = 0;
  for (int index = cell * nodes_per_cell_; index < (cell + 1) * nodes_per_cell_; ++index) {
    weighted += chemistry_->burnt(progress_[index]) * node_mass_[index];
  }
  return weighted / cell_.mass;
}

double Pack::flame(int cell) const {
  return outburst_[cell] / (cell_.mass * chemistry_->remainingHeat(chemistry_->start(1)));
}

double Pack::temperature(int cell, int ring, int sector, int layer) const {
  return temperature_[node(cell, ring, sector, layer)];
}

HeatLedger Pack::ledger() const {
  HeatLedger ledger = ledger_;
  for (size_t index = 0; index < temperature_.size(); ++index) {
    ledger.stored += capacity_[index] * (temperature_[index] - start_temperature_[index]);
  }
  return ledger;
}

void runToEnd(Pack& pack, double limit_seconds) {
  while (!pack.settled() && pack.time() < limit_seconds) {
    pack.advance(1);
  }
}

}  // namespace battery
