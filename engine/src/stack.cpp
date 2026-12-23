#include "battery/stack.hpp"

#include <algorithm>
#include <cmath>

namespace battery {
namespace {

struct Slab {
  double thickness, conductivity, heat_per_volume;
  int cell;  // -1 for plates and boards
};

struct Point {
  double temperature, capacity;  // K, J/(m2 K)
  int cell;
  Progress progress;
};

// Boards at both ends, cells and plates in between.
std::vector<Slab> slabsOf(const StackDesign& design) {
  const Slab board = {design.board_thickness, design.board_conductivity,
                      design.board_heat_per_volume, -1};
  std::vector<Slab> slabs = {board};
  for (int cell = 0; cell < design.cells; ++cell) {
    if (cell > 0 && design.plate_thickness > 0) {
      slabs.push_back(
          {design.plate_thickness, design.plate.conductivity, design.plate.heat_per_volume, -1});
    }
    slabs.push_back({design.cell_thickness, design.cell_conductivity,
                     design.cell_density * design.cell_heat_capacity, cell});
  }
  slabs.push_back(board);
  return slabs;
}

class Stack {
 public:
  Stack(const StackDesign& design, const Chemistry& chemistry, int points_per_cell)
      : design_(design), chemistry_(chemistry), front_(design.cells, -1), back_(design.cells, -1) {
    const std::vector<Slab> slabs = slabsOf(design);
    for (size_t index = 0; index < slabs.size(); ++index) {
      addSlab(slabs[index], points_per_cell,
              index == 0 ? 0 : contact(slabs[index - 1], slabs[index]));
    }
    step_ = 1e9;
    for (size_t index = 0; index < points_.size(); ++index) {
      const double left = index > 0 ? conductance_[index] : 0;
      const double right = index + 1 < points_.size() ? conductance_[index + 1] : 0;
      step_ = std::min(step_, 0.4 * points_[index].capacity / (left + right + 100));
    }
  }

  void advance() {
    std::vector<double> flow(points_.size() + 1, 0.0);
    for (size_t index = 1; index < points_.size(); ++index) {
      flow[index] =
          conductance_[index] * (points_[index - 1].temperature - points_[index].temperature);
    }
    constexpr double kEndTransfer = 10;  // W/(m2 K) from the outside of the boards
    flow.front() = kEndTransfer * (design_.air_temperature - points_.front().temperature);
    flow.back() = kEndTransfer * (points_.back().temperature - design_.air_temperature);
    lost_ += (flow.back() - flow.front()) * step_;
    for (size_t index = 0; index < points_.size(); ++index) {
      Point& point = points_[index];
      const double edge = edgeLoss(point) * step_;
      lost_ += edge;
      point.temperature += ((flow[index] - flow[index + 1]) * step_ - edge) / point.capacity;
      if (point.cell >= 0) {
        react(point);
      }
    }
    time_ += step_;
    recordFronts();
  }

  double time() const { return time_; }

  StackResult result() const {
    StackResult result;
    for (int cell = 0; cell < design_.cells; ++cell) {
      result.burnt_at.push_back(front_[cell]);
      result.crossing.push_back(back_[cell] < 0 ? -1 : back_[cell] - front_[cell]);
    }
    result.hottest = hottest_;
    double stored = 0;
    for (const Point& point : points_) {
      stored += point.capacity * (point.temperature - design_.air_temperature);
    }
    result.heat_error = std::abs(released_ - lost_ - stored) / released_;
    return result;
  }

 private:
  double contact(const Slab& before, const Slab& after) const {
    return before.cell >= 0 && after.cell >= 0 ? design_.cell_to_cell : design_.cell_to_plate;
  }

  void addSlab(const Slab& slab, int points_per_cell, double contact_resistance) {
    const int count = slab.cell >= 0 ? points_per_cell : (slab.conductivity > 100 ? 1 : 4);
    const double width = slab.thickness / count;
    const double half = 0.5 * width / slab.conductivity;
    for (int index = 0; index < count; ++index) {
      const double resistance = index > 0 ? 2 * half : half + last_half_ + contact_resistance;
      conductance_.push_back(1 / resistance);
      points_.push_back({design_.air_temperature, slab.heat_per_volume * width, slab.cell,
                         chemistry_.start(design_.charge)});
    }
    last_half_ = half;
  }

  double edgeLoss(const Point& point) const {
    const double perimeter = 2 * (design_.cell_width + design_.cell_length);
    const double thickness =
        point.cell >= 0 ? point.capacity / (design_.cell_density * design_.cell_heat_capacity) : 0;
    const double edge_per_area = perimeter * thickness / (design_.cell_width * design_.cell_length);
    return design_.edge_transfer * edge_per_area * (point.temperature - design_.air_temperature);
  }

  void react(Point& point) {
    constexpr double kLargestRise = 3;  // K in one part of a step
    const double mass = point.capacity / design_.cell_heat_capacity;
    double nail = 0;
    double retained = design_.retained_heat;
    if (point.cell == 0) {
      const double cell_mass =
          design_.cell_density * design_.cell_thickness * design_.cell_width * design_.cell_length;
      const double nail_heat = design_.nail_energy / cell_mass;
      nail = time_ < design_.nail_seconds ? nail_heat / design_.nail_seconds : 0;
      retained -= nail_heat / chemistry_.remainingHeat(chemistry_.start(design_.charge));
    }
    double left = step_;
    double part = step_;
    while (left > 1e-12) {
      part = std::min(part, left);
      Progress next = point.progress;
      const double heat = retained * chemistry_.react(point.temperature, part, next) + nail * part;
      const double rise = heat / design_.cell_heat_capacity;
      if (rise > kLargestRise && part > 1e-9) {
        part *= 0.5;
        continue;
      }
      point.progress = next;
      point.temperature += rise;
      released_ += heat * mass;
      left -= part;
      part *= 1.5;
    }
  }

  // The reaction front passes a face of a cell when that face gets hot.
  void recordFronts() {
    constexpr double kRunaway = 300 + kZeroCelsius;
    std::vector<double> sum(design_.cells), count(design_.cells);
    for (size_t index = 0; index < points_.size(); ++index) {
      const Point& point = points_[index];
      if (point.cell < 0) {
        continue;
      }
      sum[point.cell] += point.temperature;
      count[point.cell] += 1;
      const bool first = points_[index - 1].cell != point.cell;
      const bool last = points_[index + 1].cell != point.cell;
      if (first && front_[point.cell] < 0 && point.temperature > kRunaway) {
        front_[point.cell] = time_;
      }
      if (last && back_[point.cell] < 0 && point.temperature > kRunaway) {
        back_[point.cell] = time_;
      }
    }
    for (int cell = 0; cell < design_.cells; ++cell) {
      hottest_ = std::max(hottest_, sum[cell] / count[cell]);
    }
  }

  StackDesign design_;
  const Chemistry& chemistry_;
  std::vector<Point> points_;
  std::vector<double> conductance_;  // W/(m2 K) between a point and the one before it
  std::vector<double> front_, back_;
  double last_half_ = 0, step_ = 0, time_ = 0, hottest_ = 0;
  double released_ = 0, lost_ = 0;  // J/m2
};
}  // namespace

int StackResult::burntCells() const {
  return int(std::count_if(burnt_at.begin(), burnt_at.end(), [](double at) { return at >= 0; }));
}

StackResult burnStack(const StackDesign& design, const Chemistry& chemistry, double seconds,
                      int points_per_cell) {
  Stack stack(design, chemistry, points_per_cell);
  while (stack.time() < seconds) {
    stack.advance();
  }
  return stack.result();
}

}  // namespace battery
