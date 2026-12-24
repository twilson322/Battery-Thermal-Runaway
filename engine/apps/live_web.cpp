// The engine behind the project page, compiled to WebAssembly by tools/build_web.sh. The page keeps
// a few packs at once, each in its own slot.
#include <memory>

#include "battery/pack.hpp"

using namespace battery;

namespace {
constexpr int kSlots = 4, kCells = 24;
constexpr Mesh kMesh = {3, 8, 3};
constexpr int kPoints = kMesh.rings * kMesh.sectors;
constexpr int kValues = 3 + kPoints;

std::unique_ptr<Pack> slots[kSlots];
float sights[kCells * kValues];

enum FillerChoice { kAir, kFoam, kAerogel };

std::shared_ptr<const Chemistry> nickel() {
  static const std::shared_ptr<const Chemistry> chemistry = makeNickelChemistry();
  return chemistry;
}

std::unique_ptr<Pack> makePack(int filler, double spacing_mm, int cooled, double charge) {
  PackDesign design = packWith(filler == kAir    ? air()
                               : filler == kFoam ? plasticFoam()
                                                 : aerogel(),
                               spacing_mm, cooled);
  design.charge = charge;
  return std::make_unique<Pack>(design, CellDesign{}, nickel(), kMesh);
}

// A point seen from above, averaged over the height of the cell.
float seenFromAbove(const Pack& pack, int cell, int ring, int sector) {
  double sum = 0;
  for (int layer = 0; layer < kMesh.layers; ++layer) {
    sum += pack.temperature(cell, ring, sector, layer);
  }
  return float(sum / kMesh.layers - kZeroCelsius);
}
}  // namespace

extern "C" {

void live_create(int slot, int filler, double spacing_mm, int cooled, double charge) {
  slots[slot] = makePack(filler, spacing_mm, cooled, charge);
}

void live_short(int slot, int cell) {
  slots[slot]->ignite(shortIn(cell));
}

// Runs one pack on for a while and returns its clock.
double live_advance(int slot, double seconds) {
  slots[slot]->advance(seconds);
  return slots[slot]->time();
}

int live_settled(int slot) {
  return slots[slot]->settled();
}

// Fills, for every cell, its average temperature in C, whether it burned, its flame, and then every
// ring of every sector.
float* live_look(int slot) {
  const Pack& pack = *slots[slot];
  float* next = sights;
  for (int cell = 0; cell < kCells; ++cell) {
    *next++ = float(pack.averageTemperature(cell) - kZeroCelsius);
    *next++ = pack.result(cell).burnt_at >= 0;
    *next++ = float(pack.flame(cell));
    for (int sector = 0; sector < kMesh.sectors; ++sector) {
      for (int ring = 0; ring < kMesh.rings; ++ring) {
        *next++ = seenFromAbove(pack, cell, ring, sector);
      }
    }
  }
  return sights;
}

// How many cells of a fresh pack burn when these two fail together.
int live_pair(int filler, double spacing_mm, int cooled, int first, int second) {
  const std::unique_ptr<Pack> pack = makePack(filler, spacing_mm, cooled, 1);
  pack->ignite(shortIn(first));
  pack->ignite(shortIn(second));
  runToEnd(*pack, 7200);
  return pack->burntCells();
}
}
