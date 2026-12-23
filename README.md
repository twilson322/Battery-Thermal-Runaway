# Battery Thermal Runaway

A simulation of a 24-cell battery pack that shows how a fire moves from cell to cell, checked against 25 published burn tests, and used to find packs that stop the fire even when any two cells fail at once.

The project is built in three parts:

1. **One cell**: two measured reactions, a calorimeter test and an oven test (MATLAB).
2. **A whole pack**: heat through cells, metal strips, trays, filling and cooling plate, plus flames and vented gas, on a 3D mesh in every cell (C++).
3. **What stops the fire**: every pair of failing cells, random packs, less charge, and which unknowns matter most (C++).

Project page, with the engine running live: https://whoistristanwilson.com/battery-thermal-runaway/

## Results

- With only air between the cells and no cooling, one failed cell in the middle burns all 24, even at 8 mm of spacing. Among random packs, whose cells often burn less hot, 34% spread at 2 mm.
- With foam or aerogel between the cells, the fire stopped in all 8,000 random packs after one failure.
- Two failed cells with a healthy one between them can burn the whole foam pack. At 2 mm of spacing without cooling, 62 of 276 pairs spread, but only 4 of the 38 pairs that sit side by side.
- With a cooling plate, 2 mm of foam or 1 mm of aerogel stops every pair. Without one, foam needs 10 mm.
- Heated single cells catch fire within 8% of the measured time on average, 18% at worst.
- For groups of cells, 13 of 15 outcomes match the tests.

## Limits

- Cells do not burst or throw out hot parts, and lose no mass.
- The share of the flame that reaches the next cell is fitted to the three-cell tests. No published test of a filled pack was available to compare with.
- When a fire jumps at 2 mm in the three-cell tests, the model is slow (243 s, measured 109 s).
- The results are not a safety rating.

## Running It

The pack needs CMake and a C++17 compiler.

```
cmake -S engine -B build
cmake --build build
./build/battery_tests
./build/burn --filler foam --spacing 2 --cell 8 --cell 10 --no-cooling
./build/study              # every study, about an hour on two cores, or name one
```

The single cell needs MATLAB.

```matlab
cd tests
runAllTests                % after the C++ study 'oven', which it compares with
cd ../scripts
runStudy('calorimeter')
runStudy('oven')
```

Then `python3 tools/export_web_data.py <site page folder> <site projects.json>` writes the page's data and this README from `results/`.

## Layout

- `+battery`: the single cell and its parameters
- `engine/include`, `engine/src`: reactions, the pack, stacks of flat cells, random packs and the published tests
- `engine/apps`: `burn` runs one pack, `study` runs the studies, `live_web` is the page's interface
- `tests`, `engine/tests`: 21 automated tests
- `tools`: the WebAssembly build and the page's data export

## References

- Chen and others (2020), reaction rates, heat properties and heated-cell tests of a 5 Ah 21700 cell, University of Warwick, WRAP 146838
- Shelke and others (2022), calorimeter and heater tests of a 5 Ah 21700 cell, Batteries
- Chen and others (2023), three-cell tests at different spacing and charge
- Torres-Castro and others (2020), stacks of five flat cells with metal plates, Journal of The Electrochemical Society
- Hatchard and others (2001) and Kim and others (2007), four-reaction model of cobalt-oxide cells
