# Battery Thermal Runaway

A simulation of a {cells}-cell battery pack that shows how a fire moves from cell to cell, checked against {comparisons} published burn tests, and used to find packs that stop the fire even when any two cells fail at once.

The project is built in three parts:

1. **One cell**: two measured reactions, a calorimeter test and an oven test (MATLAB).
2. **A whole pack**: heat through cells, metal strips, trays, filling and cooling plate, plus flames and vented gas, on a 3D mesh in every cell (C++).
3. **What stops the fire**: every pair of failing cells, random packs, less charge, and which unknowns matter most (C++).

Project page, with the engine running live: {siteUrl}

## Results

- With only air between the cells and no cooling, one failed cell in the middle burns all {cells}, even at {widest} mm of spacing. Among random packs, whose cells often burn less hot, {airOne}% spread at 2 mm.
- With foam or aerogel between the cells, the fire stopped in all {filledPacks} random packs after one failure.
- Two failed cells with a healthy one between them can burn the whole foam pack. At 2 mm of spacing without cooling, {foamPairs} of {allPairs} pairs spread, but only {neighborsSpread} of the {neighborPairs} pairs that sit side by side.
- With a cooling plate, {foamCooled} mm of foam or {gelCooled} mm of aerogel stops every pair. Without one, foam needs {foamAlone} mm.
- Heated single cells catch fire within {heaterError}% of the measured time on average, {heaterWorst}% at worst.
- For groups of cells, {groupsRight} of {groupsAll} outcomes match the tests.

## Limits

- Cells do not burst or throw out hot parts, and lose no mass.
- The share of the flame that reaches the next cell is fitted to the three-cell tests. No published test of a filled pack was available to compare with.
- When a fire jumps at {pairSpacing} mm in the three-cell tests, the model is slow ({pairModel} s, measured {pairTest} s).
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
- `tests`, `engine/tests`: {testCount} automated tests
- `tools`: the WebAssembly build and the page's data export

## References

- Chen and others (2020), reaction rates, heat properties and heated-cell tests of a 5 Ah 21700 cell, University of Warwick, WRAP 146838
- Shelke and others (2022), calorimeter and heater tests of a 5 Ah 21700 cell, Batteries
- Chen and others (2023), three-cell tests at different spacing and charge
- Torres-Castro and others (2020), stacks of five flat cells with metal plates, Journal of The Electrochemical Society
- Hatchard and others (2001) and Kim and others (2007), four-reaction model of cobalt-oxide cells
