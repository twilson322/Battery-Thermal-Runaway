# Battery Thermal Runaway

A simulation of a {cells}-cell battery pack that shows how a fire moves from cell to cell, checked against {comparisons} published burn tests, and used to find packs that stop the fire even when any two cells fail at once.

The project is built in three parts:

1. **One and two cells**: two measured reactions, calorimeter and oven tests, and how a burning cell heats the one beside it, fitted to published tests (Julia, with SciML's stiff solvers).
2. **A whole pack**: heat through cells, metal strips, trays, filling and cooling plate, plus the gas, flames and pieces that a burning cell throws out, on a 3D mesh in every cell (C++).
3. **What stops the fire**: every pair of failing cells, random packs, less charge, and which unknowns matter most (C++).

Project page, with the engine running live: {siteUrl}

## Results

- With {airUnsafe} mm of air between the cells and no cooling, one failed cell in the middle burns all {cells}. With {airSafe} mm the fire stays in one cell. Among random packs, whose cells often burn less hot, {airOne}% spread at {shown} mm.
- With foam or aerogel between the cells, the fire spread in {filledSpread} of {filledPacks} random packs after one failure.
- Two failed cells with a healthy one between them can burn the whole foam pack. At 2 mm of spacing without cooling, {foamPairs} of {allPairs} pairs spread, but only {neighborsSpread} of the {neighborPairs} pairs that sit side by side.
- With a cooling plate, {foamCooled} mm of foam or {gelCooled} mm of aerogel stops every pair. Without one, foam needs {foamAlone} mm.
- Heated single cells catch fire within {heaterError}% of the measured time on average, {heaterWorst}% at worst. The two tests with the strongest heaters disagree with each other, so that no model with a smooth line through them can stay below {leastWorst}%.
- For groups of cells, {groupsRight} of {groupsAll} outcomes match the tests. When the fire jumps at {pairSpacing} mm it takes {pairModel} s, measured {pairTest} s.

## Limits

- Three numbers for the heat that a burning cell throws at the next one are fitted to the six tests of cells side by side, so those tests are not an independent check.
- No published test of a filled pack was available to compare with. In filled packs every cell is assumed to keep its hot material inside, which is the worst case for the cells around it.
- The model keeps about a third of all heat inside a burning cell, and calorimeters measured 17% to 24%.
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

One and two cells need Julia.

```
julia --project=cell -e 'using Pkg; Pkg.instantiate(); Pkg.test()'
julia -t auto --project=cell cell/scripts/run_study.jl
```

Then `python3 tools/export_web_data.py <site page folder> <site projects.json>` writes the page's data and this README from `results/`.

## Layout

- `cell`: one and two cells, and the fit
- `engine/include`, `engine/src`: reactions, the pack, stacks of flat cells, random packs and the published tests
- `engine/apps`: `burn` runs one pack, `study` runs the studies, `live_web` is the page's interface
- `cell/test`, `engine/tests`: {testCount} automated tests
- `tools`: the WebAssembly build and the page's data export

## References

- Chen and others (2020), reaction rates, heat properties and heated-cell tests of a 5 Ah 21700 cell, University of Warwick, WRAP 146838
- Shelke and others (2022), calorimeter and heater tests of a 5 Ah 21700 cell, Batteries
- Chen and others (2023), three-cell tests at different spacing and charge
- Torres-Castro and others (2020), stacks of five flat cells with metal plates, Journal of The Electrochemical Society
- Hatchard and others (2001) and Kim and others (2007), four-reaction model of cobalt-oxide cells
