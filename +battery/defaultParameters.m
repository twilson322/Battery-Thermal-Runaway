function parameters = defaultParameters()
%DEFAULTPARAMETERS Every number of the single-cell model, in SI units. The cell is a 5 Ah 21700 with
%   a nickel-rich cathode. Reaction rates come from Chen and others (2020), who measured the same
%   cell in a calorimeter.
parameters.zeroCelsius_K = 273.15;
parameters.gasConstant_JpmolK = 8.314462618;

cell.mass_kg = 0.0687;
cell.heatCapacity_JpkgK = 813;     % core and steel can together
cell.radius_m = 0.0105;
cell.height_m = 0.070;
cell.emissivity = 0.8;
parameters.cell = cell;

% The first reaction breaks the film on the anode. The second one is the runaway itself.
reactions.frequency_ps = [1.124e14; 6.387e11];
reactions.activationEnergy_Jpmol = [1.351e5; 1.316e5];
reactions.order = [1; 7.5];
reactions.temperatureRise_K = [55; 1.136 * 619.1];
parameters.reactions = reactions;

% Heat, wait and seek, the way a calorimeter finds where a cell begins to heat itself.
calorimeter.start_C = 50;
calorimeter.step_K = 5;
calorimeter.heatingRate_Kps = 5 / 60;
calorimeter.wait_s = 30 * 60;
calorimeter.seek_s = 10 * 60;
calorimeter.threshold_Kps = 0.02 / 60;
calorimeter.finished_Kps = 0.05 / 60;
calorimeter.longest_s = 48 * 3600;
parameters.calorimeter = calorimeter;

oven.start_C = 25;
oven.temperatures_C = [120, 126, 127, 128, 129, 130, 140, 150, 160];
oven.longest_s = 6 * 3600;
oven.runaway_C = 300;
parameters.oven = oven;

solver.relativeTolerance = 1e-6;
solver.absoluteTolerance = 1e-8;
solver.largestStep_s = 60;
parameters.solver = solver;

% Measured by Shelke and others (2022) on three cells: start of self-heating and peak.
published.onset_C = [93.08, 98.34, 93.42];
published.peak_C = [798.86, 741.42, 755.10];
published.criticalOven_C = [127, 128];     % computed by Chen and others with the same rates
parameters.published = published;
end
