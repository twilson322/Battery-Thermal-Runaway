function validateParameters(parameters)
%VALIDATEPARAMETERS Stops with a message that names the first setting that makes no sense.
requirePositive(parameters.cell.mass_kg, 'cell.mass_kg');
requirePositive(parameters.cell.heatCapacity_JpkgK, 'cell.heatCapacity_JpkgK');
requirePositive(parameters.cell.radius_m, 'cell.radius_m');
requirePositive(parameters.cell.height_m, 'cell.height_m');
require(parameters.cell.emissivity > 0 && parameters.cell.emissivity <= 1, ...
    'cell.emissivity must be above 0 and at most 1');
requirePositive(parameters.reactions.frequency_ps, 'reactions.frequency_ps');
require(all(parameters.reactions.activationEnergy_Jpmol > 1e4), ...
    'reactions.activationEnergy_Jpmol must be in J/mol, not eV or kJ/mol');
require(all(parameters.reactions.order >= 1), 'reactions.order must be at least 1');
requirePositive(parameters.calorimeter.step_K, 'calorimeter.step_K');
requirePositive(parameters.calorimeter.threshold_Kps, 'calorimeter.threshold_Kps');
requirePositive(parameters.solver.relativeTolerance, 'solver.relativeTolerance');
end

function requirePositive(value, name)
require(all(value > 0), [name ' must be positive']);
end

function require(condition, message)
if ~condition
    error('battery:invalidParameter', '%s', message);
end
end
