function runStudy(name)
%RUNSTUDY Runs one named study and saves it to results/. Example: runStudy('oven')
repositoryRoot = fileparts(fileparts(mfilename('fullpath')));
addpath(repositoryRoot);
parameters = battery.defaultParameters();
battery.validateParameters(parameters);
switch name
    case 'calorimeter'
        result = battery.analysis.calorimeterStudy(parameters);
    case 'oven'
        result = battery.analysis.ovenStudy(parameters);
    otherwise
        error('battery:unknownStudy', 'Unknown study ''%s''. Use ''calorimeter'' or ''oven''.', name);
end
save('-v7', fullfile(repositoryRoot, 'results', [name '.mat']), 'result', 'parameters');
end
