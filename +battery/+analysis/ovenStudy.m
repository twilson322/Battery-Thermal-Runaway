function result = ovenStudy(parameters)
%OVENSTUDY Which ovens a cell can stand, and how long the others take to set it off.
result.oven_C = parameters.oven.temperatures_C;
tests = arrayfun(@(oven_C) battery.cell.ovenTest(oven_C, parameters), result.oven_C);
result.runaway_s = [tests.runaway_s];
result.hottest_C = [tests.hottest_C];
result.published = parameters.published;
fprintf('oven at %3.0f C: runaway after %.0f s\n', [result.oven_C; result.runaway_s]);
end
