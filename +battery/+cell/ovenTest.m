function test = ovenTest(oven_C, parameters)
%OVENTEST Puts a cell at room temperature into a hot oven. test.runaway_s is infinite for a cell
%   that never runs away.
settings = parameters.oven;
air_K = oven_C + parameters.zeroCelsius_K;
runaway_K = settings.runaway_C + parameters.zeroCelsius_K;
rateFunction = @(state) battery.cell.stateRate(state, ...
    -battery.cell.lossToAir(state(1), air_K, parameters), parameters);
state = [settings.start_C + parameters.zeroCelsius_K; 1; 1];
[test.time_s, states] = battery.cell.advance(rateFunction, [0, settings.longest_s], state, ...
    parameters, @(~, now) now(1) - runaway_K);
test.temperature_K = states(:, 1);
test.hottest_C = max(test.temperature_K) - parameters.zeroCelsius_K;
test.runaway_s = inf;
if test.temperature_K(end) > runaway_K - 1
    test.runaway_s = test.time_s(end);
end
end
