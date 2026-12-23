function test = calorimeterTest(parameters)
%CALORIMETERTEST A simulated heat-wait-seek test. The calorimeter warms the cell in steps and waits
%   after each one. Once the cell warms on its own, the calorimeter only follows, so that no heat
%   leaves the cell.
settings = parameters.calorimeter;
insulated = @(state) battery.cell.stateRate(state, 0, parameters);
heated = @(state) battery.cell.stateRate(state, settings.heatingRate_Kps, parameters);

state = [settings.start_C + parameters.zeroCelsius_K; 1; 1];
test.time_s = 0;
test.temperature_K = state(1);
    function run(rateFunction, duration_s, varargin)
        [time_s, states] = battery.cell.advance(rateFunction, [0, duration_s], state, ...
            parameters, varargin{:});
        test.temperature_K = [test.temperature_K; states(2:end, 1)];
        test.time_s = [test.time_s; test.time_s(end) + time_s(2:end)];
        state = states(end, :)';
    end

selfHeating_Kps = 0;
while selfHeating_Kps < settings.threshold_Kps
    run(insulated, settings.wait_s);
    before_K = state(1);
    run(insulated, settings.seek_s);
    selfHeating_Kps = (state(1) - before_K) / settings.seek_s;
    if selfHeating_Kps < settings.threshold_Kps
        run(heated, settings.step_K / settings.heatingRate_Kps);
    end
end
test.onset_C = state(1) - parameters.zeroCelsius_K;
test.onset_s = test.time_s(end);

% The first part ends in the runaway and the second one when the cell has nearly stopped warming.
runaway_K = parameters.oven.runaway_C + parameters.zeroCelsius_K;
run(insulated, settings.longest_s, @(~, now) now(1) - runaway_K);
test.runaway_s = test.time_s(end);
heatingRate = @(now) [1, 0, 0] * insulated(now);
run(insulated, settings.longest_s, @(~, now) heatingRate(now) - settings.finished_Kps);
test.peak_C = state(1) - parameters.zeroCelsius_K;
end
