function testHeatMatchesTheTemperatureRise()
%Without heat loss, the cell warms by exactly what its reactions release.
parameters = battery.defaultParameters();
start = [440; 1; 1];
[~, states] = battery.cell.advance(@(state) battery.cell.stateRate(state, 0, parameters), ...
    [0, 2000], start, parameters);
last = states(end, :)';
released_K = sum((start(2:3) - last(2:3)) .* parameters.reactions.temperatureRise_K);
assert(abs(last(1) - start(1) - released_K) < 1e-3, 'heat appeared or vanished');
assert(last(1) > 900, 'the cell did not run away');
end
