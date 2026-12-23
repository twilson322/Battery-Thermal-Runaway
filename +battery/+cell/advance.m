function [time_s, states] = advance(rateFunction, span_s, state, parameters, stopFunction)
%ADVANCE Integrates the stiff cell equations over a time span. The optional stopFunction returns a
%   number that ends the run when it reaches zero.
solver = parameters.solver;
options = odeset('RelTol', solver.relativeTolerance, 'AbsTol', solver.absoluteTolerance, ...
    'MaxStep', solver.largestStep_s);
if nargin > 4
    options = odeset(options, 'Events', @(time, state) stopEvent(stopFunction(time, state)));
end
[time_s, states] = ode15s(@(~, state) rateFunction(state), span_s, state, options);
end

function [value, isTerminal, direction] = stopEvent(value)
isTerminal = 1;
direction = 0;
end
