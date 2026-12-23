function rate = stateRate(state, externalHeating_Kps, parameters)
%STATERATE How fast the cell warms and uses up its two reactants. The state is the temperature (K)
%   followed by what is left of each reactant, from 1 down to 0.
reactions = parameters.reactions;
temperature = state(1);
left = max(state(2:3), 0);
speed = reactions.frequency_ps .* ...
    exp(-reactions.activationEnergy_Jpmol / (parameters.gasConstant_JpmolK * temperature));
used = speed .* left.^reactions.order;
rate = [externalHeating_Kps + sum(used .* reactions.temperatureRise_K); -used];
end
