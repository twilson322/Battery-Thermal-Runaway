function testParameterValidation()
%A setting in the wrong unit is rejected with a message that names it.
parameters = battery.defaultParameters();
battery.validateParameters(parameters);
variant = parameters;
variant.reactions.activationEnergy_Jpmol = [1.40; 1.36];
try
    battery.validateParameters(variant);
catch caught
    assert(~isempty(strfind(caught.message, 'J/mol')), caught.message); %#ok<STREMP>
    return
end
error('an activation energy in eV was accepted');
end
