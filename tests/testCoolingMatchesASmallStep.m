function testCoolingMatchesASmallStep()
%A warm cell loses heat, a cold one gains it, and a cell at the air's temperature does neither.
parameters = battery.defaultParameters();
assert(battery.cell.lossToAir(400, 300, parameters) > 0);
assert(battery.cell.lossToAir(300, 400, parameters) < 0);
assert(abs(battery.cell.lossToAir(300, 300, parameters)) < 1e-15);
end
