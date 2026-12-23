function loss_Kps = lossToAir(temperature_K, air_K, parameters)
%LOSSTOAIR How fast a standing cell cools in still air. Warm air rises along its side, and the cell
%   also radiates.
stefanBoltzmann = 5.670374419e-8;
cell = parameters.cell;
area_m2 = 2 * pi * cell.radius_m * cell.height_m + pi * cell.radius_m^2;
difference_K = temperature_K - air_K;
transfer = 0.941145 * (abs(difference_K) / cell.height_m)^0.35;
loss_W = area_m2 * (transfer * difference_K + ...
    cell.emissivity * stefanBoltzmann * (temperature_K^4 - air_K^4));
loss_Kps = loss_W / (cell.mass_kg * cell.heatCapacity_JpkgK);
end
