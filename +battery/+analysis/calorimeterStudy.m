function result = calorimeterStudy(parameters)
%CALORIMETERSTUDY The calorimeter test next to three measured ones.
result = battery.cell.calorimeterTest(parameters);
result.published = parameters.published;
fprintf('self-heating from %.1f C (measured %.1f to %.1f), peak %.0f C (measured %.0f to %.0f)\n', ...
    result.onset_C, min(result.published.onset_C), max(result.published.onset_C), ...
    result.peak_C, min(result.published.peak_C), max(result.published.peak_C));
end
