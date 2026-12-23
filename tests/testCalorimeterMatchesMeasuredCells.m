function testCalorimeterMatchesMeasuredCells()
%Self-heating starts within the measured spread, and the peak is within 10% of the measured mean.
parameters = battery.defaultParameters();
test = battery.cell.calorimeterTest(parameters);
published = parameters.published;
assert(test.onset_C > min(published.onset_C) - 2 && test.onset_C < max(published.onset_C) + 2, ...
    'self-heating starts at %.1f C', test.onset_C);
assert(abs(test.peak_C / mean(published.peak_C) - 1) < 0.1, 'the peak is %.0f C', test.peak_C);
end
