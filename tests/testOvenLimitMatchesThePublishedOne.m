function testOvenLimitMatchesThePublishedOne()
%The same rates gave the authors a limit between 127 and 128 C. My cell loses heat through its top as
%well, which moves the limit by about a degree.
parameters = battery.defaultParameters();
limit_C = parameters.published.criticalOven_C;
cooler = battery.cell.ovenTest(limit_C(1) - 1, parameters);
hotter = battery.cell.ovenTest(limit_C(2) + 2, parameters);
assert(isinf(cooler.runaway_s), 'a cell burned below the limit');
assert(isfinite(hotter.runaway_s), 'no cell burned above the limit');
end
