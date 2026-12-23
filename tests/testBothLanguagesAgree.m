function testBothLanguagesAgree()
%The C++ engine and this model were written separately. In the same oven they must burn at the same
%time. The engine's results are in results/oven.json.
parameters = battery.defaultParameters();
engine = jsondecode(fileread(fullfile('..', 'results', 'oven.json')));
compared = engine([engine.oven] == 130 | [engine.oven] == 145 | [engine.oven] == 160);
for index = 1:numel(compared)
    mine = battery.cell.ovenTest(compared(index).oven, parameters);
    difference = compared(index).seconds / mine.runaway_s - 1;
    assert(abs(difference) < 0.05, '%.0f C: the engine is off by %.1f%%', ...
        compared(index).oven, 100 * difference);
end
end
