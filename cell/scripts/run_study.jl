# Runs the studies of single cells and pairs and saves them to results/.
#
#     julia -t auto --project=cell cell/scripts/run_study.jl          all of them
#     julia -t auto --project=cell cell/scripts/run_study.jl fit      one of them

using BatteryCell, JSON, Test

const B = BatteryCell

function save(name, result)
    path = joinpath(@__DIR__, "..", "..", "results", "cell_$name.json")
    write(path, JSON.json(result, 1) * "\n")
    println("results/cell_$name.json")
end

calorimeter() = save("calorimeter", B.calorimeter_test())

function fit()
    outburst, _ = B.fit_outburst()
    rows = map(B.PAIR_TESTS) do test
        found = B.burn_pair(test.charge, test.spacing; outburst)
        (;
            test.charge, spacing=1000test.spacing, peak=found.peak,
            seconds=isfinite(found.seconds) ? found.seconds : -1,
        )
    end
    save("fit", (; outburst.catch_, outburst.reach, outburst.seconds, pairs=rows))
end

const STUDIES = (; calorimeter, fit)

for (name, study) in pairs(STUDIES)
    isempty(ARGS) || string(name) in ARGS || continue
    study()
end
