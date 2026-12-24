# Finds how much of an outburst reaches the next cell, how far, and how fast, from the six
# published tests of cells side by side.

const PEAK_ERROR = 15.0   # K that a peak may be off
const TIME_ERROR = 0.2    # the same for the logarithm of a time
const SAFE_PEAK = 130.0   # C, about where a cell begins to burn

"How far one simulated test is from the measured one, in allowed errors."
function miss(test::PairTest, result)
    if isfinite(test.seconds) && isfinite(result.seconds)
        return log(result.seconds / test.seconds) / TIME_ERROR
    elseif isfinite(test.seconds)
        return 4 + max(SAFE_PEAK + 40 - result.peak, 0) / PEAK_ERROR
    elseif isfinite(result.seconds)
        return 4 + 200 / result.seconds
    end
    return (result.peak - test.peak) / PEAK_ERROR
end

outburst_from(logs) = Outburst(; catch_=exp(logs[1]), reach=exp(logs[2]), seconds=exp(logs[3]))

function total_miss(logs, tests)
    outburst = outburst_from(logs)
    results = Vector{Float64}(undef, length(tests))
    Threads.@threads for k in eachindex(tests)
        results[k] = miss(tests[k], burn_pair(tests[k].charge, tests[k].spacing; outburst))
    end
    return sum(abs2, results)
end

"The outburst that explains the tests best: a coarse search, then a fine one from its best point."
function fit_outburst(tests=PAIR_TESTS; tries=60)
    coarse = vec([log.([a, b, c]) for a in (0.7, 1.2, 2.0), b in (0.003, 0.005), c in (15.0, 80.0)])
    start = argmin(logs -> total_miss(logs, tests), coarse)
    options = Optim.Options(; iterations=tries)
    found = optimize(logs -> total_miss(logs, tests), start, NelderMead(), options)
    return outburst_from(Optim.minimizer(found)), Optim.minimum(found)
end
