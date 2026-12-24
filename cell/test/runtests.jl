using BatteryCell, JSON, Statistics, Test

const B = BatteryCell

"What the C++ engine found, saved by its studies."
engine(name) = JSON.parsefile(joinpath(@__DIR__, "..", "..", "results", "$name.json"))

@testset "One cell" begin
    @testset "It warms by exactly what its reactions release" begin
        reactions = B.Reactions()
        rate(state, _) = B.single_rate(B.Cell(), reactions, state, _ -> 0.0)
        start = [440.0, 1.0, 1.0]
        last = B.solve_single(rate, start, 2000.0).u[end]
        released = sum((start[2:3] .- last[2:3]) .* reactions.rise)
        @test last[1] - start[1] ≈ released atol = 1e-3
        @test last[1] > 900
    end

    @testset "A warm cell loses heat and a cold one gains it" begin
        @test B.loss_to_air(B.Cell(), 400, 300) > 0 > B.loss_to_air(B.Cell(), 300, 400)
        @test B.loss_to_air(B.Cell(), 300, 300) == 0
    end

    @testset "The calorimeter finds what was measured" begin
        # Three cells, by Shelke and others (2022).
        onsets, peaks = [93.08, 98.34, 93.42], [798.86, 741.42, 755.10]
        found = B.calorimeter_test()
        @test minimum(onsets) - 2 < found.onset < maximum(onsets) + 2
        @test found.peak ≈ mean(peaks) rtol = 0.11
    end

    @testset "It burns in an oven above the published limit" begin
        @test B.oven_test(126) == Inf
        @test B.oven_test(130) < 6 * 3600
    end
end

@testset "Two cells" begin
    @testset "The outburst explains the published tests" begin
        for test in B.PAIR_TESTS
            @test abs(B.miss(test, B.burn_pair(test.charge, test.spacing))) < 2
        end
    end

    @testset "Without an outburst no fire jumps" begin
        @test B.burn_pair(1.0, 0.002; outburst=B.Outburst(; catch_=0.0)).seconds == Inf
    end
end

@testset "Both languages agree" begin
    for row in engine("oven")
        row["oven"] in (130, 145, 160) || continue
        @test B.oven_test(row["oven"]) ≈ row["seconds"] rtol = 0.05
    end
    for row in engine("pairs")
        mine = B.burn_pair(row["charge"], row["spacing"] / 1000)
        @test isfinite(mine.seconds) == (row["seconds"] >= 0)
        isfinite(mine.seconds) || @test mine.peak ≈ row["peak"] atol = 5
    end
end
