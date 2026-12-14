using Test

include(joinpath(@__DIR__, "..", "benchmarks", "ac_power.jl"))
using .BenchmarkPower: measure_on_ac

@testset "計測区間の前後で AC 接続を確認する" begin
    @test measure_on_ac(() -> :result; read_ac_status=() -> 0x01).value === :result

    for status in (0x00, 0xff, nothing)
        started = Ref(false)
        @test_throws ErrorException measure_on_ac(() -> (started[] = true); read_ac_status=() -> status)
        @test !started[]
    end

    statuses = [0x01, 0x00]
    @test_throws ErrorException measure_on_ac(() -> :result; read_ac_status=() -> popfirst!(statuses))
    @test isempty(statuses)
end
