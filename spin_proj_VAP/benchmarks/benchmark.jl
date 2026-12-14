include("timing.jl")
require_ac_power()
include(joinpath(@__DIR__, "..", "simulation.jl"))

function compare_execution_times()
    BLAS.set_num_threads(1)
    @assert Threads.nthreads() == 1
    cases = map(METHODS) do optimizer
        make_case(SpinProjectionVAP, optimizer, "OBC"; unified=true)
    end
    foreach(case -> measure(case, Val(:full)), cases)
    energy_tolerance = SpinProjectionVAP.VAP_SETTINGS.energy_tol
    @assert isapprox(cases[1].reference.projected.energy, cases[2].reference.projected.energy;
                     atol=energy_tolerance, rtol=0)
    times = Dict(optimizer => Float64[] for optimizer in METHODS)

    for trial in 1:TRIALS
        order = isodd(trial) ? (1, 2) : (2, 1)
        for index in order
            optimizer = METHODS[index]
            sample = measure(cases[index], Val(:full))
            iszero(sample.compile_time) || error("$optimizer の計測中に JIT コンパイルが発生しました")
            push!(times[optimizer], sample.time)
        end
    end

    println("Julia ", VERSION, " | Julia threads ", Threads.nthreads(), " | BLAS threads ", BLAS.get_num_threads())
    println(Sys.CPU_NAME, " | ", Sys.KERNEL)
    for (optimizer, case) in zip(METHODS, cases)
        result = case.reference
        samples = times[optimizer]
        @printf("%s: %.6f s (%.6f–%.6f s), %d updates, E = %.15f\n",
                optimizer, median(samples), minimum(samples), maximum(samples),
                result.history[end].iteration, result.projected.energy)
    end
    @printf("Speedup: %.3f×\n", median(times[:steepest_descent]) / median(times[:lbfgs]))
end

compare_execution_times()
