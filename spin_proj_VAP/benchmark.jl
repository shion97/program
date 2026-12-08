using LinearAlgebra
using Printf
using Statistics

include("simulation.jl")

const OPTIMIZERS = (:steepest_descent, :lbfgs)
const TRIALS_PER_METHOD = 10
const BLAS_THREADS = 1

function measure_simulation(optimizer)
    sample = @timed SpinProjectionVAP.simulate(; optimizer)
    result = sample.value
    result.status === :converged || error("$optimizer が収束しませんでした")
    return (; sample.time, sample.compile_time, energy=result.projected.energy,
            iterations=result.history[end].iteration)
end

function compare_execution_times()
    BLAS.set_num_threads(BLAS_THREADS)
    warmup = map(measure_simulation, OPTIMIZERS)
    energy_tolerance = SpinProjectionVAP.VAP_SETTINGS.energy_tol
    @assert isapprox(warmup[1].energy, warmup[2].energy; atol=energy_tolerance, rtol=0)
    times = Dict(optimizer => Float64[] for optimizer in OPTIMIZERS)

    for trial in 1:TRIALS_PER_METHOD
        order = isodd(trial) ? OPTIMIZERS : reverse(OPTIMIZERS)
        for optimizer in order
            sample = measure_simulation(optimizer)
            iszero(sample.compile_time) || error("$optimizer の計測中に JIT コンパイルが発生しました")
            push!(times[optimizer], sample.time)
        end
    end

    println("Julia ", VERSION, " | Julia threads ", Threads.nthreads(), " | BLAS threads ", BLAS.get_num_threads())
    println(Sys.CPU_NAME, " | ", Sys.KERNEL)
    for (optimizer, result) in zip(OPTIMIZERS, warmup)
        samples = times[optimizer]
        @printf("%s: %.6f s (%.6f–%.6f s), %d updates, E = %.15f\n",
                optimizer, median(samples), minimum(samples), maximum(samples), result.iterations, result.energy)
    end
    @printf("Speedup: %.3f×\n", median(times[:steepest_descent]) / median(times[:lbfgs]))
end

compare_execution_times()
