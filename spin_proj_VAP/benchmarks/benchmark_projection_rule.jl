include("timing.jl")
abspath(PROGRAM_FILE) == (@__FILE__) && require_ac_power()
include(joinpath(@__DIR__, "..", "spin_projection.jl"))

function benchmark_projection_rule()
    BLAS.set_num_threads(1)
    @assert Threads.nthreads() == 1
    println("Julia ", VERSION, " | Julia threads ", Threads.nthreads(),
            " | BLAS threads ", BLAS.get_num_threads(), " | ", Sys.KERNEL, " | ", first(Sys.cpu_info()).model)

    references = map(RULE_METHODS) do method
        warmup = measure_rule_batch(projection_rule, :full, method)
        @assert length(warmup.value.rule.nodes) == length(warmup.value.rule.weights) == CONDITIONS.points
        return warmup.value
    end
    linear, quadrature = getproperty.(references, :rule)
    @assert linear.nodes == quadrature.nodes
    weight_difference = maximum(abs, linear.weights - quadrature.weights)
    @assert weight_difference <= CONDITIONS.points * eps(Float64)
    @printf("Maximum absolute weight difference: %.3e\n", weight_difference)

    # OBC と PBC は同じ引数を使うため、計測順がラベルに偏らないようにする。
    sequence = ((1, 1), (1, 2), (2, 2), (2, 1))
    times = [Float64[] for boundary in BOUNDARIES, method in RULE_METHODS]
    for trial in 1:TRIALS
        order = isodd(trial) ? sequence : reverse(sequence)
        for (boundary_index, method_index) in order
            method = RULE_METHODS[method_index]
            sample = measure_rule_batch(projection_rule, :full, method)
            @assert iszero(sample.compile_time) (BOUNDARIES[boundary_index], method, trial)
            @assert sample.value == references[method_index]
            push!(times[boundary_index, method_index], 1e6 * sample.time / CALLS_PER_BATCH)
        end
    end

    println("boundary,method,median_us,min_us,max_us,batches,calls_per_batch,jit_ms")
    for (boundary_index, boundary) in enumerate(BOUNDARIES), (method_index, method) in enumerate(RULE_METHODS)
        samples = times[boundary_index, method_index]
        @printf("%s,%s,%.3f,%.3f,%.3f,%d,%d,0\n",
                boundary, method, median(samples), extrema(samples)..., length(samples), CALLS_PER_BATCH)
    end
end

if abspath(PROGRAM_FILE) == @__FILE__
    benchmark_projection_rule()
end
