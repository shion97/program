include("timing.jl")
abspath(PROGRAM_FILE) == (@__FILE__) && require_ac_power()
include(joinpath(@__DIR__, "..", "simulation.jl"))

function compare_projection_methods()
    BLAS.set_num_threads(1)
    @assert Threads.nthreads() == 1
    println("Julia ", VERSION, " | Julia threads ", Threads.nthreads(),
            " | BLAS threads ", BLAS.get_num_threads(), " | ", Sys.KERNEL, " | ", first(Sys.cpu_info()).model)
    println("method,boundary,projection,scope,trial,elapsed_ms,gc_ms,jit_ms,updates,energy")

    for optimizer in METHODS, boundary in BOUNDARIES
        cases = map(RULE_METHODS) do method
            make_case(SpinProjectionVAP, optimizer, boundary; unified=true, method)
        end
        linear, quadrature = map(case -> case.reference, cases)
        @assert linear.rule.nodes == quadrature.rule.nodes
        @assert maximum(abs, linear.rule.weights - quadrature.rule.weights) <=
                length(linear.rule.weights) * eps(Float64)
        for field in (:energy, :E_kin, :E_int, :singlet_weight)
            @assert isapprox(getproperty(linear.projected, field), getproperty(quadrature.projected, field);
                             atol=CONDITIONS.uhf_tol, rtol=0)
        end

        scopes = (:full, :vap)
        times = [Float64[] for method in RULE_METHODS, scope in scopes]
        sequence = ((1, 1), (2, 1), (2, 2), (1, 2))
        for (method_index, scope_index) in sequence
            measure(cases[method_index], Val(scopes[scope_index]))
        end
        for trial in 1:TRIALS
            order = isodd(trial) ? sequence : reverse(sequence)
            for (method_index, scope_index) in order
                case = cases[method_index]
                scope = scopes[scope_index]
                method = RULE_METHODS[method_index]
                sample = measure(case, Val(scope))
                @assert iszero(sample.compile_time) (optimizer, boundary, method, scope, trial)
                push!(times[method_index, scope_index], 1000 * sample.time)
                @printf("%s,%s,%s,%s,%d,%.6f,%.6f,%.6f,%d,%.15f\n",
                        optimizer, boundary, method, scope, trial, 1000 * sample.time, 1000 * sample.gctime,
                        1000 * sample.compile_time, case.reference.history[end].iteration,
                        case.reference.projected.energy)
            end
        end
        for (scope_index, scope) in enumerate(scopes)
            left, right = times[:, scope_index]
            @printf("summary %s %s %s | %.3f [%.3f, %.3f] | %.3f [%.3f, %.3f] | %+.2f%%\n",
                    optimizer, boundary, scope,
                    median(left), extrema(left)..., median(right), extrema(right)...,
                    100 * (median(right) / median(left) - 1))
        end
        flush(stdout)
    end
end

if abspath(PROGRAM_FILE) == @__FILE__
    compare_projection_methods()
end
