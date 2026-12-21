include("timing.jl")
abspath(PROGRAM_FILE) == (@__FILE__) && require_ac_power()
include(joinpath(@__DIR__, "..", "simulation.jl"))

const Sim = SpinProjectionVAP
const PROJECTIONS = (:half, :full)

function measure_vap(reference)
    (; uhf, rule, config) = reference
    up, down = copy(uhf.orbitals_up), copy(uhf.orbitals_down)
    sample = measure_on_ac() do
        Sim.optimize_vap(up, down, config.nup, uhf.hopping, config.interaction,
                         rule, config.optimizer, config.vap_settings)
    end
    @assert sample.value.status === reference.status
    @assert sample.value.history == reference.history
    return sample
end

function collect_observables(directory, cases, references)
    rows = []
    for boundary in BOUNDARIES
        uhf_result = references[(:half, boundary, :lbfgs)].uhf
        @views spin_squared = Sim.spin_squared(uhf_result.orbitals_up[:, 1:CONDITIONS.nup],
                                               uhf_result.orbitals_down[:, 1:CONDITIONS.ndown])
        push!(rows, (boundary, :none, :UHF, :none, uhf_result.energy, uhf_result.E_kin, uhf_result.E_int,
                     spin_squared, spin_squared, missing, uhf_result.iterations, uhf_result.residual))
        for projection in PROJECTIONS
            pav = Sim.simulate(; CONDITIONS..., mode=:PAV, projection, boundary_condition=boundary)
            @assert pav.status === :converged
            for optimizer in METHODS
                reference = references[(projection, boundary, optimizer)]
                @assert reference.uhf.energy == uhf_result.energy
                @assert isapprox(reference.initial_projection.energy, pav.projected.energy;
                                 atol=reference.config.vap_settings.energy_tol, rtol=0)
            end
            state = pav.projected
            weight = projection === :half ? :even_spin_weight : :singlet_weight
            @assert state.energy ≈ state.E_kin + state.E_int
            push!(rows, (boundary, projection, :PAV, :none, state.energy, state.E_kin, state.E_int,
                         sum(state.spin_correlation), state.intrinsic_spin_squared, getproperty(state, weight),
                         missing, missing))
        end
    end
    for (projection, boundary, optimizer) in cases
        reference = references[(projection, boundary, optimizer)]
        state, last_update = reference.projected, last(reference.history)
        settings = reference.config.vap_settings
        weight = projection === :half ? :even_spin_weight : :singlet_weight
        @assert state.energy ≈ state.E_kin + state.E_int
        @assert isapprox(state.energy, last_update.energy; atol=settings.energy_tol, rtol=0)
        @assert last_update.iteration == length(reference.history) - 1
        @assert abs(last_update.delta_energy) <= settings.energy_tol && last_update.gradient_norm < settings.gradient_tol
        push!(rows, (boundary, projection, :VAP, optimizer, state.energy, state.E_kin, state.E_int,
                     sum(state.spin_correlation), state.intrinsic_spin_squared, getproperty(state, weight),
                     last_update.iteration, last_update.gradient_norm))
    end
    Sim.write_csv(joinpath(directory, "observables.csv"),
                  (:boundary, :projection, :stage, :optimizer, :energy, :E_kin, :E_int, :spin_squared,
                   :intrinsic_spin_squared, :projection_weight, :iterations, :residual_or_gradient), rows)
    Sim.write_csv(joinpath(directory, "vap_history.csv"),
                  (:projection, :boundary, :optimizer, keys(first(references[first(cases)].history))...),
                  ((projection, boundary, optimizer, values(update)...)
                   for (projection, boundary, optimizer) in cases
                   for update in references[(projection, boundary, optimizer)].history))
end

function benchmark_rule_batches()
    rule_cases = [(projection, method) for projection in PROJECTIONS for method in RULE_METHODS]
    rules = Dict(case => measure_rule_batch(Sim.projection_rule, case...).value for case in rule_cases)
    half = rules[(:half, :linear_system)].rule
    @assert half == rules[(:half, :quadrature)].rule
    @assert half == Sim.projection_rule(CONDITIONS.nsites, CONDITIONS.nup, :linear_system, :auto; projection=:half)
    @assert half.nodes == [1, -1] && half.beta == [0.0, Float64(π)] && half.weights == [0.5, 0.5]
    linear = rules[(:full, :linear_system)].rule
    quadrature = rules[(:full, :quadrature)].rule
    @assert length(linear.nodes) == length(quadrature.nodes) == CONDITIONS.points
    for field in (:nodes, :weights)
        difference = maximum(abs, getproperty(linear, field) - getproperty(quadrature, field))
        @assert difference <= CONDITIONS.points * eps(Float64)
        println("Maximum absolute difference in ", field, ": ", difference)
    end
    rule_rows = []
    for trial in 1:TRIALS
        for case in (isodd(trial) ? rule_cases : reverse(rule_cases))
            sample = measure_rule_batch(Sim.projection_rule, case...)
            @assert sample.value == rules[case] && iszero(sample.compile_time)
            push!(rule_rows, (case..., trial, CALLS_PER_BATCH, 1e6 * sample.time / CALLS_PER_BATCH, sample.compile_time))
        end
    end
    return rule_rows
end

function benchmark_half_projection(directory)
    require_ac_power()
    BLAS.set_num_threads(1)
    @assert Threads.nthreads() == 1
    @assert !ispath(directory) "出力先が既に存在します"
    println("Julia ", VERSION, " | Julia threads ", Threads.nthreads(), " | BLAS threads ",
            BLAS.get_num_threads(), " | ", Sys.KERNEL, " | ", first(Sys.cpu_info()).model)

    rule_rows = benchmark_rule_batches()
    println("projection_rule complete")

    cases = [(projection, boundary, optimizer)
             for boundary in BOUNDARIES for optimizer in METHODS for projection in PROJECTIONS]
    references = Dict()
    for case in cases
        require_ac_power()
        projection, boundary, optimizer = case
        reference = Sim.simulate(; CONDITIONS..., projection, boundary_condition=boundary, optimizer)
        @assert reference.uhf.converged && reference.status === :converged (case, reference.status)
        references[case] = reference
        measure_vap(reference)
    end
    vap_rows = []
    for trial in 1:TRIALS
        for case in (isodd(trial) ? cases : reverse(cases))
            sample = measure_vap(references[case])
            @assert iszero(sample.compile_time) (case, trial, sample.compile_time)
            push!(vap_rows, (case..., trial, 1e3 * sample.time, sample.compile_time))
        end
    end
    println("optimize_vap complete")

    require_ac_power()
    mkdir(directory)
    collect_observables(directory, cases, references)
    Sim.write_csv(joinpath(directory, "projection_rule_times.csv"),
                  (:projection, :method, :trial, :calls, :us_per_call, :jit_seconds), rule_rows)
    Sim.write_csv(joinpath(directory, "optimize_vap_times.csv"),
                  (:projection, :boundary, :optimizer, :trial, :ms, :jit_seconds), vap_rows)
end

if abspath(PROGRAM_FILE) == @__FILE__
    benchmark_half_projection(only(ARGS))
end
