using LinearAlgebra
using Printf
using Statistics

if !isdefined(@__MODULE__, :BenchmarkPower)
    include("ac_power.jl")
end
using .BenchmarkPower

const METHODS = (:steepest_descent, :lbfgs)
const RULE_METHODS = (:linear_system, :quadrature)
const BOUNDARIES = ("OBC", "PBC")
const TRIALS = 10
const CALLS_PER_BATCH = 1_000
const CONDITIONS = (; nsites=50, nup=25, ndown=25, hopping=1.0, interaction=4.0,
                    mode=:VAP, points=13, orbital_source=:uhf,
                    density_mode=:manual, density_amplitude=0.2, density_csv=nothing,
                    flipped_sites=nothing, uhf_mixing=0.25, uhf_tol=1e-8, uhf_maxiter=10_000)

function make_case(source, optimizer, boundary; unified, method=:linear_system)
    require_ac_power()
    keywords = unified ? (; optimizer) : (;)
    run_full() = source.simulate(; CONDITIONS..., boundary_condition=boundary, method, keywords...)
    reference = run_full()
    require_ac_power()
    @assert reference.uhf.converged && reference.status === :converged
    uhf = reference.uhf
    settings = reference.config.vap_settings
    arguments = unified ? (optimizer, settings) : (settings,)
    optimize = source.optimize_vap
    return (; run_full, optimize, uhf, rule=reference.rule, arguments, reference)
end

function rule_batch(projection_rule, projection, method)
    rule = projection_rule(CONDITIONS.nsites, CONDITIONS.nup, method, CONDITIONS.points; projection)
    checksum = rule.weights[1]
    for _ in 2:CALLS_PER_BATCH
        rule = projection_rule(CONDITIONS.nsites, CONDITIONS.nup, method, CONDITIONS.points; projection)
        checksum += rule.weights[1]
    end
    return (; rule, checksum)
end

function measure_rule_batch(projection_rule, projection, method)
    return measure_on_ac(() -> rule_batch(projection_rule, projection, method))
end

function measure(case, ::Val{:full})
    sample = measure_on_ac(case.run_full)
    @assert sample.value.status === :converged
    @assert sample.value.history[end] == case.reference.history[end]
    return sample
end

function measure(case, ::Val{:vap})
    up = copy(case.uhf.orbitals_up)
    down = copy(case.uhf.orbitals_down)
    sample = measure_on_ac() do
        case.optimize(up, down, CONDITIONS.nup, case.uhf.hopping,
                      CONDITIONS.interaction, case.rule, case.arguments...)
    end
    @assert sample.value.status === :converged
    @assert sample.value.history[end] == case.reference.history[end]
    return sample
end
