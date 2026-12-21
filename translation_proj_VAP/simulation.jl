module TranslationVAP

using Dates
using Random
using SHA
using Plots
include("uhf.jl")
include("translation_projection.jl")
export simulate, project_translation, save_results

# 計算条件と UHF の設定は uhf.jl の冒頭
calculation_mode = :VAP                  # :UHF, :PAV, :VAP
momentum_number = L ÷ 2                  # 0 ≤ m < L
vap_optimizer = :lbfgs                   # :lbfgs, :steepest_descent
initial_orbitals = :random               # :uhf, :random, :load_orbitals
orbital_input_dir = nothing              # :load_orbitals の入力フォルダ
random_seed = 1234
output_root = joinpath(@__DIR__, "results_vault") # 生成物の出力先

const VAP_SETTINGS = (
    initial_step=1.0,
    min_step=1e-12,
    backtrack_factor=0.5,
    armijo_constant=1e-4,
    gradient_tol=1e-8,
    maxiter=10_000,
    memory=10,
)
const STEEPEST_DESCENT_SETTINGS = merge(VAP_SETTINGS, (; initial_step=0.1))

const ENERGY_ROUNDOFF_ULPS = 8
const SIMULATION_SOURCES = ("simulation.jl", "uhf.jl", "translation_projection.jl", "output.jl")
const SOURCE_SHA256 = bytes2hex(sha256(join((
    bytes2hex(open(sha256, joinpath(@__DIR__, filename))) for filename in SIMULATION_SOURCES
), '\n')))

function rotate_basis(orbitals, rotation)
    nvirtual, noccupied = size(rotation)
    generator = [zeros(noccupied, noccupied)  -rotation';
                 rotation                      zeros(nvirtual, nvirtual)]
    return orbitals * exp(generator)
end

function lbfgs_direction(gradient, corrections)
    isempty(corrections) && return -gradient
    direction = copy(gradient)
    coefficients = zeros(Float64, length(corrections))
    for index in reverse(eachindex(corrections))
        displacement, gradient_change, curvature = corrections[index]
        coefficients[index] = real(dot(displacement, direction)) / curvature
        direction .-= coefficients[index] .* gradient_change
    end
    _, latest_gradient_change, latest_curvature = last(corrections)
    direction .*= latest_curvature / sum(abs2, latest_gradient_change)
    for index in eachindex(corrections)
        displacement, gradient_change, curvature = corrections[index]
        coefficient = real(dot(gradient_change, direction)) / curvature
        direction .+= (coefficients[index] - coefficient) .* displacement
    end
    return -direction
end


function optimize_vap(orbitals_up, orbitals_down, evaluate, optimizer, settings)
    0 < settings.min_step <= settings.initial_step < Inf &&
        0 < settings.backtrack_factor < 1 && 0 < settings.armijo_constant < 1 &&
        settings.memory isa Integer && settings.memory >= 1 && settings.maxiter isa Integer &&
        settings.maxiter >= 1 && 0 < settings.gradient_tol < Inf ||
        throw(ArgumentError("VAP 設定が不正です"))
    pack(state) = 2 .* vcat(vec(state.gradient_up), vec(state.gradient_down))
    current = evaluate(orbitals_up, orbitals_down)
    initial_projection = current
    gradient = pack(current)
    corrections = Tuple{Vector{ComplexF64}, Vector{ComplexF64}, Float64}[]
    history = [(; iteration=0, current.energy, current.weight, gradient_norm=norm(gradient), step=0.0)]
    status = :max_iterations
    for iteration in 1:settings.maxiter
        norm(gradient) <= settings.gradient_tol && break
        direction = optimizer === :lbfgs ? lbfgs_direction(gradient, corrections) : -0.5 .* gradient
        slope = real(dot(gradient, direction))
        if !(slope < 0)
            empty!(corrections)
            direction = -gradient
            slope = -sum(abs2, gradient)
        end
        step = settings.initial_step
        accepted = false
        split = length(current.gradient_up)
        # 射影核の和に含まれる丸め誤差は規格化時に 1/weight 倍になる。
        roundoff = ENERGY_ROUNDOFF_ULPS * eps(max(1.0, abs(current.E_kin) + abs(current.E_int))) / current.weight
        while step >= settings.min_step
            displacement = step .* direction
            trial_up = rotate_basis(orbitals_up, reshape(displacement[1:split], size(current.gradient_up)))
            trial_down = rotate_basis(orbitals_down, reshape(displacement[split+1:end], size(current.gradient_down)))
            trial = try
                evaluate(trial_up, trial_down)
            catch exception
                exception isa DomainError || rethrow()
                step *= settings.backtrack_factor
                continue
            end
            change = trial.energy - current.energy
            next_gradient = pack(trial)
            # 丸め誤差でエネルギー差を判定できない場合だけ勾配の減少を使う。
            near_precision = -step*slope <= roundoff && abs(change) <= roundoff &&
                             norm(next_gradient) < norm(gradient)
            armijo = -step*slope > roundoff && change <= settings.armijo_constant * step * slope
            if armijo || near_precision
                difference = next_gradient - gradient
                curvature = real(dot(displacement, difference))
                if optimizer === :lbfgs && 0 < curvature < Inf
                    length(corrections) == settings.memory && popfirst!(corrections)
                    push!(corrections, (displacement, difference, curvature))
                end
                orbitals_up, orbitals_down = trial_up, trial_down
                current, gradient = trial, next_gradient
                push!(history, (; iteration, current.energy, current.weight, gradient_norm=norm(gradient), step))
                accepted = true
                break
            end
            step *= settings.backtrack_factor
        end
        if !accepted
            if !isempty(corrections)
                empty!(corrections)
                continue
            end
            status = :line_search_failed
            break
        end
    end
    norm(gradient) <= settings.gradient_tol && (status = :converged)
    return (; orbitals_up, orbitals_down, status, history, initial_projection)
end

function load_orbitals(directory)
    directory isa AbstractString || throw(ArgumentError("orbital_input_dir を指定してください"))
    inputs = [filename => read(joinpath(directory, filename))
              for filename in ("orbitals_up.csv", "orbitals_down.csv")]
    up, down = [parse.(ComplexF64, readdlm(IOBuffer(bytes), ',', String; skipstart=1)) for (_, bytes) in inputs]
    return up, down, inputs
end

function simulate(; nsites::Integer=L, nup::Integer=N_up, ndown::Integer=N_down, hopping::Real=t, interaction::Real=U,
                  boundary_condition=boundary, mode=calculation_mode, momentum::Integer=momentum_number,
                  initial=initial_orbitals, orbital_source=initial, orbital_directory=orbital_input_dir, seed=random_seed,
                  density_mode=initial_mode, density_amplitude=initial_density_amplitude, density_csv=input_csv,
                  flipped_sites=flip_sites,
                  uhf_mixing=mixing, uhf_tol=tol, uhf_maxiter=maxiter, optimizer=vap_optimizer,
                  settings=optimizer === :steepest_descent ? STEEPEST_DESCENT_SETTINGS : VAP_SETTINGS,
                  vap_settings=settings)
    run_metadata = (; started_at_utc=string(now(UTC), "Z"), source_sha256=SOURCE_SHA256,
                    julia_version=VERSION, julia_threads=Threads.nthreads(), blas_threads=BLAS.get_num_threads())
    mode in (:UHF, :PAV, :VAP) || throw(ArgumentError("calculation_mode は :UHF、:PAV または :VAP にしてください"))
    optimizer in (:lbfgs, :steepest_descent) || throw(ArgumentError("vap_optimizer は :lbfgs または :steepest_descent にしてください"))
    nsites >= 2 && 0 <= nup <= nsites && 0 <= ndown <= nsites ||
        throw(ArgumentError("サイト数と粒子数を確認してください"))
    if mode !== :UHF
        boundary_condition == "PBC" || throw(ArgumentError("並進射影には PBC が必要です"))
        0 <= momentum < nsites || throw(ArgumentError("0 ≤ momentum < L"))
    end
    isfinite(hopping) && isfinite(interaction) || throw(ArgumentError("t と U には有限の実数を指定してください"))
    config = (; nsites, nup, ndown, hopping, interaction, boundary_condition, mode, momentum,
              orbital_source, orbital_directory, seed, density_mode, density_amplitude, density_csv, flipped_sites,
              uhf_mixing, uhf_tol, uhf_maxiter, optimizer, vap_settings)
    uhf = nothing
    inputs = Pair{String,Vector{UInt8}}[]
    if mode === :UHF || orbital_source === :uhf
        up, down, density_input = initial_densities(nsites, nup, ndown; mode=density_mode,
                                                   amplitude=density_amplitude, density_csv, flipped_sites)
        density_input === nothing || push!(inputs, "density.csv" => density_input)
        uhf = solve_uhf(up, down, nup, ndown; t=hopping, U=interaction, boundary=boundary_condition,
                        mixing=uhf_mixing, tol=uhf_tol, maxiter=uhf_maxiter)
        orbitals_up, orbitals_down = uhf.orbitals_up, uhf.orbitals_down
        if mode === :UHF || !uhf.converged
            status = uhf.converged ? :converged : :uhf_not_converged
            return (; config, run_metadata, inputs, uhf, orbitals_up, orbitals_down, status,
                     initial_projection=nothing, projected=nothing, history=nothing)
        end
        orbitals_up, orbitals_down = complex.(orbitals_up), complex.(orbitals_down)
    elseif orbital_source === :random
        rng = Xoshiro(seed)
        orbitals_up = Matrix(qr(randn(rng, ComplexF64, nsites, nsites)).Q)
        orbitals_down = Matrix(qr(randn(rng, ComplexF64, nsites, nsites)).Q)
    elseif orbital_source === :load_orbitals
        orbitals_up, orbitals_down, inputs = load_orbitals(orbital_directory)
        size(orbitals_up, 1) == nsites || throw(ArgumentError("軌道のサイト数が一致しません"))
    else
        throw(ArgumentError("initial_orbitals は :uhf、:random または :load_orbitals にしてください"))
    end

    evaluate(up, down) = project_translation(up, down, nup, ndown; momentum, hopping, interaction)
    if mode === :VAP
        optimized = optimize_vap(orbitals_up, orbitals_down, evaluate, optimizer, vap_settings)
        (; orbitals_up, orbitals_down, status, history, initial_projection) = optimized
    else
        status = :converged
        history = initial_projection = nothing
    end
    projected = project_translation(orbitals_up, orbitals_down, nup, ndown; momentum, hopping, interaction, observables=true)
    return (; config, run_metadata, inputs, uhf, nsites, nup, ndown, momentum, hopping, interaction,
            status, history, orbitals_up, orbitals_down, initial_projection, projected, projected...)
end

include("output.jl")

function run_simulation(name="$(calculation_mode)_$(boundary)_m$(momentum_number)",
                        optimizer=String(vap_optimizer), momentum=string(momentum_number);
                        root=output_root, kwargs...)
    result = simulate(; optimizer=Symbol(optimizer), momentum=parse(Int, momentum), kwargs...)
    directory = save_results(root, result; name)
    print(stdout, read(joinpath(directory, "report.txt"), String))
    println("\n出力先 ", directory)
    return result.status === :converged ? 0 : 1
end

end

if abspath(PROGRAM_FILE) == @__FILE__
    exit(TranslationVAP.run_simulation(ARGS...))
end
