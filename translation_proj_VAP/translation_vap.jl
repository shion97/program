module TranslationVAP

using Random
include("uhf.jl")
export project_translation, simulate

const NORM_TOL = sqrt(eps(Float64))

function spin_kernel(occupied, shift, kinetic)
    translated = circshift(occupied, (shift, 0))
    if isempty(occupied)
        left = right = occupied
        transform = zeros(ComplexF64, 0, 0)
        values = Float64[]
        phase = 1.0 + 0im
    else
        factors = svd(occupied' * translated)
        transform = factors.U
        left = occupied * transform
        right = translated * factors.V
        values = factors.S
        phase = det(factors.U) * det(factors.Vt)
    end
    cofactors = Float64[prod(values[other] for other in eachindex(values) if other != index; init=1.0)
                 for index in eachindex(values)]
    density = phase .* (right * Diagonal(cofactors) * left')
    return (; overlap=phase * prod(values), kinetic=tr(kinetic * density), sites=diag(density),
            left, right, transform, phase, values, cofactors)
end

function accumulate!(gradients, kernel, opposite, coefficient, kinetic, interaction)
    (; left, right, transform, phase, values, cofactors) = kernel
    isempty(values) && return
    applied = opposite.overlap .* (kinetic * right) + interaction .* opposite.sites .* right
    elements = left' * applied
    response = zeros(ComplexF64, size(elements))
    # 二次余因子を積で評価し、重なりが零でも1p1hの寄与を残す。
    for first in eachindex(values), second in 1:first-1
        minor = prod(values[index] for index in eachindex(values)
                     if index != first && index != second; init=1.0)
        response[first, first] += minor * elements[second, second]
        response[second, second] += minor * elements[first, first]
        response[first, second] -= minor * elements[first, second]
        response[second, first] -= minor * elements[second, first]
    end
    weighted = coefficient * phase .* transform'
    overlap_gradient = right * Diagonal(cofactors) * weighted
    gradients.norm .+= opposite.overlap .* overlap_gradient
    gradients.energy .+= opposite.kinetic .* overlap_gradient +
                         (applied * Diagonal(cofactors) + right * response) * weighted
end

function project_translation(up, down, nup::Integer, ndown::Integer;
                             momentum::Integer=0, hopping::Real=t, interaction::Real=U)
    nsites = size(up, 1)
    nsites >= 2 && 0 <= momentum < nsites || throw(ArgumentError("L ≥ 2, 0 ≤ m < L"))
    for (basis, count) in ((up, nup), (down, ndown))
        size(basis) == (nsites, nsites) && 0 <= count <= nsites &&
            norm(basis' * basis - I) <= NORM_TOL || throw(ArgumentError("粒子数または正規直交基底が不正です"))
    end
    kinetic = hopping_matrix(nsites, hopping, "PBC")
    allocate(count) = (norm=zeros(ComplexF64, nsites, count), energy=zeros(ComplexF64, nsites, count))
    grad_up, grad_down = allocate(nup), allocate(ndown)
    weight = kinetic_sum = interaction_sum = 0.0
    for shift in 0:nsites-1
        coefficient = cispi(2 * momentum * shift / nsites) / nsites
        alpha = spin_kernel(up[:, 1:nup], shift, kinetic)
        beta = spin_kernel(down[:, 1:ndown], shift, kinetic)
        weight += real(coefficient * alpha.overlap * beta.overlap)
        kinetic_sum += real(coefficient * (alpha.kinetic * beta.overlap + beta.kinetic * alpha.overlap))
        interaction_sum += real(coefficient * interaction * sum(alpha.sites .* beta.sites))
        accumulate!(grad_up, alpha, beta, coefficient, kinetic, interaction)
        accumulate!(grad_down, beta, alpha, coefficient, kinetic, interaction)
    end
    weight > NORM_TOL || throw(DomainError(weight, "指定運動量の射影ノルムが小さすぎます"))
    E_kin = kinetic_sum / weight
    E_int = interaction_sum / weight
    energy = E_kin + E_int
    gradient_up = up[:, nup+1:end]' * (grad_up.energy - energy * grad_up.norm) / weight
    gradient_down = down[:, ndown+1:end]' * (grad_down.energy - energy * grad_down.norm) / weight
    return (; energy, E_kin, E_int, weight, gradient_up, gradient_down)
end

const VAP_SETTINGS = (
    initial_step=1.0,
    min_step=1e-12,
    backtrack_factor=0.5,
    armijo_constant=1e-4,
    gradient_tol=1e-8,
    maxiter=10_000,
    memory=10,
)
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


const ENERGY_ROUNDOFF_ULPS = 8
const DEFAULT_SEED = 1234
const DEFAULT_SIZE = 4

function starting_basis(nsites, nup, ndown, hopping, interaction, initial, seed)
    if initial == :random
        rng = Xoshiro(seed)
        basis() = Matrix(qr(randn(rng, ComplexF64, nsites, nsites)).Q)
        return basis(), basis()
    end
    initial == :uhf || throw(ArgumentError("initial は :random または :uhf"))
    up, down, _ = initial_densities(nsites, nup, ndown; mode=:manual,
                                    amplitude=initial_density_amplitude, density_csv=nothing)
    state = solve_uhf(up, down, nup, ndown; t=hopping, U=interaction, boundary="PBC",
                      mixing, tol, maxiter)
    state.converged || error("UHF 未収束。initial=:random を指定してください")
    return complex.(state.orbitals_up), complex.(state.orbitals_down)
end

function simulate(; nsites::Int=DEFAULT_SIZE, nup::Int=nsites÷2, ndown::Int=nsites÷2,
                  momentum::Int=nsites÷2, hopping::Real=t, interaction::Real=U,
                  initial=:random, seed=DEFAULT_SEED, settings=VAP_SETTINGS)
    nsites >= 2 && 0 <= nup <= nsites && 0 <= ndown <= nsites ||
        throw(ArgumentError("サイト数と粒子数を確認してください"))
    0 < settings.min_step <= settings.initial_step < Inf &&
        0 < settings.backtrack_factor < 1 && 0 < settings.armijo_constant < 1 &&
        settings.memory >= 1 && settings.maxiter >= 1 && settings.gradient_tol > 0 ||
        throw(ArgumentError("VAP 設定が不正です"))
    evaluate(up, down) = project_translation(up, down, nup, ndown; momentum, hopping, interaction)
    pack(state) = 2 .* vcat(vec(state.gradient_up), vec(state.gradient_down))
    orbitals_up, orbitals_down = starting_basis(nsites, nup, ndown, hopping, interaction, initial, seed)
    current = evaluate(orbitals_up, orbitals_down)
    gradient = pack(current)
    corrections = Tuple{Vector{ComplexF64}, Vector{ComplexF64}, Float64}[]
    history = [(; iteration=0, current.energy, current.weight, gradient_norm=norm(gradient), step=0.0)]
    status = :max_iterations
    for iteration in 1:settings.maxiter
        norm(gradient) <= settings.gradient_tol && break
        direction = lbfgs_direction(gradient, corrections)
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
                if 0 < curvature < Inf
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
    return (; nsites, nup, ndown, momentum, hopping, interaction, status, history,
            orbitals_up, orbitals_down, current...)
end

if abspath(PROGRAM_FILE) == @__FILE__
    result = simulate()
    println((; result.nsites, result.nup, result.ndown, result.momentum, result.hopping, result.interaction))
    println("Initial projection ", first(result.history))
    println("VAP ", last(result.history))
    println((; result.status, result.E_kin, result.E_int))
end

end

