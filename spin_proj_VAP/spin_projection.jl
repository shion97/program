using LinearAlgebra

include("projection_kernels.jl")

const ORTHOGONALITY_TOL = sqrt(eps(Float64))

function projection_rule(nsites, noccupied, method, points; projection=:full)
    max_spin = min(noccupied, nsites - noccupied)
    if projection === :half
        return (nodes=[1.0, -1.0], beta=[0.0, Float64(π)], weights=[0.5, 0.5], max_spin=max_spin, projection=projection)
    end
    projection === :full || throw(ArgumentError("projection_type は :full または :half にしてください"))
    method in (:linear_system, :quadrature) ||
        throw(ArgumentError("projection_method は :linear_system または :quadrature にしてください"))
    min_points = cld(max_spin + 1, 2)
    order = points === :auto ? min_points : points
    order isa Integer && order >= min_points ||
        throw(ArgumentError("完全スピン射影には $min_points 点以上の整数を指定してください"))
    if method === :linear_system
        nodes = gauss_legendre_nodes(order)
        polynomials = ones(order, order)
        if order > 1
            polynomials[:, 2] .= nodes
        end
        for degree in 1:order-2
            @views polynomials[:, degree+2] .= ((2degree+1) .* nodes .* polynomials[:, degree+1] .-
                                               degree .* polynomials[:, degree]) ./ (degree+1)
        end
        singlet = zeros(order)
        singlet[1] = 1
        weights = polynomials' \ singlet
    else
        nodes, quadrature_weights = gauss_legendre(order)
        weights = quadrature_weights ./ 2
    end
    all(weight -> isfinite(weight) && weight > 0, weights) ||
        error("射影の重みが有限の正数として得られません")
    return (nodes=nodes, beta=acos.(nodes), weights=weights, max_spin=max_spin, projection=projection)
end

function check_orbitals(orbitals, nsites)
    size(orbitals) == (nsites, nsites) && all(isfinite, orbitals) &&
        isapprox(orbitals' * orbitals, I; atol=ORTHOGONALITY_TOL, rtol=0) ||
        throw(ArgumentError("軌道は有限で規格直交な L×L 行列にしてください"))
end

function transition_fock(density, hopping, interaction)
    nsites = size(hopping, 1)
    up_sites = 1:nsites
    down_sites = nsites+1:2nsites
    @views begin
        local_uu = Diagonal(diag(density[up_sites, up_sites]))
        local_dd = Diagonal(diag(density[down_sites, down_sites]))
        local_ud = Diagonal(diag(density[up_sites, down_sites]))
        local_du = Diagonal(diag(density[down_sites, up_sites]))
    end
    return [hopping + interaction * local_dd    -interaction * local_ud;
            -interaction * local_du             hopping + interaction * local_uu]
end

function projection_kernel(occupied, up, down, beta, hopping, interaction)
    rotated = rotate_orbitals(up, down, beta)
    factorization = lu(occupied' * rotated)
    log_norm, sign_norm = logabsdet(factorization)
    isfinite(log_norm) && sign_norm > 0 || error("射影節点のノルム核が有限の正数として得られません")
    right_solve = (factorization' \ rotated')'
    density = right_solve * occupied'
    energy = energy_kernel(hopping, interaction, density, 1.0)
    return (; log_norm, right_solve, density, energy)
end

function evaluate_projection(orbitals_up, orbitals_down, noccupied, hopping, interaction, rule;
                             gradient=false, observables=false)
    if rule.projection === :half
        return evaluate_half_projection(orbitals_up, orbitals_down, noccupied, hopping, interaction, rule;
                                        gradient, observables)
    end
    return evaluate_nonsingular_projection(orbitals_up, orbitals_down, noccupied, hopping, interaction, rule;
                                           gradient, observables)
end

function evaluate_nonsingular_projection(orbitals_up, orbitals_down, noccupied, hopping, interaction, rule;
                                         gradient, observables)
    nsites = size(hopping, 1)
    occupied_columns = 1:noccupied
    unoccupied_columns = noccupied+1:nsites
    up = view(orbitals_up, :, occupied_columns)
    down = view(orbitals_down, :, occupied_columns)
    occupied = build_occupied_matrix(up, down)
    kernels = [projection_kernel(occupied, up, down, beta, hopping, interaction) for beta in rule.beta]

    log_weights = log.(rule.weights) .+ [kernel.log_norm for kernel in kernels]
    shift = maximum(log_weights)
    weights = exp.(log_weights .- shift)
    weight_sum = sum(weights)
    weights ./= weight_sum
    log_singlet_weight = shift + log(weight_sum)
    kinetic = sum(weight * kernel.energy.E_kin for (weight, kernel) in zip(weights, kernels))
    potential = sum(weight * kernel.energy.E_int for (weight, kernel) in zip(weights, kernels))
    energy = kinetic + potential
    isfinite(energy) || error("射影エネルギーが有限の実数として得られません")
    result = (energy=energy, E_kin=kinetic, E_int=potential, singlet_weight=exp(log_singlet_weight),
              log_singlet_weight=log_singlet_weight)

    if gradient
        gamma = zeros(size(occupied))
        for (weight, kernel) in zip(weights, kernels)
            fock_solve = transition_fock(kernel.density, hopping, interaction) * kernel.right_solve
            gamma .+= weight .* (fock_solve - kernel.density * fock_solve +
                                 (kernel.energy.energy - energy) .* kernel.right_solve)
        end
        @views gradient_up = orbitals_up[:, unoccupied_columns]' * gamma[1:nsites, occupied_columns]
        @views gradient_down = orbitals_down[:, unoccupied_columns]' * gamma[nsites+1:2nsites, noccupied+1:2noccupied]
        result = merge(result, (; gradient_up, gradient_down))
    end

    if observables
        charge = zeros(nsites)
        double_occupancy = zeros(nsites)
        spin_correlation = zeros(nsites, nsites)
        for (weight, kernel) in zip(weights, kernels)
            charge .+= charge_kernel(kernel.density, weight)
            double_occupancy .+= weight .* kernel.energy.double_occupancy
            spin_correlation .+= spin_correlation_kernel(kernel.density, weight)
        end
        up_density = vec(sum(abs2, up; dims=2))
        down_density = vec(sum(abs2, down; dims=2))
        result = merge(result, (; charge, double_occupancy, spin_correlation,
                                 intrinsic_charge=up_density + down_density,
                                 intrinsic_magnetization=up_density - down_density,
                                 intrinsic_spin_squared=spin_squared(up, down)))
    end
    return result
end

function evaluate_half_projection(orbitals_up, orbitals_down, noccupied, hopping, interaction, rule;
                                  gradient, observables)
    weight_zero, weight_pi = rule.weights
    identity_rule = (; beta=(first(rule.beta),), weights=[1.0])
    unrotated = evaluate_nonsingular_projection(orbitals_up, orbitals_down, noccupied, hopping, interaction,
                                               identity_rule; gradient, observables)
    occupied_columns = 1:noccupied
    overlap = svd(orbitals_up[:, occupied_columns]' * orbitals_down[:, occupied_columns])
    up = orbitals_up[:, occupied_columns] * overlap.U
    down = orbitals_down[:, occupied_columns] * overlap.V
    singular_values = overlap.S
    indices = eachindex(singular_values)
    determinant = prod(singular_values)
    # π の遷移密度を片スピンの行列式で重み付けし、特異な重なりでも逆行列を避ける。
    cofactors = [prod((singular_values[index] for index in indices if index != column); init=1.0)
                 for column in indices]
    scaled_density = down * Diagonal(cofactors) * up'
    local_overlap = diag(scaled_density)
    kinetic_trace = tr(hopping * scaled_density)
    even_spin_weight = weight_zero + weight_pi * determinant^2
    double_pi = abs2.(local_overlap)
    kinetic = (weight_zero * unrotated.E_kin + weight_pi * 2 * determinant * kinetic_trace) / even_spin_weight
    potential = (weight_zero * unrotated.E_int + weight_pi * interaction * sum(double_pi)) / even_spin_weight
    energy = kinetic + potential
    isfinite(energy) || error("射影エネルギーが有限の実数として得られません")
    result = (energy=energy, E_kin=kinetic, E_int=potential, even_spin_weight=even_spin_weight,
              log_even_spin_weight=log(even_spin_weight))

    if gradient
        # 対角な重なり行列での余因子の微分は、2 個の特異値を除いた積で表せる。
        pairs = zeros(noccupied, noccupied)
        for column in indices, row in 1:column-1
            pair = prod((singular_values[index] for index in indices if index != row && index != column); init=1.0)
            pairs[row, column] = pairs[column, row] = pair
        end
        density_gradient = 2 * (determinant * hopping + interaction * Diagonal(local_overlap))
        adjugate_gradient = down' * density_gradient * up
        determinant_gradient = 2 * (kinetic_trace - energy * determinant) .* cofactors
        overlap_gradient = Diagonal(determinant_gradient + pairs * diag(adjugate_gradient)) -
                           pairs .* adjugate_gradient
        up_gradient = density_gradient * down * Diagonal(cofactors) + down * overlap_gradient'
        down_gradient = density_gradient * up * Diagonal(cofactors) + up * overlap_gradient
        virtual_columns = noccupied+1:size(hopping, 1)
        gradient_up = (weight_zero * unrotated.gradient_up +
                       (weight_pi / 2) * (orbitals_up[:, virtual_columns]' * up_gradient * overlap.U')) / even_spin_weight
        gradient_down = (weight_zero * unrotated.gradient_down +
                         (weight_pi / 2) * (orbitals_down[:, virtual_columns]' * down_gradient * overlap.V')) / even_spin_weight
        result = merge(result, (; gradient_up, gradient_down))
    end

    if observables
        charge = (weight_zero * unrotated.charge + weight_pi * 2 * determinant .* local_overlap) / even_spin_weight
        double_occupancy = (weight_zero * unrotated.double_occupancy + weight_pi * double_pi) / even_spin_weight
        zero_block = zeros(size(scaled_density))
        density_pi = [scaled_density zero_block; zero_block scaled_density']
        correlation_pi = spin_correlation_kernel(density_pi, 1.0; contact_scale=determinant)
        spin_correlation = (weight_zero * unrotated.spin_correlation + weight_pi * correlation_pi) / even_spin_weight
        result = merge(result, (; charge, double_occupancy, spin_correlation, unrotated.intrinsic_charge,
                                 unrotated.intrinsic_magnetization, unrotated.intrinsic_spin_squared))
    end
    return result
end

"""
Evaluate singlet projection of a real determinant. The first noccupied columns of each
orthogonal matrix are occupied. The optional gradients use the convention dE = 2⟨g, κ⟩.
"""
function project_singlet(orbitals_up::AbstractMatrix{<:Real}, orbitals_down::AbstractMatrix{<:Real},
                         noccupied::Integer, hopping::AbstractMatrix{<:Real}, interaction::Real;
                         method=:linear_system, points=:auto, gradient=false)
    nsites = size(hopping, 1)
    nsites >= 2 && 0 <= noccupied <= nsites || throw(ArgumentError("L ≥ 2、0 ≤ N_up ≤ L にしてください"))
    size(hopping) == (nsites, nsites) && issymmetric(hopping) && all(isfinite, hopping) &&
        isfinite(interaction) || throw(ArgumentError("有限な実対称ホッピング行列と有限な U を指定してください"))
    check_orbitals(orbitals_up, nsites)
    check_orbitals(orbitals_down, nsites)
    rule = projection_rule(nsites, noccupied, method, points)
    result = evaluate_projection(Float64.(orbitals_up), Float64.(orbitals_down), noccupied,
                                 Float64.(hopping), Float64(interaction), rule; gradient, observables=true)
    return merge(result, (projection_points=length(rule.nodes), weights=rule.weights))
end
