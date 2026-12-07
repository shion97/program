using LinearAlgebra

include(joinpath(@__DIR__, "..", "UHF_completed_spin_projection_PAV", "spin_projection.jl"))

const ORTHOGONALITY_TOL = sqrt(eps(Float64))

function projection_rule(nsites, noccupied, method, points)
    method in (:linear_system, :quadrature) ||
        throw(ArgumentError("projection_method は :linear_system または :quadrature にしてください"))
    max_spin = min(noccupied, nsites - noccupied)
    min_points = cld(max_spin + 1, 2)
    order = points === :auto ? min_points : points
    order isa Integer && order >= min_points ||
        throw(ArgumentError("完全スピン射影には $min_points 点以上の整数を指定してください"))
    nodes, quadrature_weights = gauss_legendre(order)
    weights = quadrature_weights ./ 2
    if method === :linear_system
        polynomials = ones(length(nodes), length(nodes))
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
    end
    all(weight -> isfinite(weight) && weight > 0, weights) ||
        error("射影の重みが有限の正数として得られません")
    return (nodes=nodes, beta=acos.(nodes), weights=weights, max_spin=max_spin)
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
