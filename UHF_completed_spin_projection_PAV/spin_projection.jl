using LinearAlgebra

const PAV_ROUNDOFF = sqrt(eps(Float64))

function build_occupied_matrix(C_up, C_down)
    nsites, nup = size(C_up)
    ndown = size(C_down, 2)
    return [C_up zeros(eltype(C_down), nsites, ndown);
            zeros(eltype(C_up), nsites, nup) C_down]
end

function rotate_orbitals(C_up, C_down, beta)
    sine, cosine = sincos(beta / 2)
    return [cosine * C_up  -sine * C_down;
            sine * C_up    cosine * C_down]
end

function overlap_kernel(occupied, rotated)
    overlap = occupied' * rotated
    return overlap, det(overlap)
end

transition_density(occupied, rotated, overlap) = rotated * (overlap \ occupied')

function energy_kernel(hopping, U, rho, norm_kernel)
    nsites = size(hopping, 1)
    up_sites = 1:nsites
    down_sites = nsites+1:2nsites
    @views begin
        rho_uu = rho[up_sites, up_sites]
        rho_dd = rho[down_sites, down_sites]
        rho_ud = rho[up_sites, down_sites]
        rho_du = rho[down_sites, up_sites]
    end
    kinetic = norm_kernel * (tr(hopping * rho_uu) + tr(hopping * rho_dd))
    double_occupancy = norm_kernel .* (diag(rho_uu) .* diag(rho_dd) .-
                                       diag(rho_ud) .* diag(rho_du))
    interaction = U * sum(double_occupancy)
    return (energy=kinetic + interaction, E_kin=kinetic, E_int=interaction,
            double_occupancy=double_occupancy)
end

function charge_kernel(rho, norm_kernel)
    nsites = size(rho, 1) ÷ 2
    diagonal = diag(rho)
    return norm_kernel .* (diagonal[1:nsites] .+ diagonal[nsites+1:end])
end

function spin_correlation_kernel(rho, norm_kernel)
    nsites = size(rho, 1) ÷ 2
    density_blocks = reshape(rho, nsites, 2, nsites, 2)
    local_blocks = [view(density_blocks, site, :, site, :) for site in 1:nsites]
    local_traces = tr.(local_blocks)
    correlations = Matrix{eltype(rho)}(undef, nsites, nsites)
    @views for site_j in 1:nsites, site_i in 1:nsites
        block_ij = density_blocks[site_i, :, site_j, :]
        block_ji = density_blocks[site_j, :, site_i, :]
        direct = 2 * tr(local_blocks[site_i] * local_blocks[site_j]) -
                 local_traces[site_i] * local_traces[site_j]
        exchange = tr(block_ij * block_ji) - 2 * tr(block_ij) * tr(block_ji)
        contact = site_i == site_j ? 3 * local_traces[site_i] : zero(eltype(rho))
        correlations[site_i, site_j] = norm_kernel * (direct + exchange + contact) / 4
    end
    return correlations
end

function gauss_legendre(order::Integer)
    order >= 1 || throw(ArgumentError("積分点数は1以上にしてください"))
    off_diagonal = [index / sqrt(4.0 * index^2 - 1) for index in 1:order-1]
    decomposition = eigen(SymTridiagonal(zeros(order), off_diagonal))
    return decomposition.values, 2 .* abs2.(decomposition.vectors[1, :])
end

function spin_squared(C_up, C_down)
    size(C_up) == size(C_down) || throw(ArgumentError("N_up = N_down の占有軌道を指定してください"))
    return size(C_up, 2) - sum(abs2, C_up' * C_down)
end

function real_pav_observable(value, name)
    scale = norm(value)
    isfinite(scale) && norm(imag.(value)) <= PAV_ROUNDOFF * max(1, scale) ||
        error("$name が有限の実数として得られません")
    return real.(value)
end

function solve_pav(C_up, C_down, hopping, U;
                   quadrature_order=nothing, calculate_spin_correlation=true)
    nsites, occupied_per_spin = size(C_up)
    size(C_up) == size(C_down) && nsites > 0 && occupied_per_spin <= nsites ||
        throw(ArgumentError("同じサイト数で N_up = N_down の占有軌道を指定してください"))
    size(hopping) == (nsites, nsites) && all(isfinite, hopping) && ishermitian(hopping) ||
        throw(ArgumentError("ホッピング行列は有限の L×L エルミート行列にしてください"))
    U isa Real && isfinite(U) || throw(ArgumentError("U は有限の実数にしてください"))
    occupied = build_occupied_matrix(C_up, C_down)
    electron_count = 2 * occupied_per_spin
    identity_matrix = Matrix{eltype(occupied)}(I, electron_count, electron_count)
    isapprox(occupied' * occupied, identity_matrix; rtol=PAV_ROUNDOFF, atol=0) ||
        throw(ArgumentError("占有軌道は正規直交させてください"))

    max_spin = min(occupied_per_spin, nsites - occupied_per_spin)
    min_order = cld(max_spin + 1, 2)
    order = isnothing(quadrature_order) ? min_order : quadrature_order
    order isa Integer && order >= min_order ||
        throw(ArgumentError("完全射影には $min_order 点以上の整数の積分点数が必要です"))
    nodes, weights = gauss_legendre(order)
    beta_nodes = acos.(nodes)
    kernel_type = promote_type(Float64, eltype(occupied), eltype(hopping), typeof(U))
    norm_kernels = zeros(Float64, order)
    overlap_conditions = zeros(Float64, order)
    kinetic_kernels = zeros(Float64, order)
    interaction_kernels = zeros(Float64, order)
    charge_integral = zeros(kernel_type, nsites)
    double_occupancy_integral = zeros(kernel_type, nsites)
    correlation_integral = calculate_spin_correlation ? zeros(kernel_type, nsites, nsites) : nothing

    for index in eachindex(nodes)
        rotated = rotate_orbitals(C_up, C_down, beta_nodes[index])
        overlap, norm_kernel = overlap_kernel(occupied, rotated)
        overlap_conditions[index] = isempty(overlap) ? 1.0 : cond(overlap)
        isfinite(overlap_conditions[index]) || error("積分点 $index の重なり行列が特異です")
        norm_kernels[index] = real_pav_observable(norm_kernel, "積分点 $index のノルム核")
        rho = transition_density(occupied, rotated, overlap)
        kernels = energy_kernel(hopping, U, rho, norm_kernel)
        kinetic_kernels[index] = real_pav_observable(kernels.E_kin, "積分点 $index の運動エネルギー核")
        interaction_kernels[index] = real_pav_observable(kernels.E_int, "積分点 $index の相互作用エネルギー核")
        charge_integral .+= weights[index] .* charge_kernel(rho, norm_kernel)
        double_occupancy_integral .+= weights[index] .* kernels.double_occupancy
        if calculate_spin_correlation
            correlation_integral .+= weights[index] .* spin_correlation_kernel(rho, norm_kernel)
        end
    end

    norm_integral = dot(weights, norm_kernels)
    singlet_weight = norm_integral / 2
    0 < singlet_weight <= 1 + PAV_ROUNDOFF || error("一重項のノルムが規格化可能な範囲にありません")
    kinetic = real_pav_observable(dot(weights, kinetic_kernels) / norm_integral, "射影後の運動エネルギー")
    interaction = real_pav_observable(dot(weights, interaction_kernels) / norm_integral, "射影後の相互作用エネルギー")
    charge = real_pav_observable(charge_integral ./ norm_integral, "射影後の電荷密度")
    double_occupancy = real_pav_observable(double_occupancy_integral ./ norm_integral, "射影後の二重占有率")
    correlation = calculate_spin_correlation ?
        real_pav_observable(correlation_integral ./ norm_integral, "射影後のスピン相関") : nothing

    return (
        energy=kinetic + interaction, E_kin=kinetic, E_int=interaction,
        singlet_weight=min(1.0, singlet_weight), quadrature_order=order, S_max=max_spin,
        charge=charge, n_up=charge ./ 2, n_down=charge ./ 2, magnetization=zeros(nsites),
        double_occupancy=double_occupancy,
        spin_correlation=correlation, spin_squared=isnothing(correlation) ? nothing : sum(correlation),
        nodes=nodes, beta_nodes=beta_nodes, weights=weights, norm_kernels=norm_kernels,
        kinetic_kernels=kinetic_kernels, interaction_kernels=interaction_kernels,
        overlap_conditions=overlap_conditions,
    )
end
