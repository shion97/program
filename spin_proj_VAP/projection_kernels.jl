# UHF_completed_spin_projection_PAV/spin_projection.jl 由来。完全スピン射影で共有していた核のみを収録する。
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

function spin_correlation_kernel(rho, norm_kernel; contact_scale=1)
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
        contact = site_i == site_j ? 3 * contact_scale * local_traces[site_i] : zero(eltype(rho))
        correlations[site_i, site_j] = norm_kernel * (direct + exchange + contact) / 4
    end
    return correlations
end

function legendre_jacobi_matrix(order::Integer)
    order >= 1 || throw(ArgumentError("積分点数は1以上にしてください"))
    off_diagonal = [index / sqrt(4.0 * index^2 - 1) for index in 1:order-1]
    return SymTridiagonal(zeros(order), off_diagonal)
end

gauss_legendre_nodes(order) = eigvals(legendre_jacobi_matrix(order))

function gauss_legendre(order::Integer)
    decomposition = eigen(legendre_jacobi_matrix(order))
    return decomposition.values, 2 .* abs2.(decomposition.vectors[1, :])
end

function spin_squared(C_up, C_down)
    nup, ndown = size(C_up, 2), size(C_down, 2)
    spin_z = (nup - ndown) / 2
    return spin_z^2 + (nup + ndown) / 2 - sum(abs2, C_up' * C_down)
end
