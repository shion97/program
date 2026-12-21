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
    return (; overlap=phase * prod(values), kinetic=tr(kinetic * density), sites=diag(density), density,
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

function same_spin_pairs(kernel)
    (; left, right, phase, values) = kernel
    pairs = zeros(ComplexF64, size(left, 1), size(left, 1))
    # 特異な重なりでも二体核を失わないように二次余因子を使う。
    for first in eachindex(values), second in 1:first-1
        minor = prod(values[index] for index in eachindex(values)
                     if index != first && index != second; init=1.0)
        iszero(minor) && continue
        wedge(basis) = basis[:, first] * transpose(basis[:, second]) -
                       basis[:, second] * transpose(basis[:, first])
        pairs .+= phase * minor .* conj.(wedge(left)) .* wedge(right)
    end
    return pairs
end

function spin_pairs(alpha, beta)
    parallel = same_spin_pairs(alpha) * beta.overlap + same_spin_pairs(beta) * alpha.overlap
    opposite = alpha.sites * transpose(beta.sites)
    exchange = alpha.density .* transpose(beta.density)
    contact = alpha.sites * beta.overlap + beta.sites * alpha.overlap
    return (parallel - opposite - transpose(opposite) + 3Diagonal(contact)) / 4 -
           (exchange + transpose(exchange)) / 2
end

translation_coefficient(momentum, shift, nsites) = cispi(2 * momentum * shift / nsites) / nsites

function project_translation(up, down, nup::Integer, ndown::Integer;
                             momentum::Integer=0, hopping::Real=t, interaction::Real=U, observables=false)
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
    correlation = observables ? zeros(nsites, nsites) : nothing
    double_sum = 0.0
    for shift in 0:nsites-1
        coefficient = translation_coefficient(momentum, shift, nsites)
        alpha = spin_kernel(up[:, 1:nup], shift, kinetic)
        beta = spin_kernel(down[:, 1:ndown], shift, kinetic)
        weight += real(coefficient * alpha.overlap * beta.overlap)
        kinetic_sum += real(coefficient * (alpha.kinetic * beta.overlap + beta.kinetic * alpha.overlap))
        interaction_sum += real(coefficient * interaction * sum(alpha.sites .* beta.sites))
        if observables
            double_sum += real(coefficient * sum(alpha.sites .* beta.sites))
            correlation .+= real.(coefficient .* spin_pairs(alpha, beta))
        end
        accumulate!(grad_up, alpha, beta, coefficient, kinetic, interaction)
        accumulate!(grad_down, beta, alpha, coefficient, kinetic, interaction)
    end
    weight > NORM_TOL || throw(DomainError(weight, "指定運動量の射影ノルムが小さすぎます"))
    E_kin = kinetic_sum / weight
    E_int = interaction_sum / weight
    energy = E_kin + E_int
    gradient_up = up[:, nup+1:end]' * (grad_up.energy - energy * grad_up.norm) / weight
    gradient_down = down[:, ndown+1:end]' * (grad_down.energy - energy * grad_down.norm) / weight
    result = (; energy, E_kin, E_int, weight, gradient_up, gradient_down)
    observables || return result
    intrinsic_up = site_density(up, nup)
    intrinsic_down = site_density(down, ndown)
    # 運動量固有状態の局所量は全サイトで等しい。相関も両端を同時に並進して平均する。
    charge = fill((nup + ndown) / nsites, nsites)
    double_occupancy = fill(double_sum / (weight * nsites), nsites)
    distances = [sum(correlation[site, mod1(site+distance, nsites)] for site in 1:nsites) /
                 (weight * nsites) for distance in 0:nsites-1]
    spin_correlation = [distances[mod1(col-row+1, nsites)] for row in 1:nsites, col in 1:nsites]
    return (; result..., charge, double_occupancy, spin_correlation,
            intrinsic_charge=intrinsic_up + intrinsic_down,
            intrinsic_magnetization=intrinsic_up - intrinsic_down)
end
