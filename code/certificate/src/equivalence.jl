# equivalence.jl -- paper, Section 5.5.2 "Equivalence of cells": all g in Γ with g Min(σ) = Min(σ'),
# by a direct search, and invariants of Min(σ) compared first (precheck to save time).
#
# In:  two sets of vectors M = Min(σ) and M_target = Min(σ'), one vector of each pair ±v per row;
#      M spans K^n.
# Out: the list of all g in Γ = GL_n(O) with g M = M_target (as sets up to sign).
# Guaranteed: the list is complete; no external program is used, all arithmetic is exact over K.
#   An empty list proves that σ and σ' are not Γ-equivalent; for σ = σ' the list is Γ_σ.

"""
    tuples_of_distinct_indices(m, n)

All n-tuples (i_1, ..., i_n) of pairwise distinct indices in 1:m, each as a vector.
"""
function tuples_of_distinct_indices(m, n)
    tuples = [Int[]]
    for position in 1:n
        tuples = [vcat(shorter, i) for shorter in tuples for i in 1:m if !(i in shorter)]
    end
    return tuples
end

"""
    sign_tuples(n)

All 2^n tuples (u_1, ..., u_n) with u_i in {1, -1}, each as a vector.
"""
function sign_tuples(n)
    tuples = [Int[]]
    for position in 1:n
        tuples = [vcat(shorter, u) for shorter in tuples for u in (1, -1)]
    end
    return tuples
end

"""
    equivalences(ring, M, M_target; first_only=false)

All g in Γ with g M = M_target (as sets up to sign); with `first_only`, at most one.  Returns
the empty list if M does not span K^n.
"""
function equivalences(ring::QuadraticRing, M::ZZMatrix, M_target::ZZMatrix; first_only=false)
    n = div(ncols(M), 2)
    found = GroupElement[]
    if nrows(M) != nrows(M_target)
        return found
    end
    # 1. Fix linearly independent vectors b_1, ..., b_n in M: each row of M is taken if it is
    #    independent of the rows taken before it.
    basis_rows = Int[]
    for i in 1:nrows(M)
        candidate_rows = vcat(basis_rows, i)
        if rank(vectors_over_K(ring, M[candidate_rows, :])) == length(candidate_rows)
            push!(basis_rows, i)
        end
    end
    if length(basis_rows) != n
        return found
    end
    basis = vectors_over_K(ring, M[basis_rows, :])
    basis_inverse = inv(basis)
    det_basis = det(basis)
    # 2. Every such g sends b_i to u_i b'_i, where b'_1, ..., b'_n are distinct elements of
    #    M_target and u_i = ±1, so g = (u_1 b'_1, ..., u_n b'_n) (b_1, ..., b_n)^-1.  The search
    #    runs through all these tuples, so it finds every g.
    target_vectors = vectors_over_K(ring, M_target)
    target_set = set_up_to_sign(M_target)
    for target_indices in tuples_of_distinct_indices(nrows(M_target), n)
        images = target_vectors[:, target_indices]
        det_images = det(images)
        # 3. g lies in Γ iff det g = ±1, i.e. iff det(b'_1, ..., b'_n) = ±det(b_1, ..., b_n);
        #    this does not depend on the signs u_i, so it is tested once, before them.
        if det_images != det_basis && det_images != -det_basis
            continue
        end
        for u in sign_tuples(n)
            signs = diagonal_matrix(ring.K, [ring.K(u_i) for u_i in u])
            candidate = images * signs * basis_inverse
            # 4. Keep g if its entries lie in O = Z[w] and g M = M_target.
            is_over_O = all(is_integer(coeff(entry, 0)) && is_integer(coeff(entry, 1))
                            for entry in candidate)
            if !is_over_O
                continue
            end
            entries = [(ZZ(coeff(candidate[i, j], 0)), ZZ(coeff(candidate[i, j], 1)))
                       for i in 1:n, j in 1:n]
            # det g = prod(u) det(b'_1, ..., b'_n) / det(b_1, ..., b_n) = ±1.
            determinant = prod(u)
            if det_images != det_basis
                determinant = -prod(u)
            end
            g = GroupElement(ring, entries, determinant)
            if set_up_to_sign(apply(g, M)) != target_set
                continue
            end
            push!(found, g)
            if first_only
                return found
            end
        end
    end
    return found
end

"The conjugate transpose of a matrix over K."
function conjugate_transpose(ring::QuadraticRing, K_matrix)
    return map_entries(entry -> complex_conjugate(ring, entry), transpose(K_matrix))
end

"""
    invariants(ring, M)

(|M|, det S(M), the sorted values v^* S(M)^-1 v for v in M), where S(M) = Σ_{u in M} u u^*.
If g M = M' for some g in Γ, then M and M' have the same invariants: S(M') = g S(M) g^*, and
det g = ±1.
"""
function invariants(ring::QuadraticRing, M::ZZMatrix)
    vectors_K = vectors_over_K(ring, M)
    sum_v_v_star = vectors_K * conjugate_transpose(ring, vectors_K)
    values_on_M = conjugate_transpose(ring, vectors_K) * inv(sum_v_v_star) * vectors_K
    sorted_values = sort([coeff(values_on_M[i, i], 0) for i in 1:nrows(M)])
    return (nrows(M), coeff(det(sum_v_v_star), 0), sorted_values)
end
