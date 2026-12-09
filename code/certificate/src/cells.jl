# cells.jl -- paper, Section 5.5.1 "Cells": the form B of every cell has Min(B) = M.
#
# In:  every cell of the certificate, with its stored vectors M and its form B.
# Out: failures (tag cells): B is not Hermitian, not positive definite, or Min(B) is not M.
# Guaranteed: B is Hermitian and positive definite, B[v] = 1 for every v in M, and M is the set
#   of all nonzero v in O^n with B[v] <= 1 (up to sign); so Min(B) = M.  If M spans K^n
#   (σ.is_well_rounded), Proposition 4.5 gives a well-rounded cell σ with Min(σ) = M.
# The vectors with B[v] <= 1 come from Hecke (external.jl); that none is missing is trusted.
# The other tests of this step (canonical vectors, dimension, orientation) are made when the
#   certificate is read (read_certificate.jl).

"""
    basis_element(ring, i)

The element of O by which the stored coordinate i of a vector is multiplied: 1 for odd i
and w for even i (v_j = x_j + y_j w is stored as ..., x_j, y_j, ...).
"""
function basis_element(ring::QuadraticRing, i)
    if isodd(i)
        return one(ring.K)
    end
    return ring.w
end

"""
    rational_gram_matrix(ring, B)

B is the n x n matrix over K of the form (as read from the certificate).  Returns the
symmetric rational 2n x 2n matrix G with B[v] = v^T G v, where on the right v in O^n is read
as its stored form in Z^2n.  This regards the Hermitian form B as a quadratic form on
Z^2n = O^n, which is what Hecke's short-vector search needs.
"""
function rational_gram_matrix(ring::QuadraticRing, B)
    n = size(B, 1)
    # Write v = sum_i x_i e_i, where e_i in O^n has basis_element(i) in entry div(i + 1, 2).
    # Then B[v] = sum_ij x_i x_j c_ij with c_ij = e_i^* B e_j in K, and c_ji = conj(c_ij).
    # G_ij = (c_ij + c_ji) / 2 = Re(c_ij) is symmetric, and rational (c_ij lies in K);
    # Re(c) = Tr_{K/Q}(c) / 2, where Tr_{K/Q}(c) = c + conj(c).
    # As B[v] is real, v^T G v = Re(B[v]) = B[v].
    gram = zero_matrix(QQ, 2n, 2n)
    for i in 1:2n
        for j in 1:2n
            entry_of_i = div(i + 1, 2)
            entry_of_j = div(j + 1, 2)
            conjugate_e_i = complex_conjugate(ring, basis_element(ring, i))
            product = conjugate_e_i * B[entry_of_i, entry_of_j] * basis_element(ring, j)
            gram[i, j] = tr(product) // 2
        end
    end
    return gram
end

"""
    form_value(gram, M, i)

The value B[v] = v^T G v for the i-th stored vector v of M, where G = `gram`.
"""
function form_value(gram::QQMatrix, M::ZZMatrix, i)
    v = matrix(QQ, 1, ncols(M), [M[i, j] for j in 1:ncols(M)])
    return (v * gram * transpose(v))[1, 1]
end

"""
    problem_with_form(ring, B, M)

The empty string if B is a positive definite Hermitian form with Min(B) = M (as sets up to
sign, minimum 1); otherwise the reason why the first test that fails fails.
"""
function problem_with_form(ring::QuadraticRing, B, M::ZZMatrix)
    n = size(B, 1)
    # 1. B is Hermitian: B_ji = conj(B_ij).
    is_hermitian = all(B[j, i] == complex_conjugate(ring, B[i, j]) for i in 1:n, j in 1:n)
    if !is_hermitian
        return "the form B is not Hermitian"
    end
    # 2. B is positive definite iff G is (nothing is returned otherwise).
    gram = rational_gram_matrix(ring, B)
    short_vectors_of_B = vectors_of_value_at_most_one(gram)
    if short_vectors_of_B === nothing
        return "the form B is not positive definite"
    end
    # 3. B[v] = 1 for every v in M.
    for i in 1:nrows(M)
        if form_value(gram, M, i) != 1
            return "B[v] != 1 for a stored minimal vector v"
        end
    end
    # 4. M = all nonzero v with B[v] <= 1, up to sign.  With 3: m(B) = 1 and Min(B) = M.
    stored_vectors = set_up_to_sign(M)
    if short_vectors_of_B != stored_vectors
        not_stored = length(setdiff(short_vectors_of_B, stored_vectors))
        not_returned = length(setdiff(stored_vectors, short_vectors_of_B))
        return "Min(B) is not the stored set: $not_stored of the vectors v with B[v] <= 1 " *
               "returned by Hecke are not stored, $not_returned stored vectors were not " *
               "returned by Hecke"
    end
    return ""
end

"""
    check_cells(cert)

Records a failure (tag cells) for every cell whose form B does not have Min(B) = Min(σ).
"""
function check_cells(cert::Certificate)
    for id in sort(collect(keys(cert.cells)))
        σ = cert.cells[id]
        reason = problem_with_form(cert.ring, σ.form, σ.min_vectors)
        if !isempty(reason)
            fail!("cells", "cell $id: $reason")
        end
    end
    count!("cells: forms B with Min(B) = Min(sigma) verified", length(cert.cells))
end
