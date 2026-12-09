# arithmetic.jl -- the ring O = O(d), vectors in O^n, the map q, elements of Γ = GL_n(O) and
# their action, well-roundedness (paper, Section 4.1 "Perfect forms and cells").
#
# All arithmetic is exact: integers and rationals of FLINT, elements of K = Q(sqrt d) in Nemo.
# From Nemo (loaded in VoronoiCert.jl): the types ZZRingElem, ZZMatrix, AbsSimpleNumField(Elem)
# and the functions ZZ, QQ, polynomial_ring, number_field, coeff, matrix, zero_matrix, det,
# rank, nrows, ncols, transpose. Everything else in this file is plain Julia.
# When det, rank and tr (cells.jl) are run on Nemo's types, they are exact: for integer and
# rational matrices FLINT's methods, for matrices over K AbstractAlgebra's generic elimination
# with Nemo's arithmetic in K; never floating-point linear algebra.
# Storage (FORMAT.md, Section 1): an element x + y w of O is the integer pair (x, y); a vector
# v in O^n is the 2n integers (x_1, y_1, ..., x_n, y_n) with v_i = x_i + y_i w; a set of
# vectors is an integer matrix with one vector per row.

"""
    QuadraticRing

The ring O = O(d) = Z[w] of integers of K = Q(sqrt d), where w^2 = t w - s.
"""
struct QuadraticRing
    d::Int
    t::Int
    s::Int
    K::AbsSimpleNumField
    w::AbsSimpleNumFieldElem
end

# The rings of the paper, d => (t, s).  In each case Z[w] is the ring of integers of K, and its
# only units are 1 and -1:
#   d = -2:   w = sqrt(-2),           w^2 = -2
#   d = -7:   w = (1 + sqrt(-7))/2,   w^2 = w - 2
#   d = -11:  w = (1 + sqrt(-11))/2,  w^2 = w - 3
const RINGS = Dict(-2 => (0, 2), -7 => (1, 2), -11 => (1, 3))

# The two characters χ of Γ (paper, Section 4.2): the trivial character and the determinant.
const CHARACTERS = ("trivial", "det")

"""
    make_ring(d)

The ring O(d), for d in keys(RINGS).
"""
function make_ring(d)
    t, s = RINGS[d]
    polynomials, variable = polynomial_ring(QQ, "x")
    K, w = number_field(variable^2 - t * variable + s, "w")
    return QuadraticRing(d, t, s, K, w)
end

"""
    complex_conjugate(ring, element)

The complex conjugate of an element of K.
"""
function complex_conjugate(ring::QuadraticRing, element)
    # element = x + y w, and conj(w) = t - w.
    x = coeff(element, 0)
    y = coeff(element, 1)
    return x + ring.t * y - y * ring.w
end

# ---- Elements of Γ = GL_n(O) ---------------------------------------------------------------------

"""
    GroupElement

An element g of Γ = GL_n(O).  It is built only once det g = ±1 is known: when a matrix is
read (`read_group_element`, read_certificate.jl) or found by the equivalence search.
"""
struct GroupElement
    # entries[i, j] = (x, y) is the entry x + y w of g
    entries::Matrix{NTuple{2,ZZRingElem}}
    # g acts on column vectors, v -> g v; on stored vectors (rows) this is
    # vectors -> vectors * row_action (see `apply`)
    row_action::ZZMatrix
    # det g, which is 1 or -1
    det::Int
end

"""
    integer_matrix_of_action(ring, entries)

The 2n x 2n integer matrix of v -> g v on stored vectors (as columns), for the matrix g over O
with the given entries.
"""
function integer_matrix_of_action(ring::QuadraticRing, entries)
    n = size(entries, 1)
    action = zero_matrix(ZZ, 2n, 2n)
    for i in 1:n
        for j in 1:n
            # Block (i, j): (x + y w)(x' + y' w) = (x x' - s y y') + (y x' + (x + t y) y') w.
            x, y = entries[i, j]
            action[2i - 1, 2j - 1] = x
            action[2i - 1, 2j] = -ring.s * y
            action[2i, 2j - 1] = y
            action[2i, 2j] = x + ring.t * y
        end
    end
    return action
end

"""
    GroupElement(ring, entries, determinant)

The element g with the given entries; `determinant` = det g must already be known to be ±1.
"""
function GroupElement(ring::QuadraticRing, entries, determinant)
    row_action = transpose(integer_matrix_of_action(ring, entries))
    return GroupElement(entries, row_action, determinant)
end

"""
    matrix_over_K(ring, entries)

The matrix over K with the given entries (pairs (x, y) for x + y w).
"""
matrix_over_K(ring::QuadraticRing, entries) = matrix(ring.K, [x + y * ring.w for (x, y) in entries])

"""
    determinant_over_K(ring, entries)

The determinant, an element of K, of the matrix over O with the given entries.  A matrix over
O lies in Γ = GL_n(O) if and only if this determinant is a unit of O, that is, ±1.
"""
determinant_over_K(ring::QuadraticRing, entries) = det(matrix_over_K(ring, entries))

"""
    χ(character, g)

The value χ(g) in {1, -1}: 1 for the trivial character, det g for the determinant.
"""
function χ(character::String, g::GroupElement)
    if character == "trivial"
        return 1
    end
    return g.det
end

# ---- Vectors, up to sign -------------------------------------------------------------------------

"""
    row_as_vector(vectors, i)

The i-th stored vector (row i of `vectors`) as a list of 2n integers.
"""
row_as_vector(vectors::ZZMatrix, i) = [vectors[i, j] for j in 1:ncols(vectors)]

"""
    canonical_up_to_sign(v)

The one of v and -v whose first nonzero coordinate is positive (v itself if v = 0).  The only
units of O are ±1, so this chooses one vector of each pair ±v.
"""
function canonical_up_to_sign(v)
    # the index of the first nonzero coordinate
    i = findfirst(!iszero, v)
    if i === nothing
        return v
    end
    if v[i] > 0
        return v
    end
    return -v
end

"""
    rows_up_to_sign(vectors)

The canonical representatives of the stored vectors up to sign, in row order.
"""
function rows_up_to_sign(vectors::ZZMatrix)
    return [canonical_up_to_sign(row_as_vector(vectors, i)) for i in 1:nrows(vectors)]
end

"""
    set_up_to_sign(vectors)

The set of the stored vectors up to sign: two sets of vectors that are closed under v -> -v
are equal if and only if these sets are equal.
"""
set_up_to_sign(vectors::ZZMatrix) = Set(rows_up_to_sign(vectors))

"""
    apply(g, vectors)

The vectors g v, one per row, for the stored vectors v (rows); not made canonical up to sign.
"""
apply(g::GroupElement, vectors::ZZMatrix) = vectors * g.row_action

# ---- The map q -----------------------------------------------------------------------------------

"""
    q_vector(ring, v)

The coordinates of q(v) = v v^* in H_n, for a stored vector v: first the diagonal entries
N(v_1), ..., N(v_n), then for every i < j the integers x_ij, y_ij with
v_i conj(v_j) = x_ij + y_ij w.
These are linear coordinates on H_n, and integers for v in O^n.
"""
function q_vector(ring::QuadraticRing, v)
    n = div(length(v), 2)
    x = v[1:2:end]
    y = v[2:2:end]
    # Diagonal: N(x_i + y_i w) = x_i^2 + t x_i y_i + s y_i^2.
    coordinates = [x[i]^2 + ring.t * x[i] * y[i] + ring.s * y[i]^2 for i in 1:n]
    for i in 1:n
        for j in i+1:n
            # v_i conj(v_j) = (x_i x_j + t x_i y_j + s y_i y_j) + (y_i x_j - x_i y_j) w.
            x_ij = x[i] * x[j] + ring.t * x[i] * y[j] + ring.s * y[i] * y[j]
            y_ij = y[i] * x[j] - x[i] * y[j]
            push!(coordinates, x_ij)
            push!(coordinates, y_ij)
        end
    end
    return coordinates
end

"""
    q_vectors(ring, vectors)

The integer matrix with rows q(v), for the stored vectors v (rows).
"""
function q_vectors(ring::QuadraticRing, vectors::ZZMatrix)
    n = div(ncols(vectors), 2)
    result = zero_matrix(ZZ, nrows(vectors), n^2)
    for i in 1:nrows(vectors)
        coordinates = q_vector(ring, row_as_vector(vectors, i))
        for j in 1:n^2
            result[i, j] = coordinates[j]
        end
    end
    return result
end

# ---- Well-roundedness ----------------------------------------------------------------------------

"""
    vectors_over_K(ring, vectors)

The matrix over K whose columns are the stored vectors (the rows of `vectors`): n rows, one
column per vector.
"""
function vectors_over_K(ring::QuadraticRing, vectors::ZZMatrix)
    n = div(ncols(vectors), 2)
    number_of_vectors = nrows(vectors)
    columns = zero_matrix(ring.K, n, number_of_vectors)
    for j in 1:number_of_vectors
        for i in 1:n
            columns[i, j] = vectors[j, 2i - 1] + vectors[j, 2i] * ring.w
        end
    end
    return columns
end

"""
    spans_K_n(ring, vectors)

Whether the stored vectors span K^n: the matrix over K with these vectors as columns has
rank n.  A cell σ is well rounded if Min(σ) spans C^n (paper, Definition 4.4); for vectors in
K^n this is the same as spanning K^n.
"""
function spans_K_n(ring::QuadraticRing, vectors::ZZMatrix)
    n = div(ncols(vectors), 2)
    return rank(vectors_over_K(ring, vectors)) == n
end
