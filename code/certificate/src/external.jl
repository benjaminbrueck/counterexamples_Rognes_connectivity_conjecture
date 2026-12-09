# external.jl -- the two places where external programs make decisions: polymake computes the
# facets of a cone, Hecke lists the short vectors of a positive definite form.
#
# Each output is verified exactly here.  What is trusted is only that it is complete: that
# polymake's list contains every facet, and that Hecke's list contains every vector v with
# B[v] <= 1 (paper, end of Section 5.5 "The checker").  Everything else is checked: every
# facet returned by polymake is a face of the right dimension, and every vector returned by
# Hecke is evaluated by the caller (cells.jl).

# polymake's exact convex hull backend (ppl), used for every cone.
const BACKEND = "ppl.convex_hull"

"""
    integer_normal(normal)

The rational vector `normal` multiplied by the least common multiple of its denominators,
as an integer column matrix.
"""
function integer_normal(normal::Vector{Rational{BigInt}})
    common_denominator = lcm([denominator(entry) for entry in normal])
    scaled = [numerator(entry * common_denominator) for entry in normal]
    return matrix(ZZ, length(normal), 1, scaled)
end

"""
    verified_facets(q_rows, face)

The facets of the cone spanned by the rows of `q_rows` that contain the face spanned by the
rows with indices in `face` (all facets if `face` is empty).  Each facet is returned as the
sorted list of indices of the rows on it.  Returns nothing if polymake's answer fails any of
the exact tests.
"""
function verified_facets(q_rows::ZZMatrix, face::Vector{Int})
    rank_of_cone = rank(q_rows)
    rank_of_face = 0
    if !isempty(face)
        rank_of_face = rank(q_rows[face, :])
    end
    # The facets of C + lin(face), C the cone of the rows, are the facets of C containing the face.
    if isempty(face)
        cone = Polymake.polytope.Cone(INPUT_RAYS=Matrix{BigInt}(q_rows))
    else
        other_rows = setdiff(1:nrows(q_rows), face)
        cone = Polymake.polytope.Cone(INPUT_RAYS=Matrix{BigInt}(q_rows[other_rows, :]),
                                      INPUT_LINEALITY=Matrix{BigInt}(q_rows[face, :]))
    end
    normals = Matrix{Rational{BigInt}}(cone.FACETS)
    # Sanity test: polymake's dimensions are the exact ranks.
    is_cone_dimension = Int(cone.CONE_DIM) == rank_of_cone
    is_lineality_dimension = Int(cone.LINEALITY_DIM) == rank_of_face
    if !(is_cone_dimension && is_lineality_dimension)
        return nothing
    end
    facets = Set{Vector{Int}}()
    for i in 1:size(normals, 1)
        # Normal of one sign on all rows: its zero set is a face of C; of rank rank(C) - 1: a facet.
        normal = integer_normal(normals[i, :])
        products = q_rows * normal
        values_on_rows = [products[j, 1] for j in 1:nrows(q_rows)]
        on_facet = [j for j in 1:nrows(q_rows) if iszero(values_on_rows[j])]
        is_nonnegative = all(value >= 0 for value in values_on_rows)
        is_nonpositive = all(value <= 0 for value in values_on_rows)
        is_one_sided = is_nonnegative || is_nonpositive
        contains_face = issubset(face, on_facet)
        is_facet = rank(q_rows[on_facet, :]) == rank_of_cone - 1
        if !(is_one_sided && contains_face && is_facet)
            return nothing
        end
        push!(facets, on_facet)
    end
    # No facet twice.
    if length(facets) != size(normals, 1)
        return nothing
    end
    return facets
end

"""
    vectors_of_value_at_most_one(gram)

The set of all nonzero integer vectors v with v^T G v <= 1, one of each pair ±v, made
canonical (arithmetic.jl); G = `gram`, a symmetric rational matrix.  Returns nothing if G is
not positive definite.
"""
function vectors_of_value_at_most_one(gram::QQMatrix)
    # Positive definite: all leading principal minors are positive.
    for i in 1:nrows(gram)
        if det(gram[1:i, 1:i]) <= 0
            return nothing
        end
    end
    # Trusted: Hecke's list is complete.  The values it reports are not used.
    lattice = integer_lattice(gram=gram)
    result = Set{Vector{ZZRingElem}}()
    for (short_vector, reported_value) in short_vectors(lattice, 1)
        integer_vector = [ZZ(entry) for entry in short_vector]
        push!(result, canonical_up_to_sign(integer_vector))
    end
    return result
end
