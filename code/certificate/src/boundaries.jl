# boundaries.jl -- paper, Section 5.5.3 "Boundaries": orientation signs, boundary of a cell in V^χ.
#
# In:  a well-rounded cell σ of the certificate with its facet pairs (τ0, g).
# Out: for every paired facet τ = g τ0 of σ the coefficient c with [τ] = c [τ0] in V^χ,
#      and the well-rounded facets of σ without a pair.
# Guaranteed: every pair is checked: g Min(τ0) is exactly the set of minimal vectors of a facet of
#   the cone σ̂, no facet is paired twice, τ0 is well rounded.  The facets of σ̂ come from polymake,
#   each one verified exactly (external.jl); that no facet is missing is trusted.
# Orientations, the boundary and the twist relation [g τ] = χ(g) [τ] are those of the paper,
#   Section 4.2, paragraphs "Orientations", "The complex of well-rounded cells" and "Twisted coefficients".

"""
    sign_of_change_of_basis(basis, other)

Sign of det T, where the rows of `basis` and the rows of `other` are two bases of the same
subspace and other = T * basis.
"""
function sign_of_change_of_basis(basis::ZZMatrix, other::ZZMatrix)
    # Since other = T * basis, we have other * basis^T = T * (basis * basis^T).
    # det(basis * basis^T) > 0, because it is the Gram determinant of linearly independent rows.
    # Hence sign det T = sign det(other * basis^T).
    # Warning: valid only if the rows of `other` lie in the span of the rows of `basis`.
    # Every caller states the test by which it knows this.
    product = other * transpose(basis)
    return sign(Int, det(product))
end

"""
    ε(ring, σ, g)

The orientation character ε_σ(g) in {1, -1} of an element g of the stabiliser of σ.
Valid only if g Min(σ) = Min(σ) (up to sign) is already known; the caller tests this.
"""
function ε(ring::QuadraticRing, σ::Cell, g::GroupElement)
    # 1. The orientation of σ is given by minimal vectors (v_0, ..., v_k); the vectors
    #    q(v_0), ..., q(v_k) form the basis σ.orientation_basis of the span of σ̂.
    # 2. g sends σ with this orientation to gσ = σ with the orientation (g v_0, ..., g v_k).
    # 3. The vectors g v_i are minimal vectors of σ, because g Min(σ) = Min(σ) (tested by the
    #    caller).  So q(g v_0), ..., q(g v_k) is a second basis of the span of σ̂, and ε_σ(g) is
    #    the sign of the change of basis between the two.
    oriented_vectors = σ.min_vectors[σ.orientation, :]
    image_vectors = apply(g, oriented_vectors)
    image_basis = q_vectors(ring, image_vectors)
    return sign_of_change_of_basis(σ.orientation_basis, image_basis)
end

"""
    facet_coefficient(ring, character, σ, facet, τ0, g)

The coefficient c with [τ] = c [τ0] in V^χ, for the facet τ = g τ0 of σ with the orientation
induced by σ.  `facet` lists the indices into σ.min_vectors of the minimal vectors of τ; the
caller has checked that they are exactly the vectors g Min(τ0) and form a facet of σ̂.
"""
function facet_coefficient(ring::QuadraticRing, character::String, σ::Cell, facet::Vector{Int},
                           τ0::Cell, g::GroupElement)
    # 1. Choose a minimal vector v of σ that is not a minimal vector of τ.
    # The first index into σ.min_vectors that is not in the facet.
    outside_index = findfirst(i -> !(i in facet), 1:nrows(σ.min_vectors))
    q_outside = σ.q_min_vectors[outside_index:outside_index, :]
    # 2. Transported orientation: τ0 is oriented by (u_1, ..., u_k), and g τ0 = τ gets the
    #    orientation (g u_1, ..., g u_k).  The vectors b_i = q(g u_i) are a basis of the span of τ̂.
    oriented_vectors = τ0.min_vectors[τ0.orientation, :]
    transported_vectors = apply(g, oriented_vectors)
    transported_basis = q_vectors(ring, transported_vectors)
    # 3. Induced orientation: (b_1, ..., b_k) is positive for the orientation of τ induced by σ
    #    if and only if (q(v), b_1, ..., b_k) is a positive basis of the span of σ̂.  So the sign
    #    of the change of basis from the orientation of σ to (q(v), b_1, ..., b_k) gives
    #    τ = orientation_sign * (g τ0) in V_k, where τ has the induced and g τ0 the transported
    #    orientation.
    #    The rows q(v), b_1, ..., b_k lie in the span of σ̂: v is in Min(σ), and g Min(τ0) is
    #    contained in Min(σ) (tested by the caller: no index in `facet` is 0).
    candidate_basis = vcat(q_outside, transported_basis)
    orientation_sign = sign_of_change_of_basis(σ.orientation_basis, candidate_basis)
    # 4. Twist relation [g τ0] = χ(g) [τ0], hence [τ] = orientation_sign * χ(g) * [τ0].
    return orientation_sign * χ(character, g)
end

"""
    boundary_terms(cert, σ, is_in_z)

The boundary of σ through its facet pairs.  Returns (terms, unpaired, failed):
terms = [(identifier of τ0, c)] with [τ] = c [τ0] for each paired facet τ; unpaired = the
well-rounded facets of σ without a pair (index sets into σ.min_vectors); failed = whether a
failure was recorded.  Failures are recorded with tag boundaries; an unpaired well-rounded
facet is a failure if `is_in_z`.  `is_in_z`: true for a cell of the chain z, false for an
element of R.
"""
function boundary_terms(cert::Certificate, σ::Cell, is_in_z::Bool)
    terms = Tuple{String,Int}[]
    paired_facets = Set{Vector{Int}}()
    failed = false
    # The facets of the cone σ̂, each given by the sorted indices of the minimal vectors on it.
    facets = verified_facets(σ.q_min_vectors, Int[])
    if facets === nothing
        fail!("boundaries", "cell $(σ.id): polymake's facet list failed the exact check")
        return terms, Vector{Int}[], true
    end
    index_in_σ = Dict(v => i for (i, v) in enumerate(rows_up_to_sign(σ.min_vectors)))
    for (τ0_id, g) in σ.facet_pairs
        τ0 = cert.cells[τ0_id]
        # The vectors g Min(τ0) as indices into σ.min_vectors; 0 marks a vector not in Min(σ).
        image_up_to_sign = rows_up_to_sign(apply(g, τ0.min_vectors))
        facet = sort([get(index_in_σ, v, 0) for v in image_up_to_sign])
        problem = ""
        if 0 in facet
            problem = "g Min(tau0) is not contained in Min($(σ.id))"
        elseif !(facet in facets)
            problem = "g Min(tau0) is not the set of minimal vectors of a facet"
        elseif facet in paired_facets
            problem = "this facet has a second facet pair"
        elseif !τ0.is_well_rounded
            problem = "tau0 is not well-rounded"
        end
        if !isempty(problem)
            fail!("boundaries", "cell $(σ.id): facet pair (tau0 $τ0_id, g): $problem")
            failed = true
            continue
        end
        push!(paired_facets, facet)
        coefficient = facet_coefficient(cert.ring, cert.character, σ, facet, τ0, g)
        push!(terms, (τ0_id, coefficient))
    end
    # Facets that are not well rounded lie in the boundary of X_n^* and do not contribute.
    unpaired_facets = setdiff(facets, paired_facets)
    unpaired = [facet for facet in unpaired_facets if spans_K_n(cert.ring, σ.min_vectors[facet, :])]
    if is_in_z && !isempty(unpaired)
        fail!("boundaries", "cell $(σ.id): $(length(unpaired)) well-rounded facets have no " *
                             "facet pair")
        failed = true
    end
    return terms, unpaired, failed
end
