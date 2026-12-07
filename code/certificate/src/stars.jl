# stars.jl -- paper, Section 4.3.7 "Completeness of R": condition (C3) of Proposition 3.7,
# verified with Corollary 3.9 for every σ in the support of φ.
#
# In:  the forms A_1, A_2, ... of the certificate; for each σ its star, read line by line from a
#      shard (star_files.jl): the set S0 of top-dimensional cells P = g (cell of A_j), then for
#      each P the facets F of P that contain σ, each with a pair (P', g), and the (k+1)-faces τ
#      of P that contain σ, each with a pair (ρ, h).
# Out: failures (tag complete).  Without failures, every (k+1)-cell containing σ is h ρ with h in Γ
#      and ρ in R.  The facets of a cone come from polymake, each verified exactly (external.jl);
#      that no facet is missing is trusted.

"""
    check_perfect_forms(cert)

Section 4.3.7, before the three items: every form A_j of the certificate is perfect, with
minimum 1 and Min(A_j) the listed vectors.  Failures are recorded with tag complete.
"""
function check_perfect_forms(cert::Certificate)
    for (j, (form, min_vectors)) in enumerate(cert.perfect_forms)
        # The listed vectors are one of each pair ±v, as for the cells of the certificate.
        listed_vectors = [row_as_vector(min_vectors, i) for i in 1:nrows(min_vectors)]
        is_canonical = all([canonical_up_to_sign(v) == v for v in listed_vectors])
        is_distinct = allunique(rows_up_to_sign(min_vectors))
        if !(is_canonical && is_distinct)
            fail!("complete", "perfect form A_$j (entry $(j-1) of perfect_forms): min_vectors: " *
                              "a vector is not the canonical one of +-v, or repeated")
        end
        # As in Section 4.3.1 "Cells": A_j is positive definite and Min(A_j) = the listed vectors.
        reason = problem_with_form(cert.ring, form, min_vectors)
        if !isempty(reason)
            fail!("complete", "perfect form A_$j (entry $(j-1) of perfect_forms): $reason")
        end
        # A_j is perfect: the q(v), v in Min(A_j), span H_n, which has dimension n^2.
        if rank(q_vectors(cert.ring, min_vectors)) != cert.n^2
            fail!("complete", "perfect form A_$j (entry $(j-1) of perfect_forms): not perfect " *
                              "(the q(v), v in min_vectors, span less than dimension n^2)")
        end
    end
end

"""
    min_vectors_of(cert, P)

Min(P) for the top-dimensional cell P = g (cell of A_j): the vectors g m_l for the minimal
vectors m_1, m_2, ... of A_j, one per row and in this order (paper, Section 3.1:
Min(g τ) = g Min(τ)).  Row l is "position l" in Min(P).
"""
min_vectors_of(cert::Certificate, P::TopCell) = apply(P.g, cert.perfect_forms[P.j][2])

"""
    facets_and_faces_containing_σ(cert, j, positions_of_σ, σ)

The facets and the (k+1)-faces of the perfect cone of A_j that contain the q(m_l), l in
positions_of_σ; each as the sorted positions l of its minimal vectors.  Returns nothing if
polymake's facet list fails the exact check.
"""
function facets_and_faces_containing_σ(cert::Certificate, j, positions_of_σ, σ::Cell)
    q_min_vectors = q_vectors(cert.ring, cert.perfect_forms[j][2])
    facets = verified_facets(q_min_vectors, positions_of_σ)
    if facets === nothing
        return nothing
    end
    # The intersection S_l of those facets that contain q(m_l) is the smallest face that
    # contains σ and m_l.  A (k+1)-face τ containing σ is S_l for every m_l in τ outside σ.
    all_positions = collect(1:nrows(q_min_vectors))
    faces = Set{Vector{Int}}()
    for l in setdiff(all_positions, positions_of_σ)
        S_l = all_positions
        for F in facets
            if l in F
                S_l = intersect(S_l, F)
            end
        end
        # A face of dimension k + 1 = dim σ + 1 is spanned by q-vectors of rank dim σ + 2.
        if rank(q_min_vectors[S_l, :]) == σ.dim + 2
            push!(faces, S_l)
        end
    end
    return facets, faces
end

"""
    check_facets_of_P(cert, σ, i, min_vectors_P, facets, entries, S0, failures)

Section 4.3.7, second item, for P = P_i: every listed pair (P', g) satisfies the hypothesis
of Corollary 3.9, and the listed facets of P that contain σ are exactly the computed
`facets`.  Returns the number of listed facets.
"""
function check_facets_of_P(cert::Certificate, σ::Cell, i, min_vectors_P, facets, entries, S0,
                           failures)
    min_vectors_σ = set_up_to_sign(σ.min_vectors)
    listed_facets = Vector{Int}[]
    for entry in entries
        facet = read_facet_entry(entry, i, length(S0), length(min_vectors_P), cert)
        push!(listed_facets, facet.F)
        g = facet.g
        P_neighbour = S0[facet.P_neighbour]
        g_min_vectors_P_neighbour = set_up_to_sign(apply(g, min_vectors_of(cert, P_neighbour)))
        # g is in Γ (read_facet_entry), and in Γ_σ if g Min(σ) = Min(σ).
        is_in_stabiliser_of_σ = (set_up_to_sign(apply(g, σ.min_vectors)) == min_vectors_σ)
        # F ⊆ g P' if Min(F) ⊆ g Min(P').
        is_F_in_g_P_neighbour = issubset(min_vectors_P[facet.F], g_min_vectors_P_neighbour)
        # g P' ≠ P if g Min(P') ≠ Min(P), since a cell is determined by its minimal vectors.
        is_g_P_neighbour_not_P = (g_min_vectors_P_neighbour != Set(min_vectors_P))
        if !(is_in_stabiliser_of_σ && is_F_in_g_P_neighbour && is_g_P_neighbour_not_P)
            message = "cell P_$i of S0: facet F with pair (P_$(facet.P_neighbour - 1), g): g is " *
                      "not in the stabiliser of sigma, Min(F) is not contained in g Min(P'), " *
                      "or g Min(P') = Min(P_$i)"
            record_star_failure!(failures, σ.id, message)
        end
    end
    if !(allunique(listed_facets) && Set(listed_facets) == facets)
        message = "cell P_$i of S0: the listed facets are not the $(length(facets)) facets " *
                  "of P_$i that contain sigma"
        record_star_failure!(failures, σ.id, message)
    end
    return length(listed_facets)
end

"""
    check_faces_of_P(cert, σ, i, min_vectors_P, faces, entries, R_set, R_met, failures)

Section 4.3.7, third item, for P = P_i: every listed (k+1)-face τ has a pair (ρ, h) with ρ
in R and h ρ = τ, and the listed (k+1)-faces of P that contain σ are exactly the computed
`faces`.  Adds each such ρ to R_met.  Returns the number of listed faces.
"""
function check_faces_of_P(cert::Certificate, σ::Cell, i, min_vectors_P, faces, entries, R_set,
                          R_met, failures)
    listed_faces = Vector{Int}[]
    for entry in entries
        face = read_face_entry(entry, i, length(min_vectors_P), cert)
        push!(listed_faces, face.τ)
        # h is in Γ (read_face_entry); h ρ = τ if h Min(ρ) = Min(τ).
        is_h_ρ_equal_τ = false
        if face.ρ_id in R_set
            ρ = cert.cells[face.ρ_id]
            h_min_vectors_ρ = set_up_to_sign(apply(face.h, ρ.min_vectors))
            is_h_ρ_equal_τ = (h_min_vectors_ρ == Set(min_vectors_P[face.τ]))
        end
        if is_h_ρ_equal_τ
            push!(R_met, face.ρ_id)
        else
            message = "cell P_$i of S0: (k+1)-face tau with pair ($(face.ρ_id), h): " *
                      "$(face.ρ_id) is not in R, or h Min(rho) != Min(tau)"
            record_star_failure!(failures, σ.id, message)
        end
    end
    if !(allunique(listed_faces) && Set(listed_faces) == faces)
        message = "cell P_$i of S0: the listed (k+1)-faces are not the $(length(faces)) " *
                  "(k+1)-faces of P_$i that contain sigma"
        record_star_failure!(failures, σ.id, message)
    end
    return length(listed_faces)
end

"""
    check_star(cert, σ_id, S0_size, stream, R_set, R_met)

The three items of Section 4.3.7 for the star of σ, whose lines are read from `stream` after
its header.  Returns the failures of this star (record_star_failure!, star_files.jl).  Adds
to R_met the ρ in R that are met as h^-1 τ.
"""
function check_star(cert::Certificate, σ_id, S0_size, stream::IO, R_set, R_met)
    failures = String[]
    σ = cert.cells[σ_id]
    min_vectors_σ = set_up_to_sign(σ.min_vectors)
    # First item: read S0, the cells P_i for i = 0, ..., S0_size - 1, stored in S0[i + 1]; for
    # each P the positions in Min(P) of the minimal vectors of σ; every P contains σ.
    S0 = TopCell[]
    positions_of_σ_in_S0 = Vector{Int}[]
    for i in 0:S0_size-1
        P = read_S0_line(stream, i, cert)
        push!(S0, P)
        min_vectors_P = rows_up_to_sign(min_vectors_of(cert, P))
        positions_of_σ = [l for l in eachindex(min_vectors_P) if min_vectors_P[l] in min_vectors_σ]
        push!(positions_of_σ_in_S0, positions_of_σ)
        # The vectors of Min(P) are distinct up to sign, so Min(σ) ⊆ Min(P) if and only if
        # Min(σ) occurs at |Min(σ)| positions.
        if length(positions_of_σ) != nrows(σ.min_vectors)
            message = "cell P_$i of S0: Min(P_$i) does not contain Min($σ_id)"
            record_star_failure!(failures, σ_id, message)
        end
    end
    if !isempty(failures)
        # The second and third items need the first: the rest of the star is not checked.
        skip_lines(stream, S0_size)
        return failures
    end
    # Second and third item, one line for each P_i, i = 0, ..., S0_size - 1.
    for i in 0:S0_size-1
        line = read_facets_and_faces_line(stream, i)
        P = S0[i+1]
        min_vectors_P = rows_up_to_sign(min_vectors_of(cert, P))
        # P = g (cell of A_j), and X -> g X g^* is linear with g q(m_l) g^* = q(g m_l) (paper,
        # Section 3.1).  So the facets and faces of P that contain σ are, position by position,
        # those of the perfect cone of A_j that contain the q(m_l), l in positions_of_σ.
        positions_of_σ = positions_of_σ_in_S0[i+1]
        computed = facets_and_faces_containing_σ(cert, P.j, positions_of_σ, σ)
        if computed === nothing
            message = "cell P_$i of S0: polymake's facet list failed the exact check"
            record_star_failure!(failures, σ_id, message)
            continue
        end
        facets, faces = computed
        number_of_facets = check_facets_of_P(cert, σ, i, min_vectors_P, facets,
                                             line.facet_entries, S0, failures)
        number_of_faces = check_faces_of_P(cert, σ, i, min_vectors_P, faces, line.face_entries,
                                           R_set, R_met, failures)
        count!("complete: facets containing sigma", number_of_facets)
        count!("complete: (k+1)-faces containing sigma", number_of_faces)
    end
    count!("complete: cells of S0", S0_size)
    return failures
end
