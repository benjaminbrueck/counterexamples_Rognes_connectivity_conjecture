# conditions.jl -- paper, Sections 5.5.4 "The cycle condition (C1)", 5.5.5 "The map φ",
# 5.5.6 "The cocycle condition (C2)" and 5.5.8 "The pairing (C4)" of Proposition 5.1.
#
# In:  the certificate; boundaries through facet pairs (boundaries.jl) and the search for
#      equivalences (equivalence.jl).
# Out: failures with the tag of the step (cycle, phi, cocycle, pairing) and the value φ(z).
# Guaranteed, if no failure is recorded: (C1); φ is well defined (Section 5.1: the σ_i are
#   χ-orientable and pairwise inequivalent); (C2); (C4).  A value φ(τ) = 0 used in (C2) or (C4)
#   is recorded there as an Obligation and proved in the same step by `prove_obligations`.
# Cells with a vanishing witness have class 0 (Lemma 4.8) and are skipped in (C1), (C2), (C4).

"""
    Obligation

The claim φ(τ) = 0 for a cell or facet τ, used in (C2) (`check_cocycle`) or in (C4)
(`pairing_obligations`, `check_pairing`), and proved by `prove_obligations`: τ is not
Γ-equivalent to any σ_i in the support of φ.
"""
struct Obligation
    # which cell or facet, as in the failure message
    description::String
    # Min(τ), one vector per row
    min_vectors::ZZMatrix
end

# ---- Section 5.5.4 "The cycle condition (C1)" ---------------------------------------------------

"""
    check_vanishing_witnesses(cert)

For every cell σ with a vanishing witness g: g is in Γ_σ and ε_σ(g) ≠ χ(g), so [σ] = 0
(Lemma 4.8).  Failures are recorded with tag cycle.
"""
function check_vanishing_witnesses(cert::Certificate)
    for σ in values(cert.cells)
        g = σ.vanishing_witness
        if g === nothing
            continue
        end
        # ε is evaluated only after the test g Min(σ) = Min(σ).
        is_in_stabiliser = set_up_to_sign(apply(g, σ.min_vectors)) == set_up_to_sign(σ.min_vectors)
        if !(is_in_stabiliser && ε(cert.ring, σ, g) * χ(cert.character, g) == -1)
            fail!("cycle", "cell $(σ.id): vanishing_witness g: g Min($(σ.id)) != Min($(σ.id)), " *
                           "or epsilon(g) = chi(g)")
        end
    end
end

"""
    check_cycle(cert)

Condition (C1): [∂z] = 0 in V^χ_{k-1}.  The cells of z are well-rounded k-cells, and every
coefficient of [∂z] = Σ c_j [τ_j] is 0 or belongs to a τ_j with [τ_j] = 0.  Failures are
recorded with tags boundaries (boundary_terms) and cycle.
"""
function check_cycle(cert::Certificate)
    cells = cert.cells
    k = cert.k
    # The coefficients c_j of [∂z] = Σ c_j [τ_j], by the identifier of τ_j.
    boundary = Dict{String,QQFieldElem}()
    boundary_failed = false
    for (σ_id, a) in cert.z
        σ = cells[σ_id]
        if !(σ.dim == k && σ.is_well_rounded)
            fail!("cycle", "cell $σ_id of z: not a well-rounded cell of dimension $k")
        end
        # [σ] = 0 (vanishing witness): the term a σ does not change [∂z].
        if σ.vanishing_witness !== nothing
            continue
        end
        terms, unpaired, failed = boundary_terms(cert, σ, true)
        if failed
            boundary_failed = true
            continue
        end
        for (τ0_id, coefficient) in terms
            boundary[τ0_id] = get(boundary, τ0_id, QQ(0)) + a * coefficient
        end
    end
    # A failure in a boundary makes the coefficients meaningless: no further failures.
    if boundary_failed
        return
    end
    for (τ0_id, total) in boundary
        is_zero_class = cells[τ0_id].vanishing_witness !== nothing
        if !iszero(total) && !is_zero_class
            fail!("cycle", "(C1) fails: [partial z] has the coefficient $total at [$τ0_id], " *
                           "and $τ0_id has no vanishing_witness")
        end
    end
end

# ---- Section 5.5.5 "The map φ" ------------------------------------------------------------------

"""
    check_φ_cells(cert)

Every σ_i in the support of φ is a well-rounded k-cell without vanishing witness.  Failures
are recorded with tag phi.
"""
function check_φ_cells(cert::Certificate)
    k = cert.k
    for σ_id in keys(cert.φ)
        σ = cert.cells[σ_id]
        is_valid = σ.dim == k && σ.is_well_rounded && σ.vanishing_witness === nothing
        if !is_valid
            fail!("phi", "cell $σ_id of supp phi: not a well-rounded cell of dimension $k " *
                         "without vanishing_witness")
        end
    end
end

"""
    check_stabilisers_of_φ_cells(cert)

For every σ_i in the support of φ: the whole stabiliser Γ_σ, found by the search of Section
5.5.2, has the stated order, and ε_σ(g) = χ(g) on it (σ is χ-orientable).  Failures are
recorded with tag phi.
"""
function check_stabilisers_of_φ_cells(cert::Certificate)
    for σ_id in sort(collect(keys(cert.φ)))
        σ = cert.cells[σ_id]
        stabiliser = equivalences(cert.ring, σ.min_vectors, σ.min_vectors)
        order = length(stabiliser)
        if order != σ.stabiliser_order
            fail!("phi", "cell $σ_id of supp phi: the stabiliser has order $order, but " *
                         "stabiliser_order = $(σ.stabiliser_order)")
        end
        # ε may be evaluated: every g found satisfies g Min(σ) = Min(σ).
        is_χ_orientable = all(ε(cert.ring, σ, g) * χ(cert.character, g) == 1 for g in stabiliser)
        if !is_χ_orientable
            fail!("phi", "cell $σ_id of supp phi: not chi-orientable (epsilon(g) != chi(g) " *
                         "for some g in the stabiliser)")
        end
    end
end

"""
    φ_cells_by_invariants(cert)

The identifiers of the σ_i in the support of φ, grouped by `invariants` of Min(σ_i).  Only cells in
the same group can be Γ-equivalent (precheck to save time).
"""
function φ_cells_by_invariants(cert::Certificate)
    cells_by_invariants = Dict{Any,Vector{String}}()
    for σ_id in sort(collect(keys(cert.φ)))
        key = invariants(cert.ring, cert.cells[σ_id].min_vectors)
        if !haskey(cells_by_invariants, key)
            cells_by_invariants[key] = String[]
        end
        push!(cells_by_invariants[key], σ_id)
    end
    return cells_by_invariants
end

"""
    check_φ_cells_inequivalent(cert)

The σ_i in the support of φ are pairwise not Γ-equivalent, by the search of Section 5.5.2.
Failures are recorded with tag phi.
"""
function check_φ_cells_inequivalent(cert::Certificate)
    for ids in values(φ_cells_by_invariants(cert))
        for i in 1:length(ids)
            for j in i+1:length(ids)
                σ_i = cert.cells[ids[i]]
                σ_j = cert.cells[ids[j]]
                found = equivalences(cert.ring, σ_i.min_vectors, σ_j.min_vectors;
                                     first_only=true)
                if !isempty(found)
                    fail!("phi", "cells $(ids[i]) and $(ids[j]) of supp phi are Gamma-equivalent")
                end
            end
        end
    end
end

# ---- Section 5.5.6 "The cocycle condition (C2)" -------------------------------------------------

"""
    check_cocycle(cert)

Condition (C2): φ(∂ρ) = 0 for every ρ in R; the cells of R are well-rounded (k+1)-cells.
Returns the obligations φ(τ) = 0 used here, for the facets τ = g τ0 with τ0 outside the
support of φ and for the well-rounded facets without facet pair.  Failures are recorded with
tags boundaries (boundary_terms) and cocycle.
"""
function check_cocycle(cert::Certificate)
    cells = cert.cells
    k = cert.k
    obligations = Obligation[]
    for ρ_id in cert.R
        ρ = cells[ρ_id]
        if !(ρ.dim == k + 1 && ρ.is_well_rounded)
            fail!("cocycle", "cell $ρ_id of R: not a well-rounded cell of dimension $(k + 1)")
        end
        # [ρ] = 0 (vanishing witness): then [∂ρ] = 0 and φ(∂ρ) = 0.
        if ρ.vanishing_witness !== nothing
            continue
        end
        terms, unpaired, failed = boundary_terms(cert, ρ, false)
        if failed
            continue
        end
        # φ(∂ρ) = Σ c φ(τ0) over the facets τ = g τ0 with [τ] = c [τ0].
        φ_of_boundary = QQ(0)
        for (τ0_id, coefficient) in terms
            if haskey(cert.φ, τ0_id)
                φ_of_boundary += coefficient * cert.φ[τ0_id]
            else
                # Obligation φ(τ0) = 0, proved by prove_obligations.
                description = "tau0 $τ0_id of a facet pair of the cell $ρ_id of R"
                τ0 = cells[τ0_id]
                push!(obligations, Obligation(description, τ0.min_vectors))
            end
        end
        # Obligation φ(τ) = 0 for each facet τ without pair, proved by prove_obligations.
        for facet in unpaired
            # The certificate file counts positions from 0 (as Python does), Julia counts from 1.
            zero_based_facet = [index - 1 for index in facet]
            description = "the facet $zero_based_facet (without facet pair) of the cell $ρ_id of R"
            push!(obligations, Obligation(description, ρ.min_vectors[facet, :]))
        end
        if !iszero(φ_of_boundary)
            fail!("cocycle", "(C2) fails: phi(partial rho) = $φ_of_boundary for the cell " *
                             "rho = $ρ_id of R")
        end
    end
    return obligations
end

# ---- Section 5.5.8 "The pairing (C4)" -----------------------------------------------------------

"""
    pairing_obligations(cert)

The obligations φ(σ) = 0 used by `check_pairing`: one for each cell σ of z outside the support
of φ and without vanishing witness.
"""
function pairing_obligations(cert::Certificate)
    obligations = Obligation[]
    for (σ_id, a) in cert.z
        σ = cert.cells[σ_id]
        if σ.vanishing_witness === nothing && !haskey(cert.φ, σ_id)
            # Obligation φ(σ) = 0, proved by prove_obligations.
            description = "the cell $σ_id of z (outside supp phi)"
            push!(obligations, Obligation(description, σ.min_vectors))
        end
    end
    return obligations
end

"""
    check_pairing(cert)

Condition (C4): φ(z) ≠ 0.  Returns φ(z), the sum of a φ(σ) over the terms a σ of z; on the
cells outside the support of φ, φ = 0 by `pairing_obligations`.  A failure is recorded with
tag pairing.
"""
function check_pairing(cert::Certificate)
    pairing = QQ(0)
    for (σ_id, a) in cert.z
        # [σ] = 0 (vanishing witness): the term a σ does not change φ(z).
        # Outside the support of φ, φ(σ) = 0 is an obligation (pairing_obligations).
        if cert.cells[σ_id].vanishing_witness === nothing
            pairing += a * get(cert.φ, σ_id, QQ(0))
        end
    end
    if iszero(pairing)
        fail!("pairing", "(C4) fails: phi(z) = 0")
    end
    return pairing
end

# ---- The obligations of (C2) and (C4) -----------------------------------------------------------

"""
    prove_obligations(cert, obligations, tag, already_proved)

Proves the obligations φ(τ) = 0 collected by `check_cocycle` (C2, tag cocycle) or by
`pairing_obligations` (C4, tag pairing): τ is not Γ-equivalent to any σ_i in the support of φ,
by the search of Section 5.5.2.  Each set Min(τ) is searched once; sets in `already_proved` are
not searched again.  Returns `already_proved` together with the sets searched here.
"""
function prove_obligations(cert::Certificate, obligations::Vector{Obligation}, tag,
                           already_proved::Set{Set{Vector{ZZRingElem}}})
    cells_by_invariants = φ_cells_by_invariants(cert)
    searched = copy(already_proved)
    for obligation in obligations
        min_vectors_τ = set_up_to_sign(obligation.min_vectors)
        if min_vectors_τ in searched
            continue
        end
        push!(searched, min_vectors_τ)
        # Only σ_i with the same invariants can be equivalent to τ.
        key = invariants(cert.ring, obligation.min_vectors)
        for σ_id in get(cells_by_invariants, key, String[])
            σ = cert.cells[σ_id]
            found = equivalences(cert.ring, obligation.min_vectors, σ.min_vectors;
                                 first_only=true)
            if !isempty(found)
                fail!(tag, "$(obligation.description) is Gamma-equivalent to the cell $σ_id " *
                           "of supp phi")
            end
        end
    end
    return searched
end
