# read_certificate.jl -- reading a certificate (format gl-voronoi-cert/pub1, FORMAT.md, Section 2)
# into the typed records Cell and Certificate.
#
# In:  the certificate file (JSON, gzip-compressed if the name ends in .gz).
# Out: a Certificate, or the exception Fail(tag, message) at the first problem; reading stops there.
# Most tests here only validate the form of the input (tag input).  Two kinds decide mathematics:
#   matrices of Γ have determinant ±1 (tag input, `read_group_element`), and the stored vectors,
#   the dimension and the orientation of a cell are as in the paper's step "Cells",
#   Section 4.3.1 (tag cells, marked in `read_cell`).

struct Fail <: Exception
    tag::String
    msg::String
end

abort(tag, msg) = throw(Fail(tag, msg))

# ---- (a) Generic tests of the form of JSON values ------------------------------------------------

# A JSON integer: an integer that is not a boolean (JSON floats are rejected).
is_json_integer(value) = value isa Integer && !(value isa Bool)

# A list of exactly `expected_length` JSON integers.
function is_integer_list(value, expected_length)
    return value isa Vector && length(value) == expected_length &&
           all(is_json_integer(entry) for entry in value)
end

# A rational number in a certificate: a JSON integer, or a string "p" or "p/q" with q > 0.
const RATIONAL_PATTERN = r"\A-?[0-9]+(/0*[1-9][0-9]*)?\z"

function is_json_rational(value)
    if is_json_integer(value)
        return true
    end
    return value isa String && occursin(RATIONAL_PATTERN, value)
end

"""
    rational_from_json(value)

The rational number given by a value with `is_json_rational(value)`.
"""
function rational_from_json(value)
    if is_json_integer(value)
        return QQ(value)
    end
    parts = split(value, '/')
    numerator_part = parse(BigInt, parts[1])
    denominator_part = 1
    if length(parts) == 2
        denominator_part = parse(BigInt, parts[2])
    end
    return QQ(numerator_part, denominator_part)
end

# Whether i is a 0-based index into a list of the given length.
is_index_below(i, list_length) = is_json_integer(i) && 0 <= i < list_length

"""
    read_indices(indices_json, list_length, what)

A non-empty list of distinct 0-based indices into a list of the given length, returned 1-based
in the given order.
"""
function read_indices(indices_json, list_length, what)
    is_valid = indices_json isa Vector && !isempty(indices_json) && allunique(indices_json) &&
               all(is_index_below(i, list_length) for i in indices_json)
    if !is_valid
        abort("input", "$what malformed")
    end
    return [Int(i) + 1 for i in indices_json]
end

"""
    require_keys(object_json, required, optional, what)

Tests that `object_json` is a JSON object with all keys of `required` and no keys outside
`required` and `optional` (both tuples of strings).
"""
function require_keys(object_json, required, optional, what)
    is_valid = object_json isa Dict &&
               all(haskey(object_json, key) for key in required) &&
               all(key in required || key in optional for key in keys(object_json))
    if !is_valid
        optional_text = ""
        if !isempty(optional)
            optional_text = " (optional: $optional)"
        end
        abort("input", "$what: must be an object with keys $required" * optional_text)
    end
end

"""
    read_vectors(n, vectors_json, what)

A non-empty list of vectors in O^n, each stored as 2n integers (arithmetic.jl); returned as an
integer matrix with one vector per row.
"""
function read_vectors(n, vectors_json, what)
    is_valid = vectors_json isa Vector && !isempty(vectors_json) &&
               all(is_integer_list(v, 2n) for v in vectors_json)
    if !is_valid
        abort("input", "$what: must be a non-empty list of vectors of 2n integers")
    end
    return matrix(ZZ, [vectors_json[i][j] for i in 1:length(vectors_json), j in 1:2n])
end

# A pair of rationals (x, y), standing for x + y w in K.
function is_rational_pair(pair_json)
    return pair_json isa Vector && length(pair_json) == 2 &&
           all(is_json_rational(entry) for entry in pair_json)
end

# A list of n pairs of rationals.
function is_row_over_K(row, n)
    return row isa Vector && length(row) == n && all(is_rational_pair(pair) for pair in row)
end

"""
    read_form(ring, n, form_json, what)

A form B, an n x n matrix over K, given as n rows of n pairs of rationals (x, y) for x + y w.
That B is Hermitian and positive definite is tested in cells.jl.
"""
function read_form(ring::QuadraticRing, n, form_json, what)
    is_valid = form_json isa Vector && length(form_json) == n &&
               all(is_row_over_K(row, n) for row in form_json)
    if !is_valid
        abort("input", "$what malformed")
    end
    return [rational_from_json(form_json[i][j][1]) + rational_from_json(form_json[i][j][2]) * ring.w
            for i in 1:n, j in 1:n]
end

# A list of n pairs of integers.
function is_row_over_O(row, n)
    return row isa Vector && length(row) == n && all(is_integer_list(pair, 2) for pair in row)
end

"""
    read_group_element(ring, n, matrix_json, tag, what)

The element g of Γ = GL_n(O) given by n rows of n pairs of integers (x, y) for x + y w.
Fails with `tag` if the value does not have this form or if det g is not ±1.
"""
function read_group_element(ring::QuadraticRing, n, matrix_json, tag, what)
    is_matrix_over_O = matrix_json isa Vector && length(matrix_json) == n &&
                       all(is_row_over_O(row, n) for row in matrix_json)
    if !is_matrix_over_O
        abort(tag, "$what: not an n x n matrix over O")
    end
    entries = [(ZZ(matrix_json[i][j][1]), ZZ(matrix_json[i][j][2])) for i in 1:n, j in 1:n]
    # Mathematics: g lies in Γ iff det g is a unit of O, that is ±1.
    determinant = determinant_over_K(ring, entries)
    if determinant == 1
        return GroupElement(ring, entries, 1)
    end
    if determinant == -1
        return GroupElement(ring, entries, -1)
    end
    abort(tag, "$what: determinant $determinant is not a unit")
end

"""
    decompress_if_gzip(path, bytes)

The bytes of the file at `path`, decompressed if the name ends in .gz.
"""
function decompress_if_gzip(path, bytes)
    if endswith(path, ".gz")
        return transcode(GzipDecompressor, bytes)
    end
    return bytes
end

"""
    exception_text(exception, max_length)

The text of an exception, cut to `max_length` characters and on one line (for a failure message).
"""
function exception_text(exception, max_length)
    text = first(sprint(showerror, exception), max_length)
    return replace(text, "\n" => " ")
end

"""
    parse_json(text, tag="input")

The JSON value in `text`.  A syntax error or a repeated key in an object fails with `tag`.
"""
function parse_json(text, tag="input")
    try
        return JSON.parse(text; duplicate_keys=:error, dicttype=Dict{String,Any})
    catch exception
        abort(tag, "malformed JSON: $(exception_text(exception, 200))")
    end
end

# ---- (b) The records -----------------------------------------------------------------------------

"""
    Cell

A cell σ of the certificate with the data the certificate provides for it (paper,
Section 4.3 "The checker").
"""
struct Cell
    # the id of σ in the certificate
    id::String
    # Min(σ), one vector of each pair ±v, one vector per row
    min_vectors::ZZMatrix
    # the rows q(v), v in min_vectors; they span the real vector space R σ̂
    q_min_vectors::ZZMatrix
    # dim σ = dim R σ̂ - 1, the rank of q_min_vectors minus 1
    dim::Int
    # the orientation (v_0, ..., v_k) of σ, as indices into min_vectors (1-based, in this order)
    orientation::Vector{Int}
    # the rows q(v_0), ..., q(v_k), a basis of R σ̂
    orientation_basis::ZZMatrix
    # a form B with Min(B) = Min(σ), as an n x n matrix over K (verified in cells.jl)
    form::Matrix{AbsSimpleNumFieldElem}
    # optional: an element g of the stabiliser Γ_σ with ε_σ(g) != χ(g), so [σ] = 0
    # (paper, Lemma 3.6); nothing if absent
    vanishing_witness::Union{Nothing,GroupElement}
    # |Γ_σ|, given for the cells in the support of φ; 0 if absent
    stabiliser_order::Int
    # the pairs (τ0 id, g) with g τ0 a facet of σ (paper, Section 4.3.3); nothing if absent
    facet_pairs::Union{Nothing,Vector{Tuple{String,GroupElement}}}
    # whether Min(σ) spans K^n, that is, whether σ is well rounded (paper, Definition 3.2)
    is_well_rounded::Bool
end

"""
    Certificate

The certificate: the cycle z, the map φ, the list R and the cells they refer to (paper,
Sections 3.3 and 4.3), and the data for the completeness of R (Section 4.3.7).
"""
struct Certificate
    # the rank n of Γ = GL_n(O)
    n::Int
    # the dimension k of the cells of z
    k::Int
    # the ring O = O(d)
    ring::QuadraticRing
    # the character χ: "trivial" or "det"
    character::String
    # the cells of the certificate, by id
    cells::Dict{String,Cell}
    # the chain z: cell id => coefficient (nonzero coefficients only)
    z::Dict{String,QQFieldElem}
    # the map φ: id of σ_i => value f_i (nonzero values only: the ids of the support of φ)
    φ::Dict{String,QQFieldElem}
    # the ids of the (k+1)-cells of R
    R::Vector{String}
    # the perfect forms A_1, A_2, ...: (form, its minimal vectors one per row)
    perfect_forms::Vector{Tuple{Matrix{AbsSimpleNumFieldElem},ZZMatrix}}
    # the star shard files: (path relative to dir, sha256 in lower case)
    shards::Vector{Tuple{String,String}}
    # the directory of the certificate file
    dir::String
    # the sha256 of the certificate file as stored
    sha256::String
end

# ---- (c) Reading a cell --------------------------------------------------------------------------

"""
    read_stabiliser_order(cell_json, id)

The value of the optional key stabiliser_order, a positive integer; 0 if the key is absent.
"""
function read_stabiliser_order(cell_json, id)
    if !haskey(cell_json, "stabiliser_order")
        return 0
    end
    order = cell_json["stabiliser_order"]
    if !(is_json_integer(order) && order > 0)
        abort("input", "cell $id: stabiliser_order must be a positive integer")
    end
    return order
end

"""
    read_facet_pairs(ring, n, id, cell_json, cells_json)

The facet pairs (τ0 id, g) of the cell, or nothing if the key facet_pairs is absent or null.
"""
function read_facet_pairs(ring::QuadraticRing, n, id, cell_json, cells_json)
    pairs_json = get(cell_json, "facet_pairs", nothing)
    if pairs_json === nothing
        return nothing
    end
    if !(pairs_json isa Vector)
        abort("input", "cell $id: facet_pairs must be a list")
    end
    facet_pairs = Tuple{String,GroupElement}[]
    for pair_json in pairs_json
        require_keys(pair_json, ("tau0", "g"), (), "cell $id: facet pair")
        τ0_id = pair_json["tau0"]
        if !(τ0_id isa String && haskey(cells_json, τ0_id))
            abort("input", "cell $id: facet pair with a tau0 that is not a cell id")
        end
        g = read_group_element(ring, n, pair_json["g"], "input", "cell $id: facet pair g")
        push!(facet_pairs, (τ0_id, g))
    end
    return facet_pairs
end

"""
    read_cell(ring, n, id, cell_json, cells_json)

The cell with the given id.  Fails (tag input) if the entry does not have the form of
FORMAT.md, Section 2, and (tag cells) if its vectors, dimension or orientation are not as in
the paper.
"""
function read_cell(ring::QuadraticRing, n, id, cell_json, cells_json)
    # Form of the input.
    require_keys(cell_json, ("dim", "min_vectors", "orientation", "form"),
                 ("vanishing_witness", "stabiliser_order", "facet_pairs"), "cell $id")
    min_vectors = read_vectors(n, cell_json["min_vectors"], "cell $id: min_vectors")
    orientation = read_indices(cell_json["orientation"], nrows(min_vectors),
                               "cell $id: orientation")
    vanishing_witness = nothing
    if haskey(cell_json, "vanishing_witness")
        vanishing_witness = read_group_element(ring, n, cell_json["vanishing_witness"], "input",
                                               "cell $id: vanishing_witness")
    end
    stabiliser_order = read_stabiliser_order(cell_json, id)
    facet_pairs = read_facet_pairs(ring, n, id, cell_json, cells_json)
    if !is_json_integer(cell_json["dim"])
        abort("input", "cell $id: dim must be an integer")
    end

    # Mathematics, paper, Section 4.3.1 "Cells" (tag cells).
    # 1. One vector of each pair ±v of Min(σ): nonzero, canonical, not repeated.
    vectors = [row_as_vector(min_vectors, i) for i in 1:nrows(min_vectors)]
    is_canonical = all(!iszero(v) && canonical_up_to_sign(v) == v for v in vectors)
    is_repetition_free = allunique(vectors)
    if !(is_canonical && is_repetition_free)
        abort("cells", "cell $id: min_vectors: a vector is zero, not the canonical one of +-v, " *
                       "or repeated")
    end
    # 2. dim σ = rank of the q(v) - 1 is the claimed dimension, and the orientation
    #    (v_0, ..., v_k) gives a basis q(v_0), ..., q(v_k) of R σ̂ (Section 3.2, "Orientations").
    q_min_vectors = q_vectors(ring, min_vectors)
    dimension = rank(q_min_vectors) - 1
    orientation_basis = q_min_vectors[orientation, :]
    is_claimed_dimension = cell_json["dim"] == dimension
    is_basis = length(orientation) == dimension + 1 && rank(orientation_basis) == dimension + 1
    if !(is_claimed_dimension && is_basis)
        abort("cells", "cell $id: dim is not the rank of the q(v) minus 1, or the orientation " *
                       "is not a basis of their span")
    end

    # Form of the input: the form B (tested in cells.jl).
    form = read_form(ring, n, cell_json["form"], "cell $id: form")
    # Mathematics: σ is well rounded iff Min(σ) spans K^n (paper, Definition 3.2).
    is_well_rounded = spans_K_n(ring, min_vectors)
    return Cell(id, min_vectors, q_min_vectors, dimension, orientation, orientation_basis,
                form, vanishing_witness, stabiliser_order, facet_pairs, is_well_rounded)
end

# ---- (d) Reading the certificate, with the presence rules ----------------------------------------

"""
    read_cell_values(certificate_json, name, cells_json)

The values of z or φ (key `name`): cell id => rational, with the zero values left out.
"""
function read_cell_values(certificate_json, name, cells_json)
    values_json = certificate_json[name]
    is_valid = values_json isa Dict &&
               all(haskey(cells_json, id) && is_json_rational(value) for (id, value) in values_json)
    if !is_valid
        abort("input", "$name: must map cell ids to rationals")
    end
    return Dict(id => rational_from_json(value) for (id, value) in values_json
                if !iszero(rational_from_json(value)))
end

"""
    read_perfect_forms(ring, n, forms_json)

The perfect forms A_1, A_2, ... as pairs (form, minimal vectors as rows).
"""
function read_perfect_forms(ring::QuadraticRing, n, forms_json)
    perfect_forms = Tuple{Matrix{AbsSimpleNumFieldElem},ZZMatrix}[]
    for (i, form_json) in enumerate(forms_json)
        what = "perfect form A_$i (entry $(i-1) of perfect_forms)"
        require_keys(form_json, ("form", "min_vectors"), (), what)
        form = read_form(ring, n, form_json["form"], "$what: form")
        vectors = read_vectors(n, form_json["min_vectors"], "$what: min_vectors")
        push!(perfect_forms, (form, vectors))
    end
    return perfect_forms
end

"""
    read_star_shards(shards_json)

The star shard files as pairs (relative path, sha256 in lower case).
"""
function read_star_shards(shards_json)
    shards = Tuple{String,String}[]
    for shard_json in shards_json
        require_keys(shard_json, ("path", "sha256"), (), "star_shards entry")
        path = shard_json["path"]
        digest = shard_json["sha256"]
        is_relative_path = path isa String && !isempty(path) && !isabspath(path)
        is_digest = digest isa String && occursin(r"\A[0-9a-fA-F]{64}\z", digest)
        if !(is_relative_path && is_digest)
            abort("input", "star_shards: each entry needs a relative path and a sha256 of " *
                           "64 hex digits")
        end
        push!(shards, (path, lowercase(digest)))
    end
    paths = [path for (path, digest) in shards]
    if !allunique(paths)
        abort("input", "star_shards: repeated path")
    end
    return shards
end

"""
    read_certificate(path)

The certificate in the file `path`.  Throws Fail at the first problem (tags input, cells).
"""
function read_certificate(path)
    bytes = read(path)
    # The sha256 of the file as stored, taken before decoding (String(...) may empty `bytes`).
    certificate_sha256 = bytes2hex(sha256(bytes))
    certificate_json = parse_json(String(decompress_if_gzip(path, bytes)))
    require_keys(certificate_json, ("format", "n", "ring", "chi", "k", "cells", "z", "phi", "R"),
                 ("perfect_forms", "star_shards", "producer"), "certificate")
    if certificate_json["format"] != "gl-voronoi-cert/pub1"
        abort("input", "format must be gl-voronoi-cert/pub1")
    end

    # The header: n, k, the ring and the character.
    require_keys(certificate_json["ring"], ("d",), (), "ring")
    n = certificate_json["n"]
    k = certificate_json["k"]
    d = certificate_json["ring"]["d"]
    is_valid_header = is_json_integer(n) && is_json_integer(k) && is_json_integer(d) &&
                      1 <= n <= 8 && k >= 0
    if !is_valid_header
        abort("input", "n (1 <= n <= 8), k >= 0, d must be integers")
    end
    if !haskey(RINGS, d)
        abort("input", "d must be one of $(sort(collect(keys(RINGS))))")
    end
    character = certificate_json["chi"]
    if !(character isa String && character in CHARACTERS)
        abort("input", "chi must be \"trivial\" or \"det\" (units {+-1})")
    end
    ring = make_ring(d)

    # z, φ and R refer to cells by their ids.
    cells_json = certificate_json["cells"]
    if !(cells_json isa Dict)
        abort("input", "cells must be an object")
    end
    z = read_cell_values(certificate_json, "z", cells_json)
    φ = read_cell_values(certificate_json, "phi", cells_json)
    R_ids = certificate_json["R"]
    is_valid_R = R_ids isa Vector && allunique(R_ids) &&
                 all(id isa String && haskey(cells_json, id) for id in R_ids)
    if !is_valid_R
        abort("input", "R: must be a list of distinct cell ids")
    end

    # The cells.
    cells = Dict(id => read_cell(ring, n, id, cell_json, cells_json)
                 for (id, cell_json) in cells_json)

    # Presence rules (FORMAT.md, Section 2); every cell must be referenced.
    referenced_ids = union(keys(z), keys(φ), R_ids)
    R_set = Set(R_ids)
    for σ in values(cells)
        has_stabiliser_order = σ.stabiliser_order > 0
        if has_stabiliser_order != haskey(φ, σ.id)
            abort("input", "cell $(σ.id): stabiliser_order must be given iff the id is in " *
                           "supp phi")
        end
        has_facet_pairs = σ.facet_pairs !== nothing
        is_in_z_or_R = haskey(z, σ.id) || σ.id in R_set
        needs_facet_pairs = is_in_z_or_R && σ.vanishing_witness === nothing
        if has_facet_pairs != needs_facet_pairs
            abort("input", "cell $(σ.id): facet_pairs must be given iff the id is in supp z or " *
                           "R and has no vanishing_witness")
        end
        if has_facet_pairs
            for (τ0_id, g) in σ.facet_pairs
                push!(referenced_ids, τ0_id)
            end
        end
    end
    if length(referenced_ids) != length(cells)
        unreferenced = sort(collect(setdiff(keys(cells), referenced_ids)))
        abort("input", "cells not referenced by z, phi, R or a facet pair: " *
                       "$(first(unreferenced, 5))")
    end

    # The data for the completeness of R (paper, Section 4.3.7): both or neither.
    has_forms = haskey(certificate_json, "perfect_forms")
    has_shards = haskey(certificate_json, "star_shards")
    if has_forms != has_shards
        abort("input", "perfect_forms must be given iff star_shards")
    end
    if has_shards && !(k < n^2 - 1)
        abort("input", "no star_shards in top dimension k = n^2 - 1")
    end
    perfect_forms = Tuple{Matrix{AbsSimpleNumFieldElem},ZZMatrix}[]
    shards = Tuple{String,String}[]
    if has_shards
        forms_json = certificate_json["perfect_forms"]
        shards_json = certificate_json["star_shards"]
        are_lists = forms_json isa Vector && !isempty(forms_json) &&
                    shards_json isa Vector && !isempty(shards_json)
        if !are_lists
            abort("input", "perfect_forms, star_shards: must be non-empty lists")
        end
        perfect_forms = read_perfect_forms(ring, n, forms_json)
        shards = read_star_shards(shards_json)
    end

    return Certificate(n, k, ring, character, cells, z, φ, Vector{String}(R_ids), perfect_forms,
                       shards, dirname(abspath(path)), certificate_sha256)
end
