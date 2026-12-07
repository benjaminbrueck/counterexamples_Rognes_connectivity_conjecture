# star_files.jl -- the files of paper, Section 4.3.7 "Completeness of R": reading star shards
# (FORMAT.md, Section 3), running the check of stars.jl on them, in this process or in child
# processes, and collecting the results.
#
# This file decides no mathematics.  It guarantees:
# - every star of the support of φ is checked exactly once: each shard result lists the stars it
#   checked, and check_stars fails unless every σ in the support of φ is in exactly one result;
# - the bytes checked are the bytes hashed: a shard file is read once, its sha256 is compared
#   with the one in the certificate, and the same bytes are parsed;
# - a child process that fails or writes no valid result is a failure for its shard.
# Every abort while a shard is read is reported as a failure [complete] of that shard
# (check_shard).

# ---- Lines of a star, parsed into records ------------------------------------------------------

"""
A top-dimensional cell P_i = g (cell of the perfect form in entry j of perfect_forms, counted from 0; the paper's
A_{j+1}), given by a line `[i, j, g]` of the set S0 of a star.
"""
struct TopCell
    j::Int                      # index into cert.perfect_forms (the file's j plus 1)
    g::GroupElement
end

"""
A line `[i, FACETS, FACES]` of a star.  The entries stay unparsed here: read_facet_entry and
read_face_entry parse them one at a time, just before each is checked.
"""
struct FacetsAndFacesLine
    facet_entries::Vector{Any}
    face_entries::Vector{Any}
end

"""
An entry `[F, i', g]`: a facet F of P_i that contains σ and the pair (P', g) with P' = P_i'.
"""
struct FacetEntry
    F::Vector{Int}              # sorted positions in Min(P_i) of the minimal vectors of F
    P_neighbour::Int            # index of P' into S0 (the file's i' plus 1)
    g::GroupElement
end

"""
An entry `[τ, ρ, h]`: a (k+1)-face τ of P_i that contains σ and the pair (ρ, h).
"""
struct FaceEntry
    τ::Vector{Int}              # sorted positions in Min(P_i) of the minimal vectors of τ
    ρ_id::String
    h::GroupElement
end

"""
    sorted_positions(positions_json, number_of_positions, what)

A JSON list of distinct 0-based positions below `number_of_positions`, as sorted 1-based
positions.  Aborts (in `read_indices`) if malformed.
"""
function sorted_positions(positions_json, number_of_positions, what)
    positions = read_indices(positions_json, number_of_positions, what)
    return sort(positions)
end

"""
    read_S0_line(stream, i, cert)

Read line i (counted from 0) of the set S0 of a star.  Aborts if it is malformed or if g is not
an element of Γ.
"""
function read_S0_line(stream::IO, i, cert::Certificate)
    line_json = parse_json(readline(stream), "complete")
    number_of_forms = length(cert.perfect_forms)
    is_well_formed = line_json isa Vector && length(line_json) == 3 &&
                     is_json_integer(line_json[1]) && line_json[1] == i &&
                     is_json_integer(line_json[2]) && 0 <= line_json[2] < number_of_forms
    if !is_well_formed
        abort("complete", "cell P_$i of S0: line malformed")
    end
    g = read_group_element(cert.ring, cert.n, line_json[3], "complete", "cell P_$i of S0: g")
    return TopCell(line_json[2] + 1, g)
end

"""
    read_facets_and_faces_line(stream, i)

Read line i (counted from 0) of the second part of a star.  Aborts if it is malformed.
"""
function read_facets_and_faces_line(stream::IO, i)
    line_json = parse_json(readline(stream), "complete")
    is_well_formed = line_json isa Vector && length(line_json) == 3 &&
                     is_json_integer(line_json[1]) && line_json[1] == i &&
                     line_json[2] isa Vector && line_json[3] isa Vector
    if !is_well_formed
        abort("complete", "cell P_$i of S0: line of facets and (k+1)-faces malformed")
    end
    return FacetsAndFacesLine(line_json[2], line_json[3])
end

"""
    read_facet_entry(entry, i, S0_size, number_of_min_vectors_P, cert)

Parse an entry of the facet list of P_i.  Aborts if it is malformed or g is not in Γ.
"""
function read_facet_entry(entry, i, S0_size, number_of_min_vectors_P, cert::Certificate)
    is_well_formed = entry isa Vector && length(entry) == 3 && is_json_integer(entry[2]) &&
                     0 <= entry[2] < S0_size
    if !is_well_formed
        abort("complete", "cell P_$i of S0: facet entry malformed")
    end
    F = sorted_positions(entry[1], number_of_min_vectors_P, "cell P_$i of S0: facet F")
    g = read_group_element(cert.ring, cert.n, entry[3], "complete", "cell P_$i of S0: facet g")
    return FacetEntry(F, entry[2] + 1, g)
end

"""
    read_face_entry(entry, i, number_of_min_vectors_P, cert)

Parse an entry of the (k+1)-face list of P_i.  Aborts if it is malformed, if ρ is not given
(null), or if h is not in Γ.
"""
function read_face_entry(entry, i, number_of_min_vectors_P, cert::Certificate)
    is_well_formed = entry isa Vector && length(entry) == 3 && entry[2] isa String
    if !is_well_formed
        abort("complete", "cell P_$i of S0: (k+1)-face entry malformed or without a pair " *
                           "(rho null)")
    end
    τ = sorted_positions(entry[1], number_of_min_vectors_P, "cell P_$i of S0: (k+1)-face tau")
    h = read_group_element(cert.ring, cert.n, entry[3], "complete",
                           "cell P_$i of S0: (k+1)-face h")
    return FaceEntry(τ, entry[2], h)
end

"Read and discard the next `number_of_lines` lines of a shard."
function skip_lines(stream::IO, number_of_lines)
    for line_number in 1:number_of_lines
        readline(stream)
    end
end

"Record a failure of the star of σ.  Only the first 20 failures of a star are kept."
function record_star_failure!(failures::Vector{String}, σ_id, message)
    if length(failures) < 20
        push!(failures, "[complete] star of $σ_id: $message")
    end
end

# ---- One shard ----------------------------------------------------------------------------------

"""
    check_shard(cert, shard_number)

Check every star in shard `shard_number` (counted from 1) with check_star (stars.jl).  Returns
the shard result, a dictionary with the keys
  "cert_sha256" (of the certificate), "shard" (the shard number counted from 0),
  "stars" (the ids σ of the stars checked), "failures", "R" (the ids of R met as (k+1)-faces),
  "cache" (whether the result may be reused), and, from a child process, "counts".
"""
function check_shard(cert::Certificate, shard_number)
    shard_path, expected_sha256 = cert.shards[shard_number]
    result = Dict{String,Any}("cert_sha256" => cert.sha256, "shard" => shard_number - 1,
                              "stars" => String[], "failures" => String[], "R" => String[])
    full_shard_path = joinpath(cert.dir, shard_path)
    # A missing or changed file may be a temporary problem: such a result is not cached.
    result["cache"] = false
    if !isfile(full_shard_path)
        push!(result["failures"], "[complete] shard $shard_path: file missing")
        return result
    end
    bytes = read(full_shard_path)
    if bytes2hex(sha256(bytes)) != expected_sha256
        message = "[complete] shard $shard_path: sha256 differs from the certificate"
        push!(result["failures"], message)
        return result
    end
    result["cache"] = true
    # From here on, only these bytes are read.
    if endswith(shard_path, ".gz")
        stream = GzipDecompressorStream(IOBuffer(bytes))
    else
        stream = IOBuffer(bytes)
    end
    R_set = Set(cert.R)
    R_met = Set{String}()
    # The id in the header of the star being read (for the report if the shard is malformed).
    σ_id = ""
    try
        format_line = parse_json(readline(stream), "complete")
        if format_line != Dict("format" => "gl-voronoi-stars/pub1")
            abort("complete", "line 1 is not the format tag gl-voronoi-stars/pub1")
        end
        while !eof(stream)
            header = parse_json(readline(stream), "complete")
            require_keys(header, ("sigma", "S0_size"), (), "star header")
            σ_id = header["sigma"]
            S0_size = header["S0_size"]
            is_valid_header = σ_id isa String && haskey(cert.φ, σ_id) &&
                              is_json_integer(S0_size) && S0_size >= 1
            if !is_valid_header
                abort("complete", "star header: sigma not in supp phi or S0_size < 1")
            end
            if σ_id in result["stars"]
                abort("complete", "star of $σ_id twice in the shard")
            end
            push!(result["stars"], σ_id)
            star_failures = check_star(cert, σ_id, S0_size, stream, R_set, R_met)
            append!(result["failures"], star_failures)
            # polymake's objects are released only by a full garbage collection.
            GC.gc()
        end
    catch exception
        # A malformed shard (an abort, or a shard that ends early) is one failure of the shard;
        # the failures already found in the star being read are not reported, and the stars
        # after it are not checked.  Any other exception is an internal error: it is passed on,
        # and a child process then writes no result.
        is_malformed_shard = exception isa Fail || exception isa EOFError
        if !is_malformed_shard
            rethrow()
        end
        if exception isa Fail
            reason = exception.msg
        else
            reason = exception_text(exception, 200)
        end
        push!(result["failures"], "[complete] shard $shard_path (star of '$σ_id'): malformed: " *
                                   reason)
    end
    result["R"] = sort(collect(R_met))
    return result
end

# ---- The work file for child processes ----------------------------------------------------------

"The rows of an integer matrix as lists of integers (for JSON)."
function rows_as_lists(vectors::ZZMatrix)
    return [[BigInt(entry) for entry in row_as_vector(vectors, i)] for i in 1:nrows(vectors)]
end

"""
    write_work(cert, work_dir)

Write the work file for the child processes, which contains only data already verified in
this process.  Returns its path and its sha256.  The work file has one JSON value per line:
  {"format": "gl-voronoi-work/pub1", "n", "d", "chi", "k", "cert_sha256", "dir"};
  ["class", "", vectors] for each perfect form A_j (its minimal vectors, in order);
  ["sigma", id, vectors] for each σ in the support of φ (its minimal vectors);
  ["R", id, vectors] for each ρ in R; ["shard", path, sha256] for each shard.
"""
function write_work(cert::Certificate, work_dir)
    buffer = IOBuffer()
    header = Dict("format" => "gl-voronoi-work/pub1", "n" => cert.n, "d" => cert.ring.d,
                  "chi" => cert.character, "k" => cert.k, "cert_sha256" => cert.sha256,
                  "dir" => cert.dir)
    println(buffer, JSON.json(header))
    for (form, min_vectors) in cert.perfect_forms
        println(buffer, JSON.json(["class", "", rows_as_lists(min_vectors)]))
    end
    for id in sort(collect(keys(cert.φ)))
        println(buffer, JSON.json(["sigma", id, rows_as_lists(cert.cells[id].min_vectors)]))
    end
    for id in cert.R
        println(buffer, JSON.json(["R", id, rows_as_lists(cert.cells[id].min_vectors)]))
    end
    for (shard_path, shard_sha256) in cert.shards
        println(buffer, JSON.json(["shard", shard_path, shard_sha256]))
    end
    bytes = take!(buffer)
    work_sha256 = bytes2hex(sha256(bytes))
    work_path = joinpath(work_dir, "work_$(work_sha256[1:16]).jsonl")
    # Written under a temporary name and then renamed, so the file is either complete or absent.
    if !isfile(work_path)
        write(work_path * ".tmp", bytes)
        mv(work_path * ".tmp", work_path; force=true)
    end
    return work_path, work_sha256
end

"A cell of the work file: its minimal vectors, their q and its dimension; nothing else is used."
function cell_from_work(ring::QuadraticRing, n, id, vectors_json, no_form)
    min_vectors = read_vectors(n, vectors_json, id)
    q_min_vectors = q_vectors(ring, min_vectors)
    dim = rank(q_min_vectors) - 1
    return Cell(id, min_vectors, q_min_vectors, dim, Int[], q_min_vectors, no_form,
                nothing, 0, nothing, true)
end

"""
    read_work(work_path, expected_sha256)

Read a work file written by write_work; abort unless its sha256 is `expected_sha256`.  Returns
a Certificate that holds only what check_shard uses; q and ranks are recomputed here.
"""
function read_work(work_path, expected_sha256)
    bytes = read(work_path)
    if bytes2hex(sha256(bytes)) != expected_sha256
        abort("complete", "work file $work_path changed (sha256)")
    end
    stream = IOBuffer(bytes)
    header = parse_json(readline(stream))
    n = header["n"]
    ring = make_ring(header["d"])
    cells = Dict{String,Cell}()
    φ = Dict{String,QQFieldElem}()
    R_ids = String[]
    perfect_forms = Tuple{Matrix{AbsSimpleNumFieldElem},ZZMatrix}[]
    shards = Tuple{String,String}[]
    no_form = Matrix{AbsSimpleNumFieldElem}(undef, 0, 0)
    for line in eachline(stream)
        kind, name, value = parse_json(line)
        if kind == "class"
            push!(perfect_forms, (no_form, read_vectors(n, value, "class")))
        elseif kind == "sigma"
            cells[name] = cell_from_work(ring, n, name, value, no_form)
            # Only the support of φ is used, not the values.
            φ[name] = QQ(1)
        elseif kind == "R"
            cells[name] = cell_from_work(ring, n, name, value, no_form)
            push!(R_ids, name)
        else
            push!(shards, (name, value))
        end
    end
    return Certificate(n, header["k"], ring, header["chi"], cells, Dict{String,QQFieldElem}(), φ,
                       R_ids, perfect_forms, shards, header["dir"], header["cert_sha256"])
end

# ---- Child processes and their results ----------------------------------------------------------

"The sha256 of the checker's source files and of Manifest.toml (part of the cache key)."
function checker_source_sha256()
    source_texts = [read(joinpath(@__DIR__, f), String) for f in sort(readdir(@__DIR__))]
    manifest = read(joinpath(@__DIR__, "..", "Manifest.toml"), String)
    return bytes2hex(sha256(join(source_texts) * manifest))
end

"The result file of shard `shard_number` in the work directory."
function shard_result_path(work_dir, shard_number, cache_key)
    return joinpath(work_dir, "shard$(shard_number-1)_$(cache_key).json")
end

"""
    valid_child_result(result_path, cert, shard_number)

The result in the file `result_path` if it parses, is for this certificate and shard
`shard_number`, and has the keys of a shard result (check_shard); otherwise nothing.
"""
function valid_child_result(result_path, cert::Certificate, shard_number)
    if !isfile(result_path)
        return nothing
    end
    result = nothing
    try
        result = parse_json(read(result_path, String))
    catch
        return nothing
    end
    if !(result isa Dict)
        return nothing
    end
    is_for_this_shard = get(result, "cert_sha256", "") == cert.sha256 &&
                        get(result, "shard", -1) == shard_number - 1
    if !is_for_this_shard
        return nothing
    end
    has_all_fields = result["stars"] isa Vector && result["failures"] isa Vector &&
                     result["R"] isa Vector && result["counts"] isa Dict &&
                     get(result, "cache", nothing) isa Bool
    if !has_all_fields
        return nothing
    end
    return result
end

"""
    run_child_unless_cached(cert, shard_number, work_dir, work_path, work_sha256, cache_key)

Run a child process that checks shard `shard_number` and writes its result file, unless a valid
result that may be cached is already there.  The exit status is not used: only the result file
counts.
"""
function run_child_unless_cached(cert::Certificate, shard_number, work_dir, work_path,
                                 work_sha256, cache_key)
    result_path = shard_result_path(work_dir, shard_number, cache_key)
    cached = valid_child_result(result_path, cert, shard_number)
    if cached !== nothing && cached["cache"]
        return
    end
    julia = Base.julia_cmd()
    project = Base.active_project()
    program = joinpath(@__DIR__, "VoronoiCert.jl")
    child_arguments = `--shard $work_path $work_sha256 $shard_number $result_path`
    command = `$julia --project=$project $program $child_arguments`
    rm(result_path; force=true)
    open(result_path * ".log", "w") do log_file
        success(pipeline(command; stdout=log_file, stderr=log_file))
    end
end

"""
    shard_results(cert, jobs, work_dir)

One result per shard, in the order of cert.shards: computed in this process if jobs = 0,
otherwise by child processes, at most `jobs` at a time.  A shard without a valid result gets a
result with one failure.
"""
function shard_results(cert::Certificate, jobs, work_dir)
    if jobs == 0
        return [check_shard(cert, shard_number) for shard_number in eachindex(cert.shards)]
    end
    mkpath(work_dir)
    work_path, work_sha256 = write_work(cert, work_dir)
    cache_key = "$(work_sha256[1:16])_$(checker_source_sha256()[1:16])"
    # Largest shard files first.
    shard_file_size(shard_number) = filesize(joinpath(cert.dir, cert.shards[shard_number][1]))
    largest_first = sort(eachindex(cert.shards), by=shard_number -> -shard_file_size(shard_number))
    # asyncmap runs the block for every shard in `largest_first`, at most `jobs` blocks at the
    # same time, and returns when all have finished.
    asyncmap(largest_first; ntasks=jobs) do shard_number
        run_child_unless_cached(cert, shard_number, work_dir, work_path, work_sha256, cache_key)
    end
    results = Dict{String,Any}[]
    for shard_number in eachindex(cert.shards)
        result_path = shard_result_path(work_dir, shard_number, cache_key)
        result = valid_child_result(result_path, cert, shard_number)
        if result === nothing
            message = "[complete] shard $(shard_number-1): child process failed " *
                      "(see shard$(shard_number-1)_$(cache_key).json.log)"
            result = Dict{String,Any}("stars" => String[], "R" => String[], "counts" => Dict(),
                                      "failures" => [message])
        end
        push!(results, result)
    end
    return results
end

"""
    child_main(work_path, work_sha256, shard_number, result_path)

A child process (option --shard): check shard `shard_number` and write the result to
`result_path`.  On an
internal error, or if the work file changed, no result file is written.
"""
function child_main(work_path, work_sha256, shard_number, result_path)
    cert = read_work(work_path, work_sha256)
    # check_shard with polymake's exact backend, as in the parent.
    result = Polymake.prefer(() -> check_shard(cert, shard_number), BACKEND)
    result["counts"] = COUNTS
    # Written under a temporary name and then renamed, so the file is either complete or absent.
    open(result_path * ".tmp", "w") do file
        JSON.json(file, result)
    end
    mv(result_path * ".tmp", result_path; force=true)
end

# ---- All stars ----------------------------------------------------------------------------------

"""
    check_stars(cert, jobs, work_dir)

Paper, Section 4.3.7: perfection of the forms A_j (stars.jl), then the star of every σ in the
support of φ, each checked in exactly one shard.  Failures are recorded with tag complete.
"""
function check_stars(cert::Certificate, jobs, work_dir)
    if isempty(cert.shards)
        fail!("complete", "no star_shards: the completeness of R (C3) cannot be checked")
        return
    end
    check_perfect_forms(cert)
    if !isempty(FAILS)
        return
    end
    shard_of_star = Dict{String,Int}()
    R_met = Set{String}()
    for (shard_number, result) in enumerate(shard_results(cert, jobs, work_dir))
        append!(FAILS, result["failures"])
        union!(R_met, result["R"])
        # The counts of a child process (none if the shard was checked in this process).
        for (key, value) in get(result, "counts", Dict())
            if value isa Integer
                count!(key, value)
            end
        end
        # No star is checked in two different shards.
        for σ_id in result["stars"]
            if !haskey(shard_of_star, σ_id)
                shard_of_star[σ_id] = shard_number
            end
            if shard_of_star[σ_id] != shard_number
                fail!("complete", "star of $σ_id in shards $(shard_of_star[σ_id]-1) and " *
                              "$(shard_number-1)")
            end
        end
    end
    # Every σ in the support of φ has a star.
    without_star = setdiff(keys(cert.φ), keys(shard_of_star))
    if !isempty(without_star)
        first_ids = first(sort(collect(without_star)), 5)
        fail!("complete", "no star for $(length(without_star)) cells of supp phi: $first_ids")
    end
    COUNTS["complete: stars"] = length(shard_of_star)
    COUNTS["complete: cells of R met as (k+1)-faces"] = length(R_met)
end
