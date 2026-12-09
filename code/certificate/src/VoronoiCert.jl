# VoronoiCert.jl -- the checker of paper, Section 5.5 "The checker": reads a certificate and
# verifies the hypotheses (C1)-(C4) of Proposition 5.1; the main program and the report.
#
# A PASS means: the certificate satisfies (C1)-(C4), so [z] is a nonzero class in H_k(V^χ)
#   (Proposition 5.1).  By the isomorphism of Section 4.2, this gives a nonzero class in
#   Steinberg homology.
# Usage: julia --project=<package dir> src/VoronoiCert.jl CERT.json[.gz] [options]
#   (options: README.md, Section 3).  Exit codes: 0 PASS, 2 PASS (partial: (C3) not checked),
#   1 FAIL, 3 malformed command line.
module VoronoiCert
using Nemo, Hecke, Polymake, JSON, CodecZlib, SHA

# The failures and the counts of one run of `check`.
const FAILS = String[]
const COUNTS = Dict{String,Any}()

"Record a failure with its tag."
function fail!(tag, msg)
    push!(FAILS, "[$tag] $msg")
    return nothing
end

"Add `amount` to the count `key`."
function count!(key, amount=1)
    COUNTS[key] = get(COUNTS, key, 0) + amount
    return nothing
end

include("arithmetic.jl")
include("read_certificate.jl")
include("external.jl")
include("boundaries.jl")
include("equivalence.jl")
include("conditions.jl")
include("cells.jl")
include("star_files.jl")
include("stars.jl")

# What a PASS relies on without checking it (printed in the report).
const TRUST = [
    "inputs: the Voronoi decomposition (cells = faces of perfect cones; a well-rounded set " *
    "Min(B), B positive definite, is the set of minimal vectors of a cell, by Koecher, " *
    "Math. Ann. 141 (1960), Satz 1), the separation lemma for perfect cones and the star lemma " *
    "derived from it (Corollary 3.9, step complete), the boundary sign rule; H_k(V^chi) = " *
    "H_{k-n+1}(GL_n(O); St_n(O) (x) Q_chi) (Voronoi homology = Steinberg homology)",
    "completeness of polymake's facet lists (steps boundaries and complete: facets containing " *
    "sigma)",
    "completeness of Hecke's short_vectors (steps cells and complete: perfect forms)",
    "correctness of FLINT/Nemo, AbstractAlgebra, JSON.jl, CodecZlib, SHA and of this checker"]

# The steps of the checker in the order in which they run (paper, Section 5.5); they are also
# the tags of the failures, together with "input" and "boundaries".
const STEPS = ["input", "cells", "cycle", "phi", "cocycle", "pairing", "complete"]

"""
    record_exception!(exception, step)

Record an exception raised inside a step as a failure: a Fail with its own tag and message,
any other exception as an internal error with the tag of the step.
"""
function record_exception!(exception, step)
    if exception isa Fail
        fail!(exception.tag, exception.msg)
    else
        fail!(step, "internal error: $(exception_text(exception, 300))")
    end
end

"""
    run_check!(times, step, check)

Run `check()`, a check of the step `step`, if no failure has been recorded so far, and add its
wall time to times[step].  An exception is recorded as a failure (record_exception!).
Returns the value of `check()`, or nothing if it did not run or raised an exception.
"""
function run_check!(times, step, check)
    if !isempty(FAILS)
        return nothing
    end
    start = time()
    value = nothing
    try
        value = check()
    catch exception
        record_exception!(exception, step)
    end
    times[step] = get(times, step, 0.0) + (time() - start)
    return value
end

"""
    parse_expect(text)

The target (n, d, chi, k) given by a string "n,d,chi,k", for example "4,-7,det,5"; throws an
ArgumentError if the string is malformed.
"""
function parse_expect(text)
    m = match(r"\A(\d+),(-?\d+),(det|trivial),(\d+)\z", text)
    n, d, k = m === nothing ? (nothing, nothing, nothing) :
              (tryparse(Int, m[1]), tryparse(Int, m[2]), tryparse(Int, m[4]))
    if n === nothing || d === nothing || k === nothing || n < 1
        throw(ArgumentError("malformed expected target \"$text\": need n,d,chi,k with " *
                            "integers n >= 1, d, k >= 0 and chi = det or trivial, " *
                            "for example 4,-7,det,5"))
    end
    return (n=n, d=d, chi=String(m[3]), k=k)
end

"""
    check_expected(cert, expect)

Fail with the tag input if the certificate is not for the target `expect` (from parse_expect).
"""
function check_expected(cert, expect)
    found = (n=cert.n, d=cert.ring.d, chi=cert.character, k=cert.k)
    if found != expect
        fail!("input", "certificate is not for the expected target: expected " *
                       "(n,d,chi,k)=($(expect.n),$(expect.d),$(expect.chi),$(expect.k)), found " *
                       "($(found.n),$(found.d),$(found.chi),$(found.k))")
    end
    return nothing
end

"""
    run_steps(path, stars, jobs, work, expect)

Read the certificate and run the checks of paper, Section 5.5, in its order, with the stars
last (expensive).  A check runs only if no failure has been recorded before it.  If `expect` is
not nothing, the certificate is compared with it right after reading, so that a certificate for
another target fails before any other check.  Returns
(cert, φ(z), wall time of each step in seconds); cert and φ(z) are nothing if not computed.
"""
function run_steps(path, stars, jobs, work, expect)
    times = Dict{String,Float64}()
    nothing_proved = Set{Set{Vector{ZZRingElem}}}()
    # Reading the certificate (read_certificate.jl); the tests of Section 5.5.1 on the stored
    # vectors, the dimension and the orientation of a cell are made here.
    cert = run_check!(times, "input", () -> read_certificate(path))
    if cert !== nothing && expect !== nothing
        check_expected(cert, expect)
    end
    # Section 5.5.1 "Cells": every cell has a form B with Min(B) = Min(σ) (cells.jl).
    run_check!(times, "cells", () -> check_cells(cert))
    # Section 5.5.4 "The cycle condition (C1)" (conditions.jl).
    run_check!(times, "cycle", () -> check_vanishing_witnesses(cert))
    run_check!(times, "cycle", () -> check_cycle(cert))
    # Section 5.5.5 "The map φ".
    run_check!(times, "phi", () -> check_φ_cells(cert))
    run_check!(times, "phi", () -> check_stabilisers_of_φ_cells(cert))
    run_check!(times, "phi", () -> check_φ_cells_inequivalent(cert))
    # Section 5.5.6 "The cocycle condition (C2)", then the values φ(τ) = 0 it used.
    obligations_of_C2 = run_check!(times, "cocycle", () -> check_cocycle(cert))
    proved = run_check!(times, "cocycle",
                        () -> prove_obligations(cert, obligations_of_C2, "cocycle",
                                                nothing_proved))
    # Section 5.5.8 "The pairing (C4)": first the values φ(σ) = 0 it uses, then φ(z) != 0.
    obligations_of_C4 = run_check!(times, "pairing", () -> pairing_obligations(cert))
    run_check!(times, "pairing",
               () -> prove_obligations(cert, obligations_of_C4, "pairing", proved))
    pairing = run_check!(times, "pairing", () -> check_pairing(cert))
    # Section 5.5.7 "Completeness of R", (C3) (stars.jl, star_files.jl).  There are no
    # (k+1)-cells in the top dimension k = n^2 - 1.
    has_cells_above = cert !== nothing && cert.k < cert.n^2 - 1
    if stars && has_cells_above
        run_check!(times, "complete", () -> check_stars(cert, jobs, work))
    end
    return cert, pairing, times
end

"""
    check(path; stars=true, jobs=0, work=path * ".work", summary=nothing, expect=nothing,
          io=stdout)

Check the certificate in the file `path`, print the report to `io` and, if `summary` is a
path, write it there as JSON.  If `expect` is a string "n,d,chi,k", the verdict is FAIL unless
the certificate has these n, d, chi, k.  Returns the exit code: 0 PASS, 2 PASS (partial),
1 FAIL.  A malformed `expect` throws an ArgumentError before anything is checked.
"""
function check(path; stars=true, jobs=0, work=path * ".work", summary=nothing, expect=nothing,
               io=stdout)
    expected = expect === nothing ? nothing : parse_expect(expect)
    empty!(FAILS)
    empty!(COUNTS)
    # All cones are computed with polymake's exact backend (external.jl).
    cert, pairing, times = Polymake.prefer(() -> run_steps(path, stars, jobs, work, expected), BACKEND)

    # The verdict.
    partial = !stars && cert !== nothing && cert.k < cert.n^2 - 1
    if !isempty(FAILS)
        verdict = "FAIL"
        exit_code = 1
    elseif partial
        verdict = "PASS (partial: step complete not run, completeness of R (C3) trusted)"
        exit_code = 2
    else
        verdict = "PASS"
        exit_code = 0
    end
    trust = TRUST
    if partial
        trust = vcat(TRUST, "completeness of the list R, (C3) (step complete not run)")
    end
    if jobs >= 1
        trust = vcat(trust, "the contents of the work directory: results of child processes " *
                            "found there for the same certificate and checker are reused")
    end

    # The report.
    polymake_version = strip(Polymake.shell_execute("print \$Polymake::Version;").stdout)
    println(io, verdict)
    for message in FAILS[1:min(end, 30)]
        println(io, "  ", message)
    end
    if length(FAILS) > 30
        println(io, "  ... $(length(FAILS)) failures in total")
    end
    if cert !== nothing
        println(io, "  n=$(cert.n) d=$(cert.ring.d) chi=$(cert.character) k=$(cert.k): " *
                    "$(length(cert.cells)) cells, |supp z|=$(length(cert.z)), " *
                    "|supp phi|=$(length(cert.φ)), |R|=$(length(cert.R)), phi(z)=$pairing")
    end
    counts_text = ["$key: $value" for (key, value) in sort(collect(COUNTS), by=first)]
    println(io, "  counts: ", join(counts_text, "; "))
    println(io, "  trusted: ", join(trust, "; "))
    # The wall time of each step that ran, rounded to 0.1 s, in the order of the steps.
    rounded_times = Dict(step => round(seconds, digits=1) for (step, seconds) in times)
    times_text = ["$step $(rounded_times[step])" for step in STEPS if haskey(times, step)]
    println(io, "  versions: Julia $VERSION, Hecke $(pkgversion(Hecke)), " *
                "polymake $polymake_version ($BACKEND); wall time (s): ", join(times_text, ", "))
    if summary !== nothing
        # The target actually checked, and the input read: the sha256 of the certificate file and
        # the digests of the star files that the certificate declares (read, and compared with
        # the files, only if step complete ran).
        found = cert === nothing ? nothing : (n=cert.n, d=cert.ring.d, chi=cert.character, k=cert.k)
        report = Dict("verdict" => verdict, "failures" => FAILS, "counts" => COUNTS,
                      "n" => found === nothing ? nothing : found.n,
                      "d" => found === nothing ? nothing : found.d,
                      "chi" => found === nothing ? nothing : found.chi,
                      "k" => found === nothing ? nothing : found.k,
                      "expect" => expected === nothing ? nothing :
                                  "$(expected.n),$(expected.d),$(expected.chi),$(expected.k)",
                      "certificate" => path,
                      "sha256" => cert !== nothing ? cert.sha256 :
                                  isfile(path) ? bytes2hex(sha256(read(path))) : nothing,
                      "star_shards" => cert === nothing ? [] :
                                       [Dict("path" => shard_path, "sha256" => shard_sha256)
                                        for (shard_path, shard_sha256) in cert.shards],
                      "star_shards_checked" => haskey(times, "complete"),
                      "phi(z)" => string(pairing), "trusted" => trust,
                      "wall_time_s" => rounded_times, "polymake" => "$polymake_version $BACKEND")
        open(summary, "w") do file
            JSON.json(file, report; pretty=true)
        end
    end
    return exit_code
end

"""
    parse_command_line(args)

The command line of a check as (path, options): `args` has exactly one certificate path and
each of `--jobs J`, `--work DIR`, `--summary OUT`, `--expect n,d,chi,k` (with a value) and
`--no-stars` at most once; options are returned as a Dict with the value as a string (flag:
"").  Throws an ArgumentError for anything else (no path or a second path, unknown or repeated
option, missing or empty value, a value of `--jobs` that is not a decimal integer >= 0, a value
of `--expect` that is not a target).
"""
function parse_command_line(args)
    with_value = ("--jobs", "--work", "--summary", "--expect")
    paths = String[]
    options = Dict{String,String}()
    i = 1
    while i <= length(args)
        arg = args[i]
        if arg == "--no-stars" || arg in with_value
            if haskey(options, arg)
                throw(ArgumentError("option $arg given twice"))
            end
            if arg == "--no-stars"
                options[arg] = ""
            elseif i == length(args) || startswith(args[i+1], "--")
                throw(ArgumentError("option $arg needs a value"))
            elseif isempty(args[i+1])
                throw(ArgumentError("option $arg needs a non-empty value"))
            else
                options[arg] = args[i+1]
                i += 1
            end
        elseif startswith(arg, "--")
            throw(ArgumentError("unknown option $arg"))
        else
            push!(paths, arg)
        end
        i += 1
    end
    if length(paths) != 1
        throw(ArgumentError("need exactly one certificate path, got $(length(paths))"))
    end
    jobs_text = get(options, "--jobs", "0")
    if !occursin(r"\A[0-9]+\z", jobs_text) || tryparse(Int, jobs_text) === nothing
        throw(ArgumentError("--jobs needs a decimal integer >= 0"))
    end
    if haskey(options, "--expect")
        parse_expect(options["--expect"])
    end
    return paths[1], options
end

"""
    parse_shard_command_line(args)

The command line of a child process (run_child_unless_cached, star_files.jl):
`--shard WORK_PATH WORK_SHA256 SHARD_NUMBER RESULT_PATH`, exactly these five arguments, with
non-empty paths, a sha256 of 64 lowercase hexadecimal digits and a shard number of decimal
digits, >= 1.  Returns (work_path, work_sha256, shard_number, result_path); throws an
ArgumentError for anything else.
"""
function parse_shard_command_line(args)
    is_well_formed = length(args) == 5 && args[1] == "--shard" && !isempty(args[2]) &&
                     occursin(r"\A[0-9a-f]{64}\z", args[3]) && occursin(r"\A[0-9]+\z", args[4]) &&
                     !isempty(args[5])
    shard_number = is_well_formed ? tryparse(Int, args[4]) : nothing
    if shard_number === nothing || shard_number < 1
        throw(ArgumentError("malformed child process command line: need --shard WORK_PATH " *
                            "WORK_SHA256 SHARD_NUMBER RESULT_PATH"))
    end
    return args[2], args[3], shard_number, args[5]
end

"""
    parse_or_exit(parse, args)

`parse(args)`; if it throws an ArgumentError, print its message and exit with code 3.
"""
function parse_or_exit(parse, args)
    try
        return parse(args)
    catch exception
        exception isa ArgumentError || rethrow()
        println(stderr, "error: ", exception.msg)
        exit(3)
    end
end

"""
The command line: a check, or a child process for one star shard (option --shard).  A command
line that parse_command_line or parse_shard_command_line rejects exits with code 3 before
anything is checked.
"""
function main(args=ARGS)
    if !isempty(args) && args[1] == "--shard"
        return child_main(parse_or_exit(parse_shard_command_line, args)...)
    end
    path, options = parse_or_exit(parse_command_line, args)
    code = check(path; stars=!haskey(options, "--no-stars"),
                 jobs=parse(Int, get(options, "--jobs", "0")),
                 work=get(options, "--work", path * ".work"),
                 summary=get(options, "--summary", nothing),
                 expect=get(options, "--expect", nothing))
    exit(code)
end

end # module

abspath(PROGRAM_FILE) == (@__FILE__) && VoronoiCert.main()
