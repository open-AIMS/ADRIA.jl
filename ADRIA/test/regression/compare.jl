# Compare two result directories written by driver.jl by decoded contents.
#
#   julia --project=<checkout>/ADRIA compare.jl <ref_dir> <cand_dir> [--tol 1e-4]
#       [--driver-variant] [--ignore-factor-prefix cots_]
#
# Exit code 0 = identical (or within --tol for outcomes), 1 = differences, 2 = usage error
# or an environment mismatch that makes an exact comparison meaningless (see META below),
# 3 = compare.jl itself failed (an exception).
# Uses only Zarr, JSON (direct ADRIA dependencies), so any ADRIA project environment works.
#
# Compared, per case directory and per Zarr array: relative path set, dtype, shape, chunks,
# fill_value and every value (NaN-aware exact equality, `isequal`), and attrs against an
# allow-list. `model_spec/model_spec.csv` is compared as text. The geopackage is ignored.
# Arrays are matched by canonical path: the flat COTS logs of stores written before logs
# were grouped by submodel (`logs/cots_pop_log`) match `logs/cots/pop` of the grouped
# layout, and the `logs/<submodel>` groups are left out of the group-set check (their attrs
# and arrays are still compared).
# Ranks, intervention logs (rankings, coral_aquaculture, larval_methods, shading_log) and the inputs table are ALWAYS exact; `--tol`
# only relaxes the other arrays (outcomes, other logs) to a max abs difference.
#
# `--ignore-factor-prefix P` leaves the factors whose name starts with P out of the comparison
# of the `inputs` table (columns) and `model_spec.csv` (rows), on both sides. It is for a
# stage that adds or removes a model's factors (3b-ii: the COTS factors, `cots_`); everything
# else, and the values of the remaining columns, stay exact.
#
# META: `<dir>/META` (key=value lines: julia_version, threads, driver, driver_sha256,
# source, os, arch; keys and values are whitespace-trimmed) next to the case dirs, written
# by driver.jl and run_regression.jl. A different Julia version, thread count or driver, a
# missing META, or one with a missing or empty value fails an exact comparison (exit 2) and
# is a warning under `--tol`. A different os or arch is always refused (exit 2), `--tol` or
# not. `--driver-variant` accepts a different driver in exact mode (a per-stage driver
# variant with the same ensemble). run_regression.jl `ref` applies the same checks (with
# the same trimming) before reusing a cached reference.

# Zarr and JSON come from the active environment, unless the including module (the test
# suite, whose project does not list them) already provides them
isdefined(@__MODULE__, :Zarr) || using Zarr
isdefined(@__MODULE__, :JSON) || using JSON

include(joinpath(@__DIR__, "meta.jl"))

"""
Attr keys ignored entirely (run-specific; `provenance` holds version-specific content).
`*_file` attrs compare by basename.
"""
const IGNORED_ATTRS = Set(["invoke_time", "ADRIA_VERSION", "provenance"])

"""
Always-exact arrays, by store-relative path (rankings, intervention logs, inputs table).
"""
const ALWAYS_EXACT = [
    "inputs", "logs/rankings", "logs/coral_aquaculture", "logs/larval_methods",
    "logs/shading_log"
]

const IGNORED_DIRS = Set(["spatial", "spatial_data"])

"""
Prefix of the factor names left out of the `inputs` and `model_spec.csv` comparison
(`--ignore-factor-prefix`); empty compares every factor.
"""
const IGNORED_FACTOR_PREFIX = Ref("")

"""
    is_ignored(rel::String)

A store-relative path is ignored when any of its components is an ignored dir name (one
rule for arrays and groups).
"""
is_ignored(rel::String) = any(in(IGNORED_DIRS), splitpath(rel))

mutable struct Report
    diffs::Vector{String}
    n_arrays::Int
end

"""
Store-relative paths of the submodel logs that stores written before logs were grouped by
submodel hold flat in the log group, mapped to their path in the grouped layout
(`logs/<submodel>/<log>`). Arrays are matched by these canonical paths, so a store of
either layout compares with one of the other by decoded contents.
"""
const LEGACY_LOG_PATHS = Dict(
    "logs/cots_pop_log" => "logs/cots/pop",
    "logs/cots_condition_log" => "logs/cots/condition"
)

"""
    canonical_path(rel::String)::String

The path array `rel` (store-relative, `/`-separated) is compared under: its grouped-layout
path for a legacy flat submodel log (see `LEGACY_LOG_PATHS`), else `rel` itself.
"""
canonical_path(rel::String)::String = get(LEGACY_LOG_PATHS, rel, rel)

"""
    find_arrays(root::String, clashes::Vector{String}=String[])::Dict{String,String}

The arrays of the store at `root`, as canonical path (see [`canonical_path`](@ref)) =>
store-relative path on disk. When two arrays map to the same canonical path (a store
holding a log both flat and grouped), the first found is kept and a message naming both is
pushed to `clashes`.
"""
function find_arrays(root::String, clashes::Vector{String}=String[])::Dict{String,String}
    found = Dict{String,String}()
    for (dir, dirs, files) in walkdir(root)
        rel = join(splitpath(relpath(dir, root)), "/")
        (".zarray" in files && !is_ignored(rel)) || continue

        canon = canonical_path(rel)
        if haskey(found, canon)
            push!(clashes, "two arrays map to $canon: $(found[canon]) and $rel")
            continue
        end

        found[canon] = rel
    end

    return found
end

"""
    is_submodel_group(rel::String)::Bool

Whether the store-relative group `rel` is the log group of one submodel (`logs/<name>`).
Stores written before logs were grouped do not have these groups, so they are left out of
the group-set comparison; their attrs are compared where both sides have them, and their
arrays are compared as any other.
"""
function is_submodel_group(rel::String)::Bool
    parts = splitpath(rel)
    return length(parts) == 2 && parts[1] == "logs"
end

function normalize_attr(key::String, val)
    endswith(key, "_file") && val isa AbstractString && return basename(val)
    return val
end

function compare_attrs!(rep, id, ref_dir, cand_dir)
    read_attrs(d) =
        isfile(joinpath(d, ".zattrs")) ? JSON.parsefile(joinpath(d, ".zattrs")) : Dict()
    a, b = read_attrs(ref_dir), read_attrs(cand_dir)
    for k in sort!(collect(union(keys(a), keys(b))))
        k in IGNORED_ATTRS && continue
        if !haskey(a, k) || !haskey(b, k)
            push!(rep.diffs, "$id: attr '$k' present in only one side")
        elseif !isequal(normalize_attr(k, a[k]), normalize_attr(k, b[k]))
            push!(rep.diffs, "$id: attr '$k' differs")
        end
    end
end

"""
    without_ignored_columns(a::AbstractMatrix, dir::String)

The `inputs` values `a` of the array at `dir` without the columns of the ignored factors
(see `IGNORED_FACTOR_PREFIX`), named by the `columns` attr of the array.
"""
function without_ignored_columns(a::AbstractMatrix, dir::String)
    cols = JSON.parsefile(joinpath(dir, ".zattrs"))["columns"]
    return a[:, .!startswith.(string.(cols), IGNORED_FACTOR_PREFIX[])]
end

function compare_array!(rep, id, path, ref_dir, cand_dir, tol)
    rep.n_arrays += 1
    ignoring = path == "inputs" && !isempty(IGNORED_FACTOR_PREFIX[])
    ma = JSON.parsefile(joinpath(ref_dir, ".zarray"))
    mb = JSON.parsefile(joinpath(cand_dir, ".zarray"))
    for f in ("dtype", "shape", "chunks", "fill_value", "order")
        (ignoring && f in ("shape", "chunks")) && continue
        isequal(ma[f], mb[f]) ||
            push!(rep.diffs, "$id: $f differs ($(ma[f]) vs $(mb[f]))")
    end
    ignoring || compare_attrs!(rep, id, ref_dir, cand_dir)
    (ignoring || isequal(ma["shape"], mb["shape"])) && isequal(ma["dtype"], mb["dtype"]) ||
        return nothing

    a = Array(zopen(ref_dir))
    b = Array(zopen(cand_dir))
    if path == "inputs" && !isempty(IGNORED_FACTOR_PREFIX[])
        a, b = without_ignored_columns(a, ref_dir), without_ignored_columns(b, cand_dir)
    end
    exact = any(p -> path == p || startswith(path, p * "/"), ALWAYS_EXACT)
    if exact || isnothing(tol) || !(eltype(a) <: AbstractFloat)
        if !isequal(a, b)
            n = count(.!isequal.(a, b))
            push!(rep.diffs, "$id: $n of $(length(a)) values differ")
        end
    else
        nan_a, nan_b = isnan.(a), isnan.(b)
        if nan_a != nan_b
            push!(rep.diffs, "$id: NaN positions differ")
        else
            keep = .!nan_a
            d = maximum(abs.(Float64.(a[keep]) .- Float64.(b[keep])); init=0.0)
            d <= tol || push!(rep.diffs, "$id: max abs diff $d exceeds tol $tol")
        end
    end
    return nothing
end

"""
Lines of model_spec.csv without the `# Generated with ... on <time>` header comment, and
without the rows of the ignored factors (see `IGNORED_FACTOR_PREFIX`; the factor name is
the second field).
"""
function spec_lines(f)
    ignored(l) =
        !isempty(IGNORED_FACTOR_PREFIX[]) &&
        startswith(get(split(l, ','), 2, ""), IGNORED_FACTOR_PREFIX[])
    return filter(l -> !startswith(l, "#") && !ignored(l), readlines(f))
end

function compare_store!(rep, name, ref, cand, tol)
    clash_a, clash_b = String[], String[]
    ra, rb = find_arrays(ref, clash_a), find_arrays(cand, clash_b)
    for (side, clashes) in (("reference", clash_a), ("candidate", clash_b)), c in clashes
        push!(rep.diffs, "$name ($side): $c")
    end

    for p in sort!(collect(setdiff(keys(ra), keys(rb))))
        push!(rep.diffs, "$name/$p: missing in candidate")
    end
    for p in sort!(collect(setdiff(keys(rb), keys(ra))))
        push!(rep.diffs, "$name/$p: extra in candidate")
    end
    for p in sort!(collect(intersect(keys(ra), keys(rb))))
        compare_array!(
            rep, "$name/$p", p, joinpath(ref, ra[p]), joinpath(cand, rb[p]), tol
        )
    end

    # Group-level attrs (store root, logs/, ...)
    groups(root) = sort!(
        [
        relpath(dir, root) for (dir, dirs, files) in walkdir(root) if
        ".zgroup" in files && !is_ignored(relpath(dir, root))
    ]
    )
    ga, gb = groups(ref), groups(cand)
    sa, sb = filter(!is_submodel_group, ga), filter(!is_submodel_group, gb)
    sa == sb || push!(rep.diffs, "$name: group sets differ: $sa vs $sb")
    for g in intersect(ga, gb)
        compare_attrs!(rep, "$name/$g (group)", joinpath(ref, g), joinpath(cand, g))
    end

    ms = joinpath("model_spec", "model_spec.csv")
    fa, fb = joinpath(ref, ms), joinpath(cand, ms)
    if isfile(fa) != isfile(fb)
        push!(rep.diffs, "$name/$ms: present in only one side")
    elseif isfile(fa) && spec_lines(fa) != spec_lines(fb)
        push!(rep.diffs, "$name/$ms: differs")
    end
end

"""
    the_store(case_dir)

The store directory of a case dir: each case dir holds exactly one (named with the invoke
time).
"""
function the_store(case_dir)
    stores = filter(isdir, readdir(case_dir; join=true))
    length(stores) == 1 || error("expected one store in $case_dir, found $(length(stores))")
    return only(stores)
end

"""
    check_meta(ref, cand, tol, driver_variant::Bool)::Bool

Print the run metadata of both sides; return false when the comparison must not go ahead.
"""
function check_meta(ref, cand, tol, driver_variant::Bool)::Bool
    ma, mb = read_meta(ref), read_meta(cand)
    unusable = false
    for (side, m) in (("reference", ma), ("candidate", mb))
        problem = if isnothing(m)
            "no META in the $side (built before META was recorded?)"
        else
            bad = [k for k in META_KEYS if isempty(get(m, k, ""))]
            isempty(bad) ? "" : "META of the $side lacks a value for $(join(bad, ", "))"
        end
        if !isnothing(m)
            println("$side: Julia ", get(m, "julia_version", "?"), ", ",
                get(m, "threads", "?"), " threads, ", get(m, "driver", "?"), " (sha256 ",
                first(get(m, "driver_sha256", "?"), 12), "), ", get(m, "source", "?"))
        end
        isempty(problem) && continue
        unusable = true
        msg = "$problem: Julia version, threads and driver cannot be checked"
        if isnothing(tol)
            println(stderr, "ERROR: $msg, so an exact comparison is not meaningful. ",
                "Rebuild it with run_regression.sh, or pass --tol X.")
        else
            println("WARNING: $msg; comparing under --tol $tol")
        end
    end

    # Empty or missing values never count as a match
    unusable && return !isnothing(tol)

    get_(m, k) = get(m, k, "?")

    # One rule for every environment mismatch: an error in exact mode, a warning under
    # --tol. A driver change is accepted in exact mode only with --driver-variant. A
    # different os or arch is an error even under --tol (`always`).
    function mismatch(msg, fix; allowed=false, always=false)
        if always || (isnothing(tol) && !allowed)
            println(stderr, "ERROR: $msg, so an exact comparison is not meaningful. $fix")
            return false
        end
        println("WARNING: $msg; ",
            isnothing(tol) ? "accepted (--driver-variant)" : "comparing under --tol $tol")
        return true
    end

    ok = true
    if get_(ma, "julia_version") != get_(mb, "julia_version")
        ok &= mismatch(
            "reference built with Julia $(get_(ma, "julia_version")), candidate run " *
            "with Julia $(get_(mb, "julia_version")): results can differ in the last " *
            "digits across Julia versions",
            "Rebuild the reference under the same Julia (run_regression.jl uses the " *
            "Julia that launched it), or pass --tol X to compare across versions."
        )
    end
    if get_(ma, "threads") != get_(mb, "threads")
        ok &= mismatch(
            "thread counts differ ($(get_(ma, "threads")) vs $(get_(mb, "threads")))",
            "Use the same ADRIA_REGRESSION_THREADS for reference and candidate."
        )
    end
    if get_(ma, "driver_sha256") != get_(mb, "driver_sha256")
        ok &= mismatch(
            "drivers differ ($(get_(ma, "driver")) vs $(get_(mb, "driver")), sha256 " *
            "$(first(get_(ma, "driver_sha256"), 12)) vs " *
            "$(first(get_(mb, "driver_sha256"), 12)))",
            "Use the driver the reference was built with, or pass --driver-variant for " *
            "a per-stage driver variant with the same ensemble.";
            allowed=driver_variant
        )
    end
    for k in ("os", "arch")
        get_(ma, k) == get_(mb, k) && continue
        ok &= mismatch(
            "$k differs ($(get_(ma, k)) vs $(get_(mb, k)))",
            "Build the reference on the same OS and architecture as the candidate; " *
            "this is refused under --tol too.";
            always=true
        )
    end
    return ok
end

function main(args)
    tol = nothing
    driver_variant = false
    pos = String[]
    i = 1
    while i <= length(args)
        if args[i] == "--driver-variant"
            driver_variant = true
            i += 1
        elseif args[i] == "--ignore-factor-prefix"
            i < length(args) ||
                (println(stderr, "--ignore-factor-prefix needs a value"); return 2)
            IGNORED_FACTOR_PREFIX[] = args[i + 1]
            i += 2
        elseif args[i] == "--tol"
            i < length(args) || (println(stderr, "--tol needs a value"); return 2)
            tol = tryparse(Float64, args[i + 1])
            isnothing(tol) && (println(stderr, "--tol needs a number"); return 2)
            i += 2
        else
            push!(pos, args[i])
            i += 1
        end
    end

    if length(pos) != 2
        println(
            stderr,
            "usage: compare.jl ref_dir cand_dir [--tol X] [--driver-variant] [--ignore-factor-prefix P]"
        )
        return 2
    end

    ref, cand = pos
    check_meta(ref, cand, tol, driver_variant) || return 2

    rep = Report(String[], 0)
    ca = sort!(filter(d -> isdir(joinpath(ref, d)), readdir(ref)))
    cb = sort!(filter(d -> isdir(joinpath(cand, d)), readdir(cand)))
    ca == cb || push!(rep.diffs, "case sets differ: $ca vs $cb")
    for c in intersect(ca, cb)
        compare_store!(
            rep, c, the_store(joinpath(ref, c)), the_store(joinpath(cand, c)), tol
        )
    end

    mode = isnothing(tol) ? "exact" : "tol=$tol (outcomes only)"
    if isempty(rep.diffs)
        println("PASS ($mode): $(rep.n_arrays) arrays compared")
        return 0
    end
    println("FAIL ($mode): $(length(rep.diffs)) difference(s)")
    foreach(d -> println("  ", d), first(rep.diffs, 50))
    return 1
end

"""
    run_main(args)::Int

`main(args)`, with any exception (unreadable store, unexpected layout, ...) turned into
exit code 3, so that a crash is never mistaken for "differences found" (1) or a refusal (2).
"""
function run_main(args)::Int
    return try
        main(args)
    catch err
        println(stderr, "ERROR: compare.jl failed:")
        showerror(stderr, err, catch_backtrace())
        println(stderr)
        3
    end
end

abspath(PROGRAM_FILE) == (@__FILE__) && exit(run_main(ARGS))
