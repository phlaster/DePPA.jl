module Alignments

using ..Utils

using ..Oligos
import ..Utils: _progress_bar, _progress_next!, _read_fasta_file
using Random

export AbstractMSA, MSA, MSAView
export nseqs, width, height, getsequence, get_base_count, get_base_var
export msadepth, msadet, root, bval
export consensus_major, consensus_degen, dry_msa, nucleotide_diversity
export setMSAShowStyle!, setMSAconsensusShowType!

const _IUPAC_MASK_TO_CHAR = let
    table = Vector{Char}(undef, 15)
    for (bases, code) in IUPAC_V2B
        mask = 0
        for (idx, base) in enumerate(NON_DEGEN_BASES)
            base in bases && (mask |= 1 << (idx - 1))
        end
        table[mask] = code
    end
    Tuple(table)
end

function _bootstrap_base_counts(
    seqs::Vector{<:AbstractString},
    bootstrap::Int;
    progress_label::String,
    barlen::Int,
    rng = nothing,
)
    n = length(seqs)
    L = length(first(seqs))
    all(length(s) == L for s in seqs) ||
        throw(ArgumentError("All sequences must have the same length"))

    mean_counts = zeros(4, L)
    var_counts = zeros(4, L)

    if bootstrap > 1
        prog = _progress_bar(bootstrap; desc=progress_label, barlen=barlen)
        for b in 1:bootstrap
            boot_rows = isnothing(rng) ? rand(1:n, n) : rand(rng, 1:n, n)

            Threads.@threads :static for j in 1:L
                ca = cc = cg = ct = 0.0
                @inbounds for idx in boot_rows
                    base = uppercase(seqs[idx][j])
                    probs = get(IUPAC_PROBS, base, (0.0, 0.0, 0.0, 0.0))
                    ca += probs[1]
                    cc += probs[2]
                    cg += probs[3]
                    ct += probs[4]
                end
                fa = ca / n
                fc = cc / n
                fg = cg / n
                ft = ct / n

                da = fa - mean_counts[1, j]
                mean_counts[1, j] += da / b
                var_counts[1, j] += da * (fa - mean_counts[1, j])
                dc = fc - mean_counts[2, j]
                mean_counts[2, j] += dc / b
                var_counts[2, j] += dc * (fc - mean_counts[2, j])
                dg = fg - mean_counts[3, j]
                mean_counts[3, j] += dg / b
                var_counts[3, j] += dg * (fg - mean_counts[3, j])
                dt = ft - mean_counts[4, j]
                mean_counts[4, j] += dt / b
                var_counts[4, j] += dt * (ft - mean_counts[4, j])
            end
            _progress_next!(prog)
        end
        var_counts ./= (bootstrap - 1)
    else
        Threads.@threads :static for j in 1:L
            ca = cc = cg = ct = 0.0
            @inbounds for s in seqs
                base = uppercase(s[j])
                probs = get(IUPAC_PROBS, base, (0.0, 0.0, 0.0, 0.0))
                ca += probs[1]
                cc += probs[2]
                cg += probs[3]
                ct += probs[4]
            end
            mean_counts[1, j] = ca / n
            mean_counts[2, j] = cc / n
            mean_counts[3, j] = cg / n
            mean_counts[4, j] = ct / n
        end
    end
    return mean_counts, var_counts
end

"""
    AbstractMSA

Abstract supertype for Multiple Sequence Alignments.
"""
abstract type AbstractMSA end

"""
    MSA <: AbstractMSA

A concrete Multiple Sequence Alignment type. Stores sequences, precomputed base
frequencies/variances, bootstrap count, and the seed used for bootstrap resampling.

The precomputed `base_count` and `base_var` matrices are cached once at
construction, from the sequences, and are never recomputed or invalidated.
[`get_base_count`](@ref) and [`get_base_var`](@ref) expose those caches
zero-copy (see their docstrings for the ownership/mutability contract):
mutating a returned array or view mutates the cache in place, desynchronizing
it from `seqs`, and no later call detects or repairs that. Use `copy(...)`
when an independent result is needed. Internal algorithms treat the caches
as read-only.
"""
struct MSA <: AbstractMSA
    seqs::Vector{GappedOligo}
    base_count::Matrix{Float64}
    base_var::Matrix{Float64}
    bootstrap::Int
    seed::Union{Nothing,Int}

    function MSA(seqs::Vector{<:AbstractString}; bootstrap::Int = 0, seed = nothing)
        bootstrap >= 0 || throw(ArgumentError("bootstrap must be non-negative"))
        seed_value = isnothing(seed) ? nothing : Int(seed)

        isempty(seqs) &&
            return new(GappedOligo[], zeros(4, 0), zeros(4, 0), bootstrap, seed_value)

        rng = isnothing(seed_value) ? nothing : MersenneTwister(seed_value)
        base_count, base_var = _bootstrap_base_counts(
            seqs,
            bootstrap;
            progress_label = rpad("Bootstrap, $bootstrap it.", 25),
            barlen = 10,
            rng = rng,
        )
        gapped_seqs = GappedOligo.(seqs)
        return new(gapped_seqs, base_count, base_var, bootstrap, seed_value)
    end
end

"""
    MSAView <: AbstractMSA

A lightweight view into an [`MSA`](@ref), representing a submatrix of rows and columns.
Row ranges and column ranges are validated against the parent dimensions on construction.

An `MSAView` owns no base-count/variance cache of its own: [`get_base_count`](@ref)
and [`get_base_var`](@ref) on a full-height view return views into the root
`MSA`'s cached matrices, offset by the view's columns. Mutating such a view
therefore mutates the root `MSA`'s cache (and is visible through the root and
every other view sharing that column). Materializing with `MSA(msav)` recomputes
fresh caches from the selected sequences instead. See [`get_base_count`](@ref)
for the full mutability/view contract.
"""
struct MSAView{P<:AbstractMSA} <: AbstractMSA
    parent::P
    rows::UnitRange{Int}
    cols::UnitRange{Int}

    function MSAView(parent::P, rows::UnitRange{Int}, cols::UnitRange{Int}) where {P<:AbstractMSA}
        (_valid_msa_range(rows, nseqs(parent)) && _valid_msa_range(cols, length(parent))) ||
            throw(BoundsError(parent, (rows, cols)))
        return new{P}(parent, rows, cols)
    end
end

_returnrows(m::AbstractMSA) = m
_returnrows(m::MSAView) = MSAView(m.parent, 1:height(m.parent), m.cols)

"""
    root(msa::AbstractMSA) -> MSA

Return the underlying root `MSA` object, resolving any `MSAView` layers.

See also [`bval`](@ref), [`MSAView`](@ref).
"""
root(msa::MSA) = msa
root(msav::MSAView) = root(msav.parent)

"""
    bval(msa::AbstractMSA) -> Int

Return the number of bootstrap iterations used to compute base frequencies.

See also [`root`](@ref), [`MSA`](@ref).
"""
bval(msa::MSA) = msa.bootstrap
bval(msav::MSAView) = root(msav).bootstrap

function _align!(args...; kwargs...)
    # This is overloaded in ext/MAFFTExt.jl to load MAFFT_jll artifact dynamically
    error(
        "Alignment requires MAFFT_jll artifact to be loaded.\n" *
            "In order to align your FASTAs, please `]add MAFFT_jll` to your project\n" *
            "and load it with `using MAFFT_jll` before calling MSA with `mafft=true`.",
    )
end

"""
    MSA(predicate::Function, fasta::AbstractString; mafft::Bool=false, bootstrap::Int=0, seed=nothing)

Construct an MSA from a FASTA file. Reading FASTA files requires the optional
`FastaIO` package to be loaded (`using FastaIO`); construction from strings or
oligomers does not.

# Arguments
- `predicate::Function`: A `::Bool`-output filtering function that is applied to sequence descriptions.
- `fasta::AbstractString`: Path to the FASTA file.
- `mafft::Bool=false`: If `true`, align the sequences using MAFFT (requires `MAFFT_jll` package to be loaded).
- `bootstrap::Int=0`: Number of bootstrap iterations for base frequencies.
- `seed=nothing`: Random seed for reproducibility.
"""
function MSA(
    predicate::Function,
    fasta::AbstractString;
    mafft::Bool = false,
    bootstrap::Int = 0,
    seed = nothing,
)
    fasta_content = Tuple{String, String}[]
    counter = 0
    for (desc, seq) in _read_fasta_file(fasta)
        predicate(desc) ? (counter += 1) : continue
        desc_final = isempty(desc) ? "seq$counter" : desc
        push!(fasta_content, (desc_final, seq))
    end

    allowed_chars = mafft ? (NON_DEGEN_BASES..., 'N') : (NON_DEGEN_BASES..., '-', 'N')
    for (desc, seq) in fasta_content
        upper_seq = uppercase(seq)
        if !all(in(allowed_chars), upper_seq)
            invalid_chars = setdiff(unique(upper_seq), collect(allowed_chars))
            throw(ArgumentError(
                "Sequence '$desc' contains invalid characters: $(join(invalid_chars, ", ")).\\n" *
                    "Only $(join(collect(allowed_chars), ", ")) allowed when `mafft=$mafft`",
            ))
        end
    end

    mafft && _align!(fasta_content)

    gapped_oligos = [GappedOligo(seq, desc) for (desc, seq) in fasta_content]
    return MSA(gapped_oligos; bootstrap = bootstrap, seed = seed)
end

"""
    MSA(fasta::AbstractString; kwargs...)

Construct an `MSA` from a FASTA file, including all sequences. Requires the
optional `FastaIO` package to be loaded (`using FastaIO`); construction from
strings or oligomers does not.

# Arguments
- `fasta::AbstractString`: Path to the FASTA file.
- `kwargs...`: Keyword arguments passed to the underlying prredicate-based method.

# Returns
- `MSA`: A new `MSA` object containing all sequences from the file.
"""
MSA(fasta::AbstractString; kwargs...) = MSA(x -> true, fasta; kwargs...)

"""
    MSA(msav::MSAView; bootstrap::Int=0, seed=nothing)

Construct a new concrete `MSA` by materializing the `MSAView` into a standalone alignment.

# Arguments
- `msav::MSAView`: The MSA view to materialize.
- `bootstrap::Int=0`: Number of bootstrap iterations for computing base frequencies.
- `seed=nothing`: Random seed for reproducibility during bootstrap resampling.

# Returns
- `MSA`: A new, independent `MSA` object containing the sliced sequences.

See also [`MSAView`](@ref).
"""
function MSA(msav::MSAView; bootstrap::Int = 0, seed = nothing)
    seqs = [getsequence(msav, i) for i in 1:nseqs(msav)]
    effective_seed = isnothing(seed) ? root(msav).seed : seed
    return MSA(seqs; bootstrap = bootstrap, seed = effective_seed)
end

"""
    getindex(msa::AbstractMSA, rows, cols)

Get a submatrix or element from an MSA using multi-dimensional indexing.

Supports:
- `msa[row, col]`: single element
- `msa[row_range, col_range]`: submatrix view
- `msa[row, :]`: entire row
- `msa[:, col_range]`: entire column range
"""
_valid_msa_range(r::UnitRange{Int}, n::Int) =
    isempty(r) ? (first(r) == last(r) + 1 && 1 <= first(r) <= n + 1) :
    (1 <= first(r) <= last(r) <= n)

function Base.getindex(msa::AbstractMSA, rows::UnitRange{Int}, cols::UnitRange{Int})
    @boundscheck checkbounds(msa, rows, cols)
    root_msa = root(msa)
    abs_rows = isa(msa, MSA) ?
        rows :
        (first(msa.rows) + first(rows) - 1):(first(msa.rows) + last(rows) - 1)
    abs_cols = isa(msa, MSA) ?
        cols :
        (first(msa.cols) + first(cols) - 1):(first(msa.cols) + last(cols) - 1)
    return MSAView(root_msa, abs_rows, abs_cols)
end
Base.getindex(msa::AbstractMSA, row::Int, col::Int) = getsequence(msa, row, col)
Base.getindex(msa::AbstractMSA, row::Int, cols::UnitRange{Int}) = msa[row:row, cols]
Base.getindex(msa::AbstractMSA, row::Int, ::Colon) = getsequence(msa, row)
Base.getindex(msa::AbstractMSA, rows::UnitRange{Int}, col::Int) = msa[rows, col:col]
Base.getindex(msa::AbstractMSA, ::Colon, col::Int) = msa[:, col:col]
Base.getindex(msa::AbstractMSA, ::Colon, cols::UnitRange{Int}) = msa[1:nseqs(msa), cols]
Base.getindex(msa::AbstractMSA, rows::UnitRange{Int}, ::Colon) = msa[rows, 1:length(msa)]
Base.getindex(msa::AbstractMSA, ::Colon, ::Colon) = msa[1:nseqs(msa), 1:length(msa)]

function Base.checkbounds(msa::AbstractMSA, rows::Colon, cols::UnitRange{<:Integer})
    if !(isempty(cols) ? (first(cols) == last(cols) + 1 && 1 <= first(cols) <= length(msa) + 1) :
         (1 <= first(cols) <= last(cols) <= length(msa)))
        throw(BoundsError(msa, (:, cols)))
    end
end
function Base.checkbounds(msa::AbstractMSA, rows::UnitRange{<:Integer}, cols::Colon)
    if !(isempty(rows) ? (first(rows) == last(rows) + 1 && 1 <= first(rows) <= nseqs(msa) + 1) :
         (1 <= first(rows) <= last(rows) <= nseqs(msa)))
        throw(BoundsError(msa, (rows, :)))
    end
end
function Base.checkbounds(
    msa::AbstractMSA,
    rows::UnitRange{<:Integer},
    cols::UnitRange{<:Integer},
)
    if !(isempty(rows) ? (first(rows) == last(rows) + 1 && 1 <= first(rows) <= nseqs(msa) + 1) :
         (1 <= first(rows) <= last(rows) <= nseqs(msa)))
        throw(BoundsError(msa, (rows, cols)))
    end
    if !(isempty(cols) ? (first(cols) == last(cols) + 1 && 1 <= first(cols) <= length(msa) + 1) :
         (1 <= first(cols) <= last(cols) <= length(msa)))
        throw(BoundsError(msa, (rows, cols)))
    end
end
function Base.checkbounds(::AbstractMSA, ::Colon, ::Colon) end

"""
    nseqs(msa::AbstractMSA) -> Int

Return the number of sequences (rows) in the alignment.

See also [`height`](@ref), [`width`](@ref).
"""
nseqs(msa::MSA) = length(msa.seqs)
nseqs(v::MSAView) = length(v.rows)

Base.length(msa::MSA) = size(msa.base_count, 2)
Base.length(v::MSAView) = length(v.cols)

"""
    width(msa::AbstractMSA) -> Int

Return the number of columns (alignment length) in the MSA.

See also [`nseqs`](@ref), [`height`](@ref).
"""
width(msa::AbstractMSA) = length(msa)

"""
    height(msa::AbstractMSA) -> Int

Return the number of sequences (rows) in the MSA. Alias for [`nseqs`](@ref).

See also [`nseqs`](@ref), [`width`](@ref).
"""
height(msa::AbstractMSA) = nseqs(msa)

Base.ndims(::AbstractMSA) = 2

Base.size(msa::AbstractMSA) = (nseqs(msa), length(msa))
function Base.size(msa::AbstractMSA, dim::Int)
    if dim == 1
        nseqs(msa)
    elseif dim == 2
        length(msa)
    else
        throw(ArgumentError("AbstractMSA only has dimensions 1 and 2"))
    end
end

Base.axes(msa::AbstractMSA, dim::Int) = Base.OneTo(size(msa, dim))

Base.lastindex(msa::AbstractMSA, dim::Int) = size(msa, dim)
Base.lastindex(msa::AbstractMSA) = lastindex(msa, ndims(msa))

"""
    getsequence(msa::AbstractMSA, row::Int)
    getsequence(msa::AbstractMSA, row::Int, col::Int)

Get a sequence or an individual position from an MSA.

# Arguments
- `msa::AbstractMSA`: The MSA.
- `row::Int`: Sequence index (1-based).
- `col::Int`: Position index (1-based, optional).

# Returns
- For `getsequence(msa, row)`: The full sequence ([`GappedOligo`](@ref)).
- For `getsequence(msa, row, col)`: Single character at position.
"""
getsequence(msa::MSA, row::Int) = msa.seqs[row]

function getsequence(v::MSAView, row::Int)
    1 <= row <= nseqs(v) || throw(BoundsError(v, row))
    abs_row = first(v.rows) + row - 1
    parent_seq = getsequence(root(v), abs_row)
    return parent_seq[v.cols]
end
getsequence(msa::AbstractMSA, row::Int, col::Int) = getsequence(msa, row)[col]

_is_full_height(msa::MSA) = true
_is_full_height(msav::MSAView) = msav.rows == 1:nseqs(root(msav))

function _require_full_height(msav::MSAView, what::AbstractString)
    _is_full_height(msav) || throw(ArgumentError(
        "$what is not supported for row-sliced MSAView; recompute from the selected rows instead",
    ))
    return nothing
end

"""
    get_base_count(msa::AbstractMSA, pos::Int)
    get_base_count(msa::AbstractMSA, interval::UnitRange{Int})
    get_base_count(msa::AbstractMSA)

Get base frequency counts from an MSA.

Row-sliced `MSAView`s (a subset of rows) are not supported for precomputed base
counts and throw `ArgumentError`; full-height column-sliced views are supported.

# Arguments
- `msa::AbstractMSA`: The MSA.
- `pos::Int`: Single position (1-based).
- `interval::UnitRange{Int}`: Range of positions.
- If no position or interval is provided, returns counts for all positions.

# Returns
- A vector of 4 floats (A, C, G, T probabilities) for a single position.
- A matrix view for multiple positions.

# Ownership, mutability and view contract

The returned arrays are **borrowed, zero-copy views of the cached statistics**
precomputed at `MSA` construction — they are not copies, and no read-only
wrapper is applied. Specifically:

- `get_base_count(msa::MSA)` returns the internal `msa.base_count` matrix
  itself (identical object, `===`), so it aliases the whole cache.
- `get_base_count(msa::MSA, pos)` and `get_base_count(msa::MSA, interval)`
  return `@view` `SubArray`s whose `parent` is `msa.base_count`.
- For an `MSAView` (full-height only), every form — including the unindexed
  call — returns a `@view` `SubArray` into the *root* `MSA`'s `base_count`,
  offset by the view's first column. It is never the root matrix itself.
  (Row-sliced views throw `ArgumentError` before any view is made.)

Mutating a returned array or view therefore mutates the cache in place. The
cache is not recomputed or invalidated, and it is **not** reconciled with the
underlying sequences: afterwards `get_base_count`/`get_base_var`, `msadepth`,
`msadet`, `consensus_major`, `consensus_degen`, `dry_msa` and primer
construction all observe the altered values while `getsequence` still returns
the original sequences. Writing through a view obtained from an `MSAView`
mutates the root `MSA`, so it is visible through the root and through every
other view sharing that column. `MSA(msav)` is the exception that preserves
isolation: materializing recomputes fresh caches. Internal algorithms only
read these caches; the mutation hazard is caller-side only.

Call `copy(...)` on the result when you need an independent array that you
can mutate, or when you need to retain values immune to later writes through
other accessors. The accessors provide no locking: concurrent read-only use
is safe only while no caller mutates the cache, and mutating from one task or
thread while another reads or writes it is a data race. (Parallel bootstrap
filling during construction writes only fresh local arrays, before the `MSA`
is published.)
"""
get_base_count(msa::MSA, pos::Int) = @view msa.base_count[:, pos]
get_base_count(msa::MSA, interval::UnitRange{Int}) = @view msa.base_count[:, interval]
get_base_count(msa::MSA) = msa.base_count
function get_base_count(msav::MSAView, pos::Int)
    _require_full_height(msav, "get_base_count")
    1 <= pos <= length(msav) || throw(BoundsError(msav, pos))
    abs_pos = first(msav.cols) + pos - 1
    return @view root(msav).base_count[:, abs_pos]
end
function get_base_count(msav::MSAView, interval::UnitRange{Int})
    _require_full_height(msav, "get_base_count")
    _valid_msa_range(interval, length(msav)) || throw(BoundsError(msav, interval))
    abs_start = first(msav.cols) + first(interval) - 1
    abs_interval = abs_start:(abs_start + length(interval) - 1)
    return @view root(msav).base_count[:, abs_interval]
end
get_base_count(msav::MSAView) = get_base_count(msav, 1:length(msav))

"""
    get_base_var(msa::AbstractMSA, pos::Int)
    get_base_var(msa::AbstractMSA, interval::UnitRange{Int})
    get_base_var(msa::AbstractMSA)

Get bootstrap base frequency variances from an MSA. Row-sliced `MSAView`s are
not supported for precomputed variances and throw `ArgumentError`; full-height
column-sliced views are supported.

# Ownership, mutability and view contract

The contract is the same as for [`get_base_count`](@ref), applied to the
`base_var` cache: `get_base_var(msa::MSA)` returns the internal `msa.base_var`
matrix itself (`===`), indexed calls on an `MSA` return `@view` `SubArray`s of
it, and every form on a full-height `MSAView` returns a `@view` `SubArray`
into the root `MSA`'s `base_var`, offset by the view's columns. The results
are borrowed and mutable: writing through one mutates the cached variances
in place (visible via the root and all views sharing the column), desyncs
them from the sequences, and is never recomputed or invalidated. Use
`copy(...)` for an independent, mutable result, and do not mutate the cache
concurrently with other readers or writers — there is no locking.
"""
get_base_var(msa::MSA, pos::Int) = @view msa.base_var[:, pos]
get_base_var(msa::MSA, interval::UnitRange{Int}) = @view msa.base_var[:, interval]
get_base_var(msa::MSA) = msa.base_var

function get_base_var(msav::MSAView, pos::Int)
    _require_full_height(msav, "get_base_var")
    1 <= pos <= length(msav) || throw(BoundsError(msav, pos))
    abs_pos = first(msav.cols) + pos - 1
    return @view root(msav).base_var[:, abs_pos]
end

function get_base_var(msav::MSAView, interval::UnitRange{Int})
    _require_full_height(msav, "get_base_var")
    _valid_msa_range(interval, length(msav)) || throw(BoundsError(msav, interval))
    abs_start = first(msav.cols) + first(interval) - 1
    abs_interval = abs_start:(abs_start + length(interval) - 1)
    return @view root(msav).base_var[:, abs_interval]
end

get_base_var(msav::MSAView) = get_base_var(msav, 1:length(msav))

"""
    msadepth(msa::AbstractMSA, pos::Int)
    msadepth(msa::AbstractMSA, interval::UnitRange{Int})
    msadepth(msa::AbstractMSA)

Calculate sequence depth (coverage) at positions. Depth is the sum of base probabilities, capped at 1.0.
Row-sliced `MSAView`s throw `ArgumentError`; full-height column-sliced views are supported.

# Arguments
- `msa::AbstractMSA`: The MSA.
- `pos::Int`: Single position.
- `interval::UnitRange{Int}`: Range of positions.
- If no position or interval is provided, calculate depth for all positions.

# Returns
- `Float64` for a single position.
- `Vector{Float64}` for multiple positions.

See also [`msadet`](@ref), [`get_base_count`](@ref).
"""
function msadepth(msa::AbstractMSA, pos::Int)::Float64
    min(1.0, sum(get_base_count(msa, pos)))
end
function msadepth(msa::AbstractMSA, interval::UnitRange{Int})::Vector{Float64}
    [msadepth(msa, pos) for pos in interval]
end
function msadepth(msa::AbstractMSA)::Vector{Float64}
    return msadepth(msa, 1:length(msa))
end

"""
    msadet(msa::AbstractMSA, pos::Int)
    msadet(msa::AbstractMSA, interval::UnitRange{Int})
    msadet(msa::AbstractMSA)

Calculate sequence determinacy at positions. Determinacy is the maximum base frequency normalized by total coverage.
Row-sliced `MSAView`s throw `ArgumentError`; full-height column-sliced views are supported.

# Arguments
- `msa::AbstractMSA`: The MSA.
- `pos::Int`: Single position.
- `interval::UnitRange{Int}`: Range of positions.
- If no position or interval is provided, calculate determinacy for all positions.

# Returns
- `Float64` for a single position (0.0 to 1.0).
- `Vector{Float64}` for multiple positions.

See also [`msadepth`](@ref), [`get_base_count`](@ref).
"""
function msadet(msa::AbstractMSA, pos::Int)::Float64
    v = get_base_count(msa, pos)
    s = min(1.0, sum(v))
    iszero(s) ? 0.0 : maximum(v) / s
end
function msadet(msa::AbstractMSA, interval::UnitRange{Int})::Vector{Float64}
    return [msadet(msa, pos) for pos in interval]
end
function msadet(msa::AbstractMSA)::Vector{Float64}
    return msadet(msa, 1:length(msa))
end

"""
    consensus_major(msa::AbstractMSA, pos::Int)
    consensus_major(msa::AbstractMSA, interval::UnitRange{Int})

Generate a majority-rule consensus sequence using simple majority rule, ignoring gap characters.
Row-sliced `MSAView`s throw `ArgumentError`; full-height column-sliced views are supported.

# Arguments
- `msa::AbstractMSA`: The MSA.
- `pos::Int`: Single position.
- `interval::UnitRange{Int}`: Range of positions.

# Returns
- `Char` for a single position (most common base).
- `GappedOligo` for multiple positions.

See also [`consensus_degen`](@ref), [`get_base_count`](@ref).
"""
function consensus_major(msa::AbstractMSA, pos::Int)
    p = get_base_count(msa, pos)
    if sum(p) < 0.5
        return '-'
    end
    return NON_DEGEN_BASES[argmax(p)]
end
function consensus_major(msa::AbstractMSA, interval::UnitRange{Int} = 1:width(msa))
    chars = Vector{Char}(undef, length(interval))
    for (k, j) in enumerate(interval)
        chars[k] = consensus_major(msa, j)
    end
    seq = String(chars)
    desc = "Major consensus for $(nseqs(msa)) seq MSA"
    return GappedOligo(seq, desc)
end

"""
    consensus_degen(msa::AbstractMSA, pos::Int; slack::Real=0.0)
    consensus_degen(msa::AbstractMSA, interval::UnitRange{Int}; slack::Real=0.0)

Generate a degenerate consensus sequence allowing ambiguity. Bases with frequency > `slack` are included in the degeneracy.
Row-sliced `MSAView`s throw `ArgumentError`; full-height column-sliced views are supported.

# Arguments
- `msa::AbstractMSA`: The MSA.
- `pos::Int`: Single position.
- `interval::UnitRange{Int}`: Range of positions.
- `slack::Real=0.0`: Minimum frequency threshold for inclusion.

# Returns
- `Char` for a single position (IUPAC ambiguity code).
- `GappedOligo` for multiple positions.

See also [`consensus_major`](@ref), [`get_base_count`](@ref).
"""
function consensus_degen(msa::AbstractMSA, pos::Int; slack::Real = 0.0)::Char
    0 ≤ slack < 1 || throw(ArgumentError("slack must be in [0,1)"))
    mean_p = get_base_count(msa, pos)
    var_p = get_base_var(msa, pos)
    @inbounds begin
        mean_p[1] + mean_p[2] + mean_p[3] + mean_p[4] < 0.5 && return '-'
        mask = 0
        for k in 1:4
            if mean_p[k] - sqrt(var_p[k]) > slack
                mask |= 1 << (k - 1)
            end
        end
        iszero(mask) && return '-'
        return _IUPAC_MASK_TO_CHAR[mask]
    end
end

function consensus_degen(
    msa::AbstractMSA,
    interval::UnitRange{Int} = 1:width(msa);
    slack::Real = 0.0,
)::GappedOligo
    chars = Vector{Char}(undef, length(interval))
    for (k, j) in enumerate(interval)
        chars[k] = consensus_degen(msa, j; slack = slack)
    end
    seq = String(chars)
    desc = "Degenerate consensus for $(nseqs(msa)) seq MSA"
    return GappedOligo(seq, desc)
end

"""
    dry_msa(msa::AbstractMSA; gap_content::Real=1.0)

Remove columns and rows with excessive gap content. Columns with no non-gap characters are always removed. Rows with gap proportion > `gap_content` are removed.
Row-sliced `MSAView`s throw `ArgumentError`; full-height column-sliced views are supported.

# Arguments
- `msa::AbstractMSA`: The MSA.
- `gap_content::Real=1.0`: Maximum allowed gap proportion (default: 1.0, keep all).

# Returns
- A new [`MSA`](@ref) with filtered sequences and columns.
"""
function dry_msa(msa::AbstractMSA; gap_content::Real = 1.0)
    0 ≤ gap_content ≤ 1 || throw(ArgumentError("gap_content must be in [0,1]"))
    L = length(msa)
    bc = get_base_count(msa)
    non_gap_cols = Int[]
    @inbounds for j in 1:L
        if bc[1, j] > 0.0 || bc[2, j] > 0.0 || bc[3, j] > 0.0 || bc[4, j] > 0.0
            push!(non_gap_cols, j)
        end
    end
    if isempty(non_gap_cols)
        return msa[:, 1:0]
    end
    num_cols = length(non_gap_cols)
    n = nseqs(msa)
    row_oligos = [getsequence(msa, i) for i in 1:n]
    row_strings = [String(o) for o in row_oligos]
    kept_rows = Int[]
    @inbounds for i in 1:n
        s = row_strings[i]
        gap_count = 0
        for j in non_gap_cols
            s[j] == '-' && (gap_count += 1)
        end
        prop = gap_count / num_cols
        if prop <= gap_content
            push!(kept_rows, i)
        end
    end
    root_seed = root(msa).seed
    if isempty(kept_rows)
        return MSA(GappedOligo[]; bootstrap = bval(msa), seed = root_seed)
    end
    new_seqs = Vector{GappedOligo}(undef, length(kept_rows))
    for (k, row) in enumerate(kept_rows)
        s = row_strings[row]
        sub_chars = Vector{Char}(undef, num_cols)
        @inbounds for (idx, j) in enumerate(non_gap_cols)
            sub_chars[idx] = s[j]
        end
        new_seqs[k] = GappedOligo(String(sub_chars), description(row_oligos[row]))
    end
    return MSA(new_seqs; bootstrap = bval(msa), seed = root_seed)
end

"""
    nucleotide_diversity(msa::AbstractMSA; ignore_gaps::Bool=true, max_pairs::Int=10000)

Calculate average pairwise nucleotide diversity. Uses probabilistic distance for degenerate bases. For large MSAs (>200 sequences), samples random pairs.

# Arguments
- `msa::AbstractMSA`: The MSA.
- `ignore_gaps::Bool=true`: Whether to skip positions containing gaps.
- `max_pairs::Int=10000`: Maximum pairs to sample for large MSAs.

# Returns
- `Float64`: Average pairwise distance.
"""
function nucleotide_diversity(
    msa::AbstractMSA;
    ignore_gaps::Bool = true,
    max_pairs::Int = 10000,
)::Float64
    max_pairs >= 1 || throw(ArgumentError("max_pairs must be positive"))
    L = length(msa)
    iszero(L) && return 0.0
    n = nseqs(msa)
    n < 2 && return 0.0

    total_possible = n * (n - 1) ÷ 2
    compute_all = n <= 200 || max_pairs >= total_possible
    npairs = compute_all ? total_possible : min(max_pairs, total_possible)

    pairs = Vector{Tuple{Int, Int}}(undef, npairs)
    @inbounds if compute_all
        idx = 1
        for i in 1:n - 1, j in i + 1:n
            pairs[idx] = (i, j)
            idx += 1
        end
    else
        for idx in 1:npairs
            i, j = rand(1:n), rand(1:n)
            while i == j
                i, j = rand(1:n), rand(1:n)
            end
            pairs[idx] = minmax(i, j)
        end
    end

    seqs = String[String(getsequence(msa, i)) for i in 1:n]
    total_diffs = Threads.Atomic{Float64}(0.0)
    Threads.@threads for (i, j) in pairs
        d = _pairwise_distance_strings(seqs[i], seqs[j], L; ignore_gaps)
        Threads.atomic_add!(total_diffs, d)
    end

    return total_diffs[] / npairs
end

"""
    _pairwise_distance(msa::AbstractMSA, i::Int, j::Int; ignore_gaps::Bool=true)

Calculate pairwise distance between two sequences using probabilistic matching for degenerate bases.

# Arguments
- `msa::AbstractMSA`: The MSA.
- `i::Int`, `j::Int`: Sequence indices.
- `ignore_gaps::Bool=true`: Whether to skip gap positions.

# Returns
- `Float64`: Normalized distance (0.0 to 1.0).
"""
function _pairwise_distance_strings(
    seq_i::AbstractString,
    seq_j::AbstractString,
    L::Int;
    ignore_gaps::Bool = true,
)::Float64
    total_sites = 0
    diff_sum = 0.0
    @inbounds for k in 1:L
        c_i = seq_i[k]
        c_j = seq_j[k]
        if c_i == '-' || c_j == '-'
            ignore_gaps && continue
            total_sites += 1
            diff_sum += (c_i == c_j ? 0.0 : 1.0)
            continue
        end
        total_sites += 1
        if c_i == c_j
            continue # Exact match
        end
        # Probabilistic mismatch for IUPAC/degenerate
        probs_i = get(IUPAC_PROBS, c_i, (0.0, 0.0, 0.0, 0.0))
        probs_j = get(IUPAC_PROBS, c_j, (0.0, 0.0, 0.0, 0.0))
        match_prob = probs_i[1] * probs_j[1] + probs_i[2] * probs_j[2] +
                     probs_i[3] * probs_j[3] + probs_i[4] * probs_j[4]
        diff_sum += 1.0 - match_prob
    end
    return iszero(total_sites) ? 0.0 : diff_sum / total_sites
end

function _pairwise_distance(
    msa::AbstractMSA,
    i::Int,
    j::Int;
    ignore_gaps::Bool = true,
)::Float64
    seq_i = String(getsequence(msa, i))
    seq_j = String(getsequence(msa, j))
    return _pairwise_distance_strings(seq_i, seq_j, length(msa); ignore_gaps)
end

include("show_msa.jl")
end # module
