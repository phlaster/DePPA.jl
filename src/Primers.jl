module Primers

export AbstractPrimer
export AbstractAmplicon, AbstractNestedAmplicon
export Primer, DifferentialPrimer
export construct_primers, best_pairs, construct_nested_primers, export_evrogen
export Amplicon, NestedAmplicon
export DifferentialSite, DifferentialAmplicon, NestedDifferentialAmplicon
export construct_differential_primers, construct_differential_amplicons,
    construct_nested_differential_primers
export pseudoblast, PseudoBlastHit
export reannotated
export setAdapters!, getAdapters, PrimerAdapters

using ..Utils
using ..Oligos
using ..Alignments
import ..Utils: _progress_bar, _progress_next!

using Random
using Statistics

"""
    PrimerAdapters(forward, reverse)

Forward and reverse 5' adapter sequences for [`setAdapters!`](@ref) and
[`construct_primers`](@ref). String arguments are converted to `Oligo` adapters
with the standard custom-adapter descriptions; `Oligo` arguments are stored as-is.
"""
struct PrimerAdapters
    forward::Oligo
    reverse::Oligo
end

function PrimerAdapters(forward::AbstractString, reverse::AbstractString)
    return PrimerAdapters(
        Oligo(forward, "Custom Fwd Adapter"),
        Oligo(reverse, "Custom Rev Adapter"),
    )
end

Base.:(==)(a::PrimerAdapters, b::PrimerAdapters) =
    a.forward == b.forward && a.reverse == b.reverse

const GLOBAL_ADAPTERS = Ref{Union{Nothing,PrimerAdapters}}(nothing)

"""
    setAdapters!() -> Nothing
    setAdapters!(adapters::PrimerAdapters) -> Nothing
    setAdapters!(forward::AbstractString, reverse::AbstractString) -> Nothing

Set the global adapter sequences to be automatically prepended to the 5' ends of primers
during `construct_primers`.

# Arguments
- `()`: Resets the global adapters to `nothing` (no adapters will be added).
- `adapters::PrimerAdapters`: Forward and reverse adapter reagents.
- `(forward, reverse)`: Convenience form accepting two adapter strings.

# Details
When global adapters are set, `construct_primers` will automatically concatenate them to
candidate primers, recalculate ΔG at `dg_temp` for both the consensus and the full
adapter-containing sequence, and discard candidates where the adapter worsens ΔG by
more than `max_dg_drop`.
"""
function setAdapters!()::Nothing
    GLOBAL_ADAPTERS[] = nothing
    return nothing
end

function setAdapters!(adapters::PrimerAdapters)::Nothing
    GLOBAL_ADAPTERS[] = adapters
    return nothing
end

function setAdapters!(forward::AbstractString, reverse::AbstractString)::Nothing
    return setAdapters!(PrimerAdapters(forward, reverse))
end

getAdapters()::Union{Nothing,PrimerAdapters} = GLOBAL_ADAPTERS[]

"""
    AbstractPrimer{T<:Union{Oligo,DegenOligo}}

Represent the abstract supertype for PCR primers.

See also [`Primer`](@ref).
"""
abstract type AbstractPrimer{T<:Union{Oligo,DegenOligo}} end

"""
    AbstractAmplicon

Abstract supertype for PCR amplicon/design objects. An `Amplicon` represents one
PCR reaction/library with a forward and reverse primer; nested and differential
amplicon designs also subtype this hierarchy.
"""
abstract type AbstractAmplicon end

"""
    AbstractNestedAmplicon <: AbstractAmplicon

Abstract supertype for two-round nested primer designs (`NestedAmplicon` and
`NestedDifferentialAmplicon`).
"""
abstract type AbstractNestedAmplicon <: AbstractAmplicon end

"""
    Amplicon{F<:AbstractPrimer,R<:AbstractPrimer}

One PCR reaction/library: a forward primer and a reverse primer. Either primer
may be an ordinary `Primer` or a `DifferentialPrimer`.
"""
struct Amplicon{F<:AbstractPrimer,R<:AbstractPrimer} <: AbstractAmplicon
    forward::F
    reverse::R
end

"""
    DifferentialPrimer{T,P<:AbstractPrimer{T}} <: AbstractPrimer{T}

A primer reagent designed to prefer a subset of MSA sequences over the
remaining sequences. Wraps an underlying `Primer` and forwards the
`AbstractPrimer` property interface (`msa`, `pos`, `is_forward`, `consensus`,
`tm`, `dg`, `gc`, etc.) while carrying target/other row indices and
binding/discrimination scores.

# Fields
- `primer`: the underlying `Primer`.
- `target_indices`, `other_indices`: 1-based MSA row indices for the target
  group and the remaining group.
- `target_binding`, `cross_binding`: mean per-row binding scores on the
  target and other groups respectively (see "Scoring" below).
- `discrimination`: `target_binding - cross_binding`.

# Scoring (heuristic)

The scores are a *sequence-compatibility heuristic*, not a thermodynamic
binding model. For an IUPAC code `c`, let `p_c(b)` be the uniform probability
`1 / |bases(c)|` for each non-degenerate base `b` in `c` and `0` otherwise
(bases ordered A, C, G, T). The positional match probability between a primer
code `c1` and a row code `c2` is the dot product
`sum_b p_{c1}(b) * p_{c2}(b)`: the probability that two independent uniform
draws from the two IUPAC sets coincide. A per-row binding score averages this
probability over the primer positions; for a reverse primer the row character
is complemented first (`DNA_COMP_TABLE_DEG`) and positions are traversed in
reverse, and a `-` gap in a row contributes `0` to the numerator while the
primer length remains the denominator. Group scores average the per-row
scores over the group's rows, so `target_binding` and `cross_binding` lie in
`[0, 1]` and `discrimination` lies in `[-1, 1]`.

Every position is weighted equally: the score does not model 3'-end mismatch
sensitivity, nearest-neighbor mismatch thermodynamics, elongation efficiency,
or PCR amplification probability or yield, and it does not depend on annealing
temperature, salt, or polymerase. A `discrimination` of `0.8` therefore means
only that the mean compatibility score is `0.8` higher on the target group
than on the other group on this `0`-to-`1` scale; it is **not** an `80%`
selective-amplification success or efficiency, and `min_binding` /
`min_discrimination` thresholds are ranking/filter heuristics, not calibrated
success probabilities.

Synthetic unit tests verify this arithmetic only. Biological claims require
validation on independent MSA/assay datasets coordinated with issue #45
(https://github.com/phlaster/DePPA.jl/issues/45); the score is not yet
validated as a predictor of experimental selectivity.
"""
struct DifferentialPrimer{T<:Union{Oligo,DegenOligo},P<:AbstractPrimer{T}} <: AbstractPrimer{T}
    primer::P
    target_indices::Vector{Int}
    other_indices::Vector{Int}
    target_binding::Float64
    cross_binding::Float64
    discrimination::Float64
end

function DifferentialPrimer(
    primer::P,
    target_indices::AbstractVector{<:Integer},
    other_indices::AbstractVector{<:Integer},
    target_binding::Real,
    cross_binding::Real,
    discrimination::Real,
) where {T,P<:AbstractPrimer{T}}
    return DifferentialPrimer{T,P}(
        primer,
        Int[Int(i) for i in target_indices],
        Int[Int(i) for i in other_indices],
        Float64(target_binding),
        Float64(cross_binding),
        Float64(discrimination),
    )
end

function Base.getproperty(d::DifferentialPrimer, s::Symbol)
    if s === :primer || s === :target_indices || s === :other_indices ||
       s === :target_binding || s === :cross_binding || s === :discrimination
        return getfield(d, s)
    end
    return getproperty(getfield(d, :primer), s)
end

function Base.propertynames(d::DifferentialPrimer, private::Bool = false)
    return (
        propertynames(getfield(d, :primer), private)...,
        :primer,
        :target_indices,
        :other_indices,
        :target_binding,
        :cross_binding,
        :discrimination,
    )
end

"""
    Primer{T} <: AbstractPrimer{T}

Represent a concrete PCR primer. Store the consensus sequence, its position in the MSA,
optional 5' adapter, and thermodynamic properties (Tm, ΔG, GC content).

The adapter, when present, is part of the exposed sequence: `String(primer)`,
`length`, `isempty`, iteration/indexing, `convert(DegenOligo, primer)`,
`nondegens(primer)` and `export_evrogen` all include the adapter. The `consensus`
field remains the raw consensus (without adapter); `description(primer)` and
`oligo_range(primer)` refer to that consensus and its MSA coordinates.

Thermodynamic fields keep their existing meaning: `tm` and `gc` are computed from
the consensus, while `dg` is computed from the adapter + consensus when an adapter
is present (at `dg_temp`, using `dg_mode` for degenerate-variant aggregation),
otherwise from the consensus alone. `tm` is a NamedTuple with `mean`, `quantile`,
`min` and `max`; `tm.quantile` is the central quantile interval of the variant Tm
distribution, not a confidence interval for the mean. For degenerate primers,
`tm.min`/`tm.max` are exact extrema under full enumeration and estimated extrema
(sampled variants plus min/max-GC probes) when sampling is triggered. The
aggregation mode and ionic conditions are not stored in the `Primer`; only the
resulting `dg` scalar is stored.

See also [`AbstractPrimer`](@ref), [`construct_primers`](@ref).
"""
struct Primer{T} <: AbstractPrimer{T}
    msa::AbstractMSA
    pos::UnitRange{Int}
    is_forward::Bool
    consensus::T
    tail_length::Int
    tm::@NamedTuple{
        mean::Float64,
        quantile::Tuple{Float64,Float64},
        min::Float64,
        max::Float64,
    }
    dg::Float64
    gc::Float64
    slack::Float64
    adapter::Union{Nothing,Oligo}
end

"""
    Primer{T}(msa::AbstractMSA, pos::UnitRange{Int}, is_forward::Bool, consensus, tail_length::Int, tm, dg::Float64, gc::Float64, slack::Float64) where T

Constructs a `Primer` with type parameter `{T}` without specifying an adapter.
Automatically converts the `consensus` to type `T` and sets the `adapter` field to `nothing`.
"""
function Primer{T}(
    msa::AbstractMSA,
    pos::UnitRange{Int},
    is_forward::Bool,
    consensus,
    tail_length::Int,
    tm,
    dg::Float64,
    gc::Float64,
    slack::Float64,
)::Primer{T} where {T<:Union{Oligo,DegenOligo}}
    return Primer{T}(
        msa,
        pos,
        is_forward,
        convert(T, consensus),
        tail_length,
        tm,
        dg,
        gc,
        slack,
        nothing,
    )
end

"""
    Primer(msa::AbstractMSA, pos::UnitRange{Int}, is_forward::Bool, consensus::T, tail_length::Int, tm, dg::Float64, gc::Float64, slack::Float64) where T

Constructs a `Primer` without specifying the type parameter `{T}` or an adapter.
Infers the type `T` directly from the `consensus` sequence and sets the `adapter` field to `nothing`.
"""
function Primer(
    msa::AbstractMSA,
    pos::UnitRange{Int},
    is_forward::Bool,
    consensus::T,
    tail_length::Int,
    tm,
    dg::Float64,
    gc::Float64,
    slack::Float64,
)::Primer{T} where {T<:Union{Oligo,DegenOligo}}
    return Primer{T}(
        msa,
        pos,
        is_forward,
        consensus,
        tail_length,
        tm,
        dg,
        gc,
        slack,
        nothing,
    )
end

"""
    Primer(msa::AbstractMSA, interval::UnitRange{Int}; kwargs...)

Construct a `Primer` object for a given interval in the MSA, calculating its thermodynamic properties.

If global adapters are set via [`setAdapters!`](@ref), they are automatically prepended to the 5' end.
Both the consensus ΔG and the full adapter + primer ΔG are calculated at `dg_temp`
using `dg_mode` for degenerate-variant aggregation. If the adapter worsens ΔG by
more than `max_dg_drop`, an `ArgumentError` is thrown.

When an adapter is present, sequence-facing APIs (`String(primer)`, `length`,
`isempty`, iteration/indexing, `convert(DegenOligo, primer)`, `nondegens(primer)`,
`show` and `export_evrogen`) include it; `primer.consensus` stays the raw consensus,
and `tm`/`gc` refer to the consensus while `dg` is the final value (including adapter).

Tm defaults to `tm_conds=:pcr`, while ΔG defaults to `dg_conds=nothing`
(SeqFold's 1 M NaCl reference). The precomputed `dg` scalar does not store the
conditions used; pass `dg_conds` or `dg_salt` to evaluate it under explicit
conditions. Reference-condition ΔG is not automatically a PCR-buffer ΔG.

# Arguments
- `msa::AbstractMSA`: The multiple sequence alignment.
- `interval::UnitRange{Int}`: The position range of the primer in the MSA.
- `is_forward::Bool=true`: Design a forward (`true`) or reverse (`false`) primer.
- `tail_length::Int=3`: Length of the 3' tail region.
- `max_samples::Int=1000`: Number of samples for Monte Carlo estimation of Tm and ΔG.
- `rng::AbstractRNG=Random.default_rng()`: Random number generator used when sampling is triggered. Pass a fixed seeded generator (for example `MersenneTwister(42)`) for reproducible Tm/ΔG; the default uses the task-local generator without mutating global RNG state.
- `tm_quantile=0.8`: Central quantile coverage for the variant Tm distribution (`(quantile(T, α), quantile(T, 1-α))`, `α=(1-tm_quantile)/2`), not a confidence interval for the mean.
- `tm_conds=:pcr`: Thermodynamic conditions for Tm calculation.
- `dg_temp=37.0`: Temperature for ΔG calculation (for both consensus and adapter-containing sequence).
- `dg_conds=nothing`: Thermodynamic conditions for ΔG calculation. `nothing` (default) keeps SeqFold's 1 M NaCl reference; accepts a preset `Symbol`/`String` such as `:pcr` or `:std` (resolved as `MeltingConditions`, strand concentrations ignored) or a `SeqFold.FoldingConditions`/`SeqFold.MeltingConditions` instance. Mutually exclusive with `dg_salt`. Current Mg²⁺ folding support in SeqFold corrects hairpin loops only; stem/bulge/internal Mg²⁺ and direct dNTP/Tris folding effects are not validated.
- `dg_salt=nothing`: Optional DNA monovalent cation concentration in mM (`50`–`1100`) for ΔG calculation; mutually exclusive with `dg_conds`.
- `dg_mode=:ensemble`: Aggregation of degenerate-variant folding energies. `:ensemble` (default) computes the effective ensemble free energy `-RT log(mean(exp(-ΔG_i/RT)))` (log-sum-exp; more stable variants dominate); `:worstcase` computes `minimum(ΔG_i)` (most stable/negative variant, conservative). Arithmetic mean, median and quantiles are not exposed by this scalar API.
- `slack=0.0`: Minimum frequency threshold for including a base in the degenerate consensus.
- `max_dg_drop::Real=1.0`: Maximum allowed ΔG drop when an adapter is present; exceeding it throws `ArgumentError`.
- `descr`: Description string for the primer.

See also [`construct_primers`](@ref), [`consensus_degen`](@ref), [`setAdapters!`](@ref).
"""
function _validate_dg_mode(dg_mode)
    dg_mode isa Symbol ||
        throw(ArgumentError("dg_mode must be :ensemble or :worstcase, got $dg_mode"))
    dg_mode in (:ensemble, :worstcase) ||
        throw(ArgumentError("dg_mode must be :ensemble or :worstcase, got $dg_mode"))
    return dg_mode
end

function _validate_dg_salt(dg_salt)
    isnothing(dg_salt) && return nothing
    dg_salt isa Real ||
        throw(ArgumentError("dg_salt must be a Real value in mM or nothing, got $dg_salt"))
    salt = Float64(dg_salt)
    isfinite(salt) || throw(ArgumentError("dg_salt must be finite, got $dg_salt"))
    50.0 <= salt <= 1100.0 ||
        throw(ArgumentError("dg_salt must be between 50 and 1100 mM (0.05–1.1 M monovalent cations), got $dg_salt"))
    return nothing
end

function Primer(
    msa::AbstractMSA,
    interval::UnitRange{Int};
    is_forward::Bool=true,
    tail_length::Int=3,
    max_samples::Int=1000,
    rng::AbstractRNG=Random.default_rng(),
    tm_quantile=0.8,
    tm_conds=:pcr,
    dg_temp=37.0,
    dg_conds=nothing,
    dg_salt=nothing,
    dg_mode=:ensemble,
    slack=0.0,
    max_dg_drop::Real=1.0,
    adapter_pair=GLOBAL_ADAPTERS[],
    descr="Primer for $(nseqs(msa)) seq MSA at positions $interval",
)::Union{Primer{Oligo},Primer{DegenOligo}}
    _cons = consensus_degen(msa, interval; slack=slack)
    gapped_cons = is_forward ? _cons : _ext_revcomp(_cons)

    if hasgaps(gapped_cons)
        throw(ArgumentError(
            "Cannot construct primer for interval $interval: " *
            "consensus contains gaps (excessive gaps in MSA region).",
        ))
    end

    (isnothing(dg_conds) || isnothing(dg_salt)) ||
        throw(ArgumentError("dg_conds and dg_salt are mutually exclusive"))
    _validate_dg_salt(dg_salt)
    _validate_dg_mode(dg_mode)

    underlying_oligo = DegenOligo(String(gapped_cons), string(descr))

    Tm = _ext_tm(
        underlying_oligo;
        max_samples=max_samples,
        quantile_level=tm_quantile,
        conditions=tm_conds,
        rng=rng,
    )
    delta_G = _ext_dg(
        underlying_oligo;
        max_samples=max_samples,
        temp=dg_temp,
        salt=dg_salt,
        conditions=dg_conds,
        mode=dg_mode,
        rng=rng,
    )
    GC = _ext_gc_content(underlying_oligo)

    final_dg = delta_G
    adapter_to_add = nothing

    if !isnothing(adapter_pair)
        adapter_to_add = is_forward ? adapter_pair.forward : adapter_pair.reverse
        full_oligo = adapter_to_add * underlying_oligo

        final_dg = _ext_dg(
            full_oligo;
            max_samples=max_samples,
            temp=dg_temp,
            salt=dg_salt,
            conditions=dg_conds,
            mode=dg_mode,
            rng=rng,
        )

        if (final_dg - delta_G) < -max_dg_drop
            throw(ArgumentError("Primer at $interval with adapter has a ΔG drop of $(round(final_dg - delta_G, digits = 2)) kcal/mol exceeding max_dg_drop=$(max_dg_drop)"))
        end
    end

    consensus_out = n_unique_oligos(underlying_oligo) == 1 ?
                    Oligo(underlying_oligo) : underlying_oligo
    return Primer{typeof(consensus_out)}(
        msa,
        interval,
        is_forward,
        consensus_out,
        tail_length,
        Tm,
        final_dg,
        GC,
        slack,
        adapter_to_add,
    )
end

"""
    NestedAmplicon

A complete two-round PCR design: an outer flanking pair and an inner pair
nested inside its amplicon. See [`construct_nested_primers`](@ref).
"""
struct NestedAmplicon{O<:AbstractAmplicon,I<:AbstractAmplicon} <: AbstractNestedAmplicon
    outer::O
    inner::I
end

"""
    reannotated(primer::AbstractPrimer, annotation::AbstractString) -> Primer
    reannotated(amplicon::Amplicon, annotation::AbstractString) -> Amplicon

Create a new primer or amplicon with the updated description (annotation).
Since Julia structs are immutable, a new object is returned rather than mutating the existing one in-place.

# Arguments
- `primer` / `amplicon`: A single primer, differential primer, or amplicon.
- `annotation::AbstractString`: The new description string.

# Returns
- A new `Primer`/`DifferentialPrimer` or `Amplicon` with the updated description.
"""
function reannotated(primer::Primer{T}, annotation::AbstractString)::Primer{T} where {T<:Union{Oligo,DegenOligo}}
    new_consensus = T(String(primer.consensus), String(annotation))

    return Primer{T}(
        primer.msa,
        primer.pos,
        primer.is_forward,
        new_consensus,
        primer.tail_length,
        primer.tm,
        primer.dg,
        primer.gc,
        primer.slack,
        primer.adapter,
    )
end

function reannotated(d::DifferentialPrimer, annotation::AbstractString)
    return DifferentialPrimer(
        reannotated(d.primer, annotation),
        d.target_indices,
        d.other_indices,
        d.target_binding,
        d.cross_binding,
        d.discrimination,
    )
end

function reannotated(amplicon::Amplicon, annotation::AbstractString)
    return Amplicon(
        reannotated(amplicon.forward, annotation),
        reannotated(amplicon.reverse, annotation),
    )
end

function reannotated(nested::NestedAmplicon, annotation::AbstractString)
    return NestedAmplicon(
        reannotated(nested.outer, annotation),
        reannotated(nested.inner, annotation),
    )
end

# These are overloaded in ext/SeqFoldExt.jl to load SeqFold.jl library dynamically
_ext_revcomp(args...; kwargs...) = error(
    "Primer construction requires SeqFold library to be loaded.\n" *
    "In order to get this functionality, please `]add SeqFold` to your project\n" *
    "and load it with `using SeqFold` before constructing primers.",
)
_ext_tm(args...; kwargs...) = error(
    "Primer construction requires SeqFold library to be loaded.\n" *
    "In order to get this functionality, please `]add SeqFold` to your project\n" *
    "and load it with `using SeqFold` before constructing primers.",
)
_ext_dg(args...; kwargs...) = error(
    "Primer construction requires SeqFold library to be loaded.\n" *
    "In order to get this functionality, please `]add SeqFold` to your project\n" *
    "and load it with `using SeqFold` before constructing primers.",
)
_ext_gc_content(args...; kwargs...) = error(
    "Primer construction requires SeqFold library to be loaded.\n" *
    "In order to get this functionality, please `]add SeqFold` to your project\n" *
    "and load it with `using SeqFold` before constructing primers.",
)

Base.String(primer::AbstractPrimer)::String = isnothing(primer.adapter) ?
                                              String(primer.consensus) :
                                              String(primer.adapter) * String(primer.consensus)
Base.length(primer::AbstractPrimer)::Int = length(primer.consensus) +
                                           (isnothing(primer.adapter) ? 0 : length(primer.adapter))
Base.isempty(primer::AbstractPrimer)::Bool = isempty(String(primer))
Base.iterate(primer::AbstractPrimer, state...) = iterate(String(primer), state...)
Base.getindex(primer::AbstractPrimer, i::Int)::Char = getindex(String(primer), i)
Base.getindex(primer::AbstractPrimer, r::UnitRange{Int}) = getindex(String(primer), r)

Base.convert(::Type{DegenOligo}, primer::AbstractPrimer) =
    DegenOligo(String(primer), description(primer))

Oligos.n_unique_oligos(primer::AbstractPrimer)::BigInt = n_unique_oligos(primer.consensus)
Oligos.n_deg_pos(primer::AbstractPrimer)::Int = n_deg_pos(primer.consensus)
Oligos.description(primer::AbstractPrimer)::String = description(primer.consensus)
Oligos.hasgaps(::AbstractPrimer)::Bool = false
function Oligos.nondegens(primer::AbstractPrimer)
    if isnothing(primer.adapter) || isempty(primer.adapter)
        return nondegens(primer.consensus)
    end
    return nondegens(DegenOligo(String(primer), description(primer)))
end
Oligos.oligo_range(primer::AbstractPrimer)::UnitRange{Int} = primer.pos

@inline function _iupac_probs(c::Char)
    return get(IUPAC_PROBS, c, (0.0, 0.0, 0.0, 0.0))
end

function _sequence_probs(seq::AbstractString)
    n = length(seq)
    probs = Vector{NTuple{4, Float64}}(undef, n)
    @inbounds for j in 1:n
        probs[j] = _iupac_probs(seq[j])
    end
    return probs
end

"""
    _has_nonspecific_match(primer_seq::AbstractString, msa::AbstractMSA, skip_interval; min_identity=0.75) -> Bool

Check if a degenerate primer sequence has high-probability matches outside the `skip_interval` in the MSA.
If `skip_interval` is `nothing`, all positions in the MSA are checked.
Evaluates both forward and reverse complement orientations.
"""
function _has_nonspecific_match(
    primer_seq::AbstractString,
    msa::AbstractMSA,
    skip_interval::Union{Nothing,UnitRange{Int}}=nothing;
    min_identity::Float64=0.75,
)::Bool
    0 <= min_identity <= 1 || throw(ArgumentError("min_identity must be in [0,1]"))
    p_oligo = Oligos.DegenOligo(primer_seq)
    plen = length(p_oligo)
    iszero(plen) && return false
    L = width(msa)
    plen > L && return false

    p_seq = String(p_oligo)
    rc_seq = String(_ext_revcomp(p_oligo))
    bc = get_base_count(msa)
    threshold = plen * min_identity

    # Local function to slide a sequence over the MSA base count matrix
    function _check_seq(seq::AbstractString)::Bool
        probs = _sequence_probs(seq)
        @inbounds for startpos in 1:(L-plen+1)
            # Skip if the window overlaps with the target interval
            if !isnothing(skip_interval)
                window_end = startpos + plen - 1
                if startpos <= last(skip_interval) && window_end >= first(skip_interval)
                    continue
                end
            end

            match_score = 0.0
            valid = true

            for j in 1:plen
                col_idx = startpos + j - 1
                c1 = bc[1, col_idx]
                c2 = bc[2, col_idx]
                c3 = bc[3, col_idx]
                c4 = bc[4, col_idx]

                # Skip windows with significant gaps (depth < 0.5)
                if c1 + c2 + c3 + c4 < 0.5
                    valid = false
                    break
                end

                p = probs[j]
                match_score += p[1] * c1 + p[2] * c2 + p[3] * c3 + p[4] * c4

                # Early exit if max possible score is below threshold
                if match_score + (plen - j) < threshold
                    valid = false
                    break
                end
            end

            if valid && match_score >= threshold
                return true
            end
        end
        return false
    end

    # Check both forward primer binding (reverse complement match)
    # and reverse primer binding (forward match)
    return _check_seq(p_seq) || _check_seq(rc_seq)
end

"""
    PseudoBlastHit

Represents a single hit returned by the `pseudoblast` function.

# Fields
- `pos::UnitRange{Int}`: The start and end positions of the match in the MSA (1-based).
- `strand::Symbol`: The strand of the match (`:forward` or `:reverse`).
- `identity::Float64`: The average match probability (0.0 to 1.0).
"""
struct PseudoBlastHit
    pos::UnitRange{Int}
    strand::Symbol
    identity::Float64

    function PseudoBlastHit(pos::UnitRange{Int}, strand::Symbol, identity::Real)
        1 <= first(pos) <= last(pos) ||
            throw(ArgumentError("pos must be a non-empty 1-based UnitRange"))
        strand in (:forward, :reverse) ||
            throw(ArgumentError("strand must be :forward or :reverse"))
        isfinite(identity) && 0 <= identity <= 1 ||
            throw(ArgumentError("identity must be finite and in [0, 1]"))
        return new(pos, strand, Float64(identity))
    end
end

"""
    pseudoblast(target_msa::AbstractMSA, query::AbstractString, threshold=0.75) -> Vector{PseudoBlastHit}

Search for high-probability matches of `query` within `target_msa` using a probabilistic sliding window.
Evaluates both forward and reverse complement orientations of the query.

# Arguments
- `target_msa::AbstractMSA`: The multiple sequence alignment to search within.
- `query`: The query sequence to search for. Can be an `AbstractString` (including `AbstractOligo`) or an `AbstractPrimer`.
  The query must not contain gaps (`-`).
- `threshold::Real=0.75`: Minimum average match probability (identity) required to report a hit.

# Returns
- `Vector{PseudoBlastHit}`: A list of matches sorted by identity (descending).
"""
function pseudoblast(
    target_msa::AbstractMSA,
    query::AbstractString,
    threshold::Real=0.75,
)::Vector{PseudoBlastHit}
    0 <= threshold <= 1 || throw(ArgumentError("threshold must be in [0,1]"))
    function _search_strand!(hits, probs, bc, L, plen, threshold, strand)
        abs_match_threshold = plen * threshold
        @inbounds for startpos in 1:(L-plen+1)
            match_score = 0.0
            valid = true

            for j in 1:plen
                col_idx = startpos + j - 1
                c1 = bc[1, col_idx]
                c2 = bc[2, col_idx]
                c3 = bc[3, col_idx]
                c4 = bc[4, col_idx]

                if c1 + c2 + c3 + c4 < 0.5
                    valid = false
                    break
                end

                p = probs[j]
                match_score += p[1] * c1 + p[2] * c2 + p[3] * c3 + p[4] * c4

                if match_score + (plen - j) < abs_match_threshold
                    valid = false
                    break
                end
            end

            if valid && match_score >= abs_match_threshold
                identity = match_score / plen
                push!(hits, PseudoBlastHit(startpos:(startpos+plen-1), strand, identity))
            end
        end
    end

    q_oligo = DegenOligo(query)
    plen = length(q_oligo)
    L = width(target_msa)
    (iszero(plen) || plen > L) && return PseudoBlastHit[]
    bc = get_base_count(target_msa)

    hits = PseudoBlastHit[]
    _search_strand!(hits, _sequence_probs(String(q_oligo)), bc, L, plen, threshold, :forward)
    _search_strand!(hits, _sequence_probs(String(_ext_revcomp(q_oligo))), bc, L, plen, threshold, :reverse)

    sort!(hits, by=h -> h.identity, rev=true)
    return hits
end

function pseudoblast(
    target_msa::AbstractMSA,
    query::AbstractPrimer,
    threshold::Real=0.75,
)::Vector{PseudoBlastHit}
    return pseudoblast(target_msa, query.consensus, threshold)
end


const NestedAmpliconType = Union{
    Nothing,
    Tuple{Amplicon,Integer},
}
const NegativeMSAType = AbstractVector{<:Tuple{<:AbstractMSA,<:Real}}

"""
    construct_primers(msa::AbstractMSA; kwargs...) -> Vector{Union{Primer{Oligo},Primer{DegenOligo}}}

Construct a list of candidate primers (both forward and reverse) from an MSA based on thermodynamic, conservation, and specificity filters.

# Arguments
- `msa::AbstractMSA`: The multiple sequence alignment.
- `length_range::UnitRange{<:Integer}=17:23`: Allowed primer lengths.
- `tail_length::Integer=3`: Length of the 3' tail region.
- `head_degen_pos::Integer=5`: Maximum allowed degenerate positions in the 5' head region.
- `tail_degen_pos::Integer=0`: Maximum allowed degenerate positions in the 3' tail region.
- `slack::Real=0.02`: Minimum frequency threshold for including a base in the degenerate consensus.
- `gc_range::UnitRange{<:Integer}=40:60`: Allowed GC content percentage range.
- `tm_range::UnitRange{<:Integer}=55:60`: Allowed melting temperature (Tm) range. Candidates are rejected only when their central `Tm.quantile` interval does not overlap `tm_range`.
- `min_delta_g::Real=-5.0`: Minimum allowed free energy (ΔG) at `dg_temp`.
- `min_msadepth::Real=0.75`: Minimum sequence depth (coverage) required across the primer region.
- `max_oligo_variants::Integer=100`: Maximum number of unique sequences the degenerate primer can represent.
- `max_samples::Integer=5000`: Number of samples for Monte Carlo estimation of Tm and ΔG.
- `rng::AbstractRNG=Random.default_rng()`: Random number generator used when sampling is triggered. With an explicit non-default RNG, independent per-candidate generators are derived deterministically in candidate order, so sampled candidate values are reproducible regardless of thread scheduling; the default uses task-local generators without mutating global RNG state.
- `tm_quantile::Real=0.2`: Central quantile coverage for the variant Tm distribution used in `Tm.quantile` (`(quantile(T, α), quantile(T, 1-α))`, `α=(1-tm_quantile)/2`), not a confidence interval for the mean.
- `tm_conds=:pcr`: Thermodynamic conditions for Tm calculation.
- `dg_temp::Real=mean(tm_range)`: Temperature for ΔG calculation (for both consensus and adapter-containing sequence).
- `dg_conds=nothing`: Thermodynamic conditions for ΔG calculation. `nothing` (default) keeps SeqFold's 1 M NaCl reference; accepts a preset `Symbol`/`String` such as `:pcr` or `:std` or a `SeqFold.FoldingConditions`/`SeqFold.MeltingConditions` instance. Mutually exclusive with `dg_salt`. Current Mg²⁺ folding support in SeqFold corrects hairpin loops only; stem/bulge/internal Mg²⁺ and direct dNTP/Tris folding effects are not validated.
- `dg_salt=nothing`: Optional DNA monovalent cation concentration in mM (`50`–`1100`) for ΔG calculation; mutually exclusive with `dg_conds`.
- `dg_mode=:ensemble`: Aggregation of degenerate-variant folding energies. `:ensemble` (default) computes the effective ensemble free energy `-RT log(mean(exp(-ΔG_i/RT)))` (log-sum-exp; stable variants dominate); `:worstcase` computes `minimum(ΔG_i)` (most stable/negative variant). `min_delta_g` filters by the resulting `dg` value for the selected mode.
- `offtarget_reject_threshold::Real=0.75`: Maximum allowed average match probability for off-target binding **in the original MSA**. If a candidate primer matches another region in the MSA (outside its target interval) with an average probability greater than or equal to this threshold, it is discarded. Checks both forward and reverse complement orientations. This threshold does **not** apply to `negative_msa` alignments — each of those carries its own individual threshold.
- `adapter_pair`: Optional [`PrimerAdapters`](@ref) from `GLOBAL_ADAPTERS[]`.
- `max_dg_drop::Real=1.0`: Maximum allowed ΔG drop when adapter is appended.
- `negative_msa::Vector{Tuple{<:AbstractMSA, <:Real}}=Tuple{<:AbstractMSA, <:Real}[]`: A vector of tuples, each containing a negative alignment and its **individual** off-target reject threshold. Candidate primers are checked against each alignment using its corresponding threshold, and any primer matching with an average probability greater than or equal to that threshold is discarded.
- `nested_pair::Union{Nothing, Tuple{Amplicon, Integer}}=nothing`: An optional tuple specifying a flanking amplicon (forward/reverse pair) and an offset for nested PCR design.
  - If `nothing` or `offset == 0`, constructs primers across the entire MSA.
  - If `offset < 0`, constructs primers strictly inside the flanking pair's amplicon boundaries, shrunk by the absolute value of the offset.
  - If `offset > 0`, constructs forward primers upstream of the flanking amplicon (with the given offset) and reverse primers downstream.

# Returns
- `Vector{Union{Primer{Oligo}, Primer{DegenOligo}}}`: A list of valid candidate primers (mixed forward and reverse; non-degenerate consensus yields `Primer{Oligo}`, degenerate yields `Primer{DegenOligo}`).

See also [`best_pairs`](@ref), [`Primer`](@ref), [`consensus_degen`](@ref).
"""
function construct_primers(
    msa::AbstractMSA;
    length_range::AbstractRange{<:Integer} = 17:23,
    tail_length::Integer = 3,
    head_degen_pos::Integer = 5,
    tail_degen_pos::Integer = 0,
    slack::Real = 0.02,
    gc_range::AbstractRange{<:Real} = 40:60,
    tm_range::AbstractRange{<:Real} = 55:60,
    min_delta_g::Real = -5.0,
    min_msadepth::Real = 0.75,
    max_oligo_variants::Integer = 100,
    max_samples::Integer = 5000,
    rng::AbstractRNG = Random.default_rng(),
    tm_quantile::Real = 0.2,
    tm_conds = :pcr,
    dg_temp::Real = mean(tm_range),
    dg_conds = nothing,
    dg_salt = nothing,
    dg_mode = :ensemble,
    offtarget_reject_threshold::Real = 0.75,
    adapter_pair = GLOBAL_ADAPTERS[],
    max_dg_drop::Real = 1.0,
    negative_msa::NegativeMSAType = Tuple{MSA,Float64}[],
    nested_pair::NestedAmpliconType = nothing,
)

    0 ≤ slack < 1 || throw(ArgumentError("slack must be in [0,1)"))
    0 ≤ min_msadepth ≤ 1 || throw(ArgumentError("min_msadepth must be in [0,1]"))
    1 ≤ max_oligo_variants || throw(ArgumentError("max_oligo_variants must be at least 1"))
    head_degen_pos >= 0 || throw(ArgumentError("head_degen_pos must be non-negative"))
    tail_degen_pos >= 0 || throw(ArgumentError("tail_degen_pos must be non-negative"))
    max_samples >= 1 || throw(ArgumentError("max_samples must be at least 1"))
    0 < tm_quantile <= 1 ||
        throw(ArgumentError("tm_quantile must be in (0, 1]"))
    isfinite(dg_temp) && -50 <= dg_temp <= 150 ||
        throw(ArgumentError("dg_temp must be finite and in [-50, 150] °C"))
    (isnothing(dg_conds) || isnothing(dg_salt)) ||
        throw(ArgumentError("dg_conds and dg_salt are mutually exclusive"))
    _validate_dg_salt(dg_salt)
    _validate_dg_mode(dg_mode)
    2 ≤ minimum(length_range) ||
        throw(ArgumentError("lower bound of length_range must be ≥ 2nt"))
    0 ≤ tail_length ≤ minimum(length_range) ||
        throw(ArgumentError("tail_length must be in [0, first(length_range)]"))
    0 ≤ first(gc_range) ≤ last(gc_range) ≤ 100 ||
        throw(ArgumentError("gc_range must be in [0, 100]"))
    0 ≤ first(tm_range) ≤ last(tm_range) ≤ 100 ||
        throw(ArgumentError("tm_range must be in [0, 100]"))
    0 ≤ offtarget_reject_threshold ≤ 1 ||
        throw(ArgumentError("offtarget_reject_threshold must be in [0,1]"))

    for (_, neg_threshold) in negative_msa
        0 ≤ neg_threshold ≤ 1 ||
            throw(ArgumentError("each negative_msa threshold must be in [0,1]"))
    end

    L = length(msa)
    base_count = get_base_count(msa)
    base_var = get_base_var(msa)

    # 1. Validate nested flanking pair and generate all valid candidate intervals
    candidates = Tuple{UnitRange{Int},Bool}[]
    amp_start = 0
    amp_stop = 0
    offset = 0
    if !isnothing(nested_pair)
        flanking_pair, offset = nested_pair
        if root(flanking_pair.forward.msa) != root(msa) ||
           root(flanking_pair.reverse.msa) != root(msa)
            throw(ArgumentError("Flanking amplicon must refer to the same MSA"))
        end
        amp_start = first(flanking_pair.forward.pos)
        amp_stop = last(flanking_pair.reverse.pos)
        1 <= amp_start <= amp_stop <= L ||
            throw(ArgumentError(
                "Flanking pair positions ($amp_start:$amp_stop) are out of MSA bounds (1:$L)",
            ))
    end

    if isnothing(nested_pair) || offset == 0
        for len in length_range
            len > L && continue
            for startpos in 1:(L-len+1)
                push!(candidates, (startpos:(startpos+len-1), true))
                push!(candidates, (startpos:(startpos+len-1), false))
            end
        end
    else
        if offset < 0
            search_start = amp_start - offset
            search_end = amp_stop + offset
            if search_start > search_end
                throw(ArgumentError(
                    "Nested offset ($offset) is too large, leaving no valid region between $search_start and $search_end",
                ))
            end
            if search_start < 1 || search_end > L
                throw(ArgumentError(
                    "Nested search bounds ($search_start:$search_end) exceed MSA boundaries (1:$L)",
                ))
            end
            if search_end - search_start + 1 < minimum(length_range)
                throw(ArgumentError(
                    "Nested region length ($(search_end - search_start + 1)) is smaller than minimum primer length ($(minimum(length_range)))",
                ))
            end

            for len in length_range
                len > (search_end - search_start + 1) && continue
                for startpos in search_start:(search_end-len+1)
                    push!(candidates, (startpos:(startpos+len-1), true))
                    push!(candidates, (startpos:(startpos+len-1), false))
                end
            end
        else # offset > 0
            # Forward bounds (must end strictly before amp_start - offset)
            fwd_start = 1
            fwd_end = amp_start - offset - 1
            if fwd_end < 1
                throw(ArgumentError(
                    "Not enough space upstream of the flanking amplicon (amp_start=$amp_start) to construct outer forward primers with offset $offset",
                ))
            end
            if fwd_end - fwd_start + 1 < minimum(length_range)
                throw(ArgumentError(
                    "Not enough space upstream to construct outer forward primers. Available: $(fwd_end - fwd_start + 1)bp, Min primer length: $(minimum(length_range))",
                ))
            end

            # Reverse bounds (must start strictly after amp_stop + offset)
            rev_start = amp_stop + offset + 1
            rev_end = L
            if rev_start > L
                throw(ArgumentError(
                    "Not enough space downstream of the flanking amplicon (amp_stop=$amp_stop) to construct outer reverse primers with offset $offset",
                ))
            end
            if rev_end - rev_start + 1 < minimum(length_range)
                throw(ArgumentError(
                    "Not enough space downstream to construct outer reverse primers. Available: $(rev_end - rev_start + 1)bp, Min primer length: $(minimum(length_range))",
                ))
            end

            for len in length_range
                if len <= fwd_end - fwd_start + 1
                    for startpos in fwd_start:(fwd_end-len+1)
                        push!(candidates, (startpos:(startpos+len-1), true))
                    end
                end
                if len <= rev_end - rev_start + 1
                    for startpos in rev_start:(rev_end-len+1)
                        push!(candidates, (startpos:(startpos+len-1), false))
                    end
                end
            end
        end
    end

    # Derive independent per-candidate RNG seeds from an explicit RNG on the
    # main thread; task-local default RNG is used per worker when no explicit
    # generator was supplied.
    candidate_rng_seeds = rng isa Random.TaskLocalRNG ?
        nothing :
        [rand(rng, UInt64) for _ in eachindex(candidates)]

    # 2. Define thread-safe evaluation logic
    @views @inbounds function _evaluate(interval::UnitRange{Int}, is_forward::Bool, rng)
        len = length(interval)
        tail_len = min(tail_length, len)
        head_len = len - tail_len
        head_len < 0 && return nothing

        @inbounds for pos in interval
            depth = base_count[1, pos] + base_count[2, pos] +
                    base_count[3, pos] + base_count[4, pos]
            depth < min_msadepth && return nothing
        end

        if is_forward
            head_interval = first(interval):(first(interval)+head_len-1)
            tail_interval = (first(interval)+head_len):last(interval)
        else
            head_interval = (first(interval)+tail_len):last(interval)
            tail_interval = first(interval):(first(interval)+tail_len-1)
        end

        if head_len > 0
            head_freqs_mean = base_count[:, head_interval]
            head_freqs_var = base_var[:, head_interval]
            head_deg = 0
            for col in axes(head_freqs_mean, 2)
                deg_count = 0
                for k in 1:4
                    conf_val = head_freqs_mean[k, col] - sqrt(head_freqs_var[k, col])
                    if conf_val > slack
                        deg_count += 1
                    end
                end
                if deg_count > 1
                    head_deg += 1
                end
            end
            head_deg > head_degen_pos && return nothing
        end

        if tail_len > 0
            tail_freqs_mean = base_count[:, tail_interval]
            tail_freqs_var = base_var[:, tail_interval]
            tail_deg = 0
            for col in axes(tail_freqs_mean, 2)
                deg_count = 0
                for k in 1:4
                    conf_val = tail_freqs_mean[k, col] - sqrt(tail_freqs_var[k, col])
                    if conf_val > slack
                        deg_count += 1
                    end
                end
                if deg_count > 1
                    tail_deg += 1
                end
            end
            tail_deg > tail_degen_pos && return nothing
        end

        _cons = consensus_degen(msa, interval; slack=slack)
        hasgaps(_cons) && return nothing

        cons_str = String(parent(_cons))
        if _has_nonspecific_match(
            cons_str,
            msa,
            interval;
            min_identity=offtarget_reject_threshold,
        )
            return nothing
        end

        # Check negative MSAs for off-targets using their individual thresholds
        if !isempty(negative_msa)
            for (neg_msa, neg_threshold) in negative_msa
                if _has_nonspecific_match(
                    cons_str,
                    neg_msa,
                    nothing;
                    min_identity=neg_threshold,
                )
                    return nothing
                end
            end
        end

        gapped_cons = is_forward ? _cons : _ext_revcomp(_cons)

        cons = DegenOligo(gapped_cons)
        n_unique_oligos(cons) > max_oligo_variants && return nothing

        cons = n_unique_oligos(cons) == 1 ? Oligo(cons) : cons

        gc = _ext_gc_content(cons)
        !(first(gc_range) / 100 <= gc <= last(gc_range) / 100) && return nothing

        dg_val = _ext_dg(
            cons;
            max_samples=max_samples,
            temp=dg_temp,
            salt=dg_salt,
            conditions=dg_conds,
            mode=dg_mode,
            rng=rng,
        )
        dg_val < min_delta_g && return nothing

        Tm = _ext_tm(
            cons;
            max_samples=max_samples,
            quantile_level=tm_quantile,
            conditions=tm_conds,
            rng=rng,
        )
        (last(tm_range) < first(Tm.quantile) || last(Tm.quantile) < first(tm_range)) && return nothing

        final_dg = dg_val
        adapter_to_add = nothing

        if !isnothing(adapter_pair)
            adapter_to_add = is_forward ? adapter_pair.forward : adapter_pair.reverse
            full_oligo = adapter_to_add * cons

            final_dg = _ext_dg(
                full_oligo;
                max_samples=max_samples,
                temp=dg_temp,
                salt=dg_salt,
                conditions=dg_conds,
                mode=dg_mode,
                rng=rng,
            )

            if (final_dg - dg_val) < -max_dg_drop
                return nothing
            end
        end

        return Primer{typeof(cons)}(
            msa,
            interval,
            is_forward,
            cons,
            tail_len,
            Tm,
            final_dg,
            gc,
            slack,
            adapter_to_add,
        )
    end

    # 3. Multithreaded evaluation
    prog = _progress_bar(
        length(candidates);
        desc=rpad("Constructing primers…", 25),
        color=:white,
        barlen=10,
    )
    l = ReentrantLock()
    primers = Union{Primer{Oligo},Primer{DegenOligo}}[]

    Threads.@threads for idx in eachindex(candidates)
        interval, is_forward = candidates[idx]
        local_rng = isnothing(candidate_rng_seeds) ?
            Random.default_rng() :
            MersenneTwister(candidate_rng_seeds[idx])
        p = _evaluate(interval, is_forward, local_rng)

        lock(l)
        try
            if !isnothing(p)
                push!(primers, p)
            end
            _progress_next!(prog)
        finally
            unlock(l)
        end
    end

    return primers
end

"""
    best_pairs(primers::Vector{<:AbstractPrimer}; kwargs...) -> Vector{Amplicon}

Find the best matching amplicons (forward + reverse primer) from a single vector of mixed primers.

# Arguments
- `primers::Vector{<:AbstractPrimer}`: A list of primers containing both forward and reverse primers (e.g., output from `construct_primers`).
- `amplicon_len::AbstractRange{<:Integer}=0:9999`: Allowed range for the total amplicon length (non-negative, ordered).
- `max_tm_diff::Real=4.0`: Maximum allowed difference in mean Tm between forward and reverse primers (finite, non-negative).
- `nested_pair::Union{Nothing, Tuple{Amplicon, Int}}=nothing`: An optional tuple specifying a flanking amplicon and an offset for nested PCR design.
  - If `nothing` or `offset == 0`, performs normal pairing.
  - If `offset < 0`, only amplicons entirely inside the flanking amplicon (minus the offset margin) are considered.
  - If `offset > 0`, only amplicons with the forward primer upstream and reverse primer downstream of the flanking amplicon (plus the offset margin) are considered.
- `sortby::Symbol`: rule to sort the resulting vector (`:default`, `:tm_diff`, `:tm`, `:startpos`, `:length`).

# Returns
- `Vector{Amplicon}`: A sorted list of valid amplicons, ordered by the smallest difference in mean Tm.

See also [`construct_primers`](@ref), [`Primer`](@ref), [`Amplicon`](@ref).
"""
function best_pairs(
    primers::AbstractVector{<:AbstractPrimer};
    amplicon_len::AbstractRange{<:Integer}=0:9999,
    max_tm_diff::Real=4.0,
    nested_pair::NestedAmpliconType=nothing,
    sortby::Symbol=:default
)
    allowed_sort_symbols = (:default, :tm_diff, :tm, :startpos, :length)
    sortby in allowed_sort_symbols || throw(ArgumentError("Allowed `sortby` values: $allowed_sort_symbols"))
    isfinite(max_tm_diff) && max_tm_diff >= 0 ||
        throw(ArgumentError("max_tm_diff must be finite and non-negative"))
    first(amplicon_len) >= 0 && first(amplicon_len) <= last(amplicon_len) ||
        throw(ArgumentError("amplicon_len must be a non-negative ordered range"))

    isempty(primers) && return Amplicon[]

    # Separate forwards and reverses
    forwards = [p for p in primers if p.is_forward]
    reverses = [p for p in primers if !p.is_forward]

    (isempty(forwards) || isempty(reverses)) && return Amplicon[]

    anymsa = root(first(primers).msa)
    all(root(p.msa) == anymsa for p in primers) ||
        throw(ArgumentError("All primers must refer to the same MSA"))

    L = length(anymsa)
    use_nested = false
    nested_amp_start = 0
    nested_amp_stop = 0
    nested_offset = 0

    if !isnothing(nested_pair)
        flanking_amp, offset = nested_pair

        if root(flanking_amp.forward.msa) != anymsa ||
           root(flanking_amp.reverse.msa) != anymsa
            throw(ArgumentError("Flanking amplicon must refer to the same MSA as the primers"))
        end

        nested_amp_start = first(flanking_amp.forward.pos)
        nested_amp_stop = last(flanking_amp.reverse.pos)
        nested_offset = offset

        1 <= nested_amp_start <= nested_amp_stop <= L ||
            throw(ArgumentError(
                "Flanking pair positions ($nested_amp_start:$nested_amp_stop) are out of MSA bounds (1:$L)",
            ))

        if nested_offset < 0
            valid_start = nested_amp_start - nested_offset
            valid_end = nested_amp_stop + nested_offset

            valid_start > valid_end &&
                throw(ArgumentError(
                    "Nested offset ($nested_offset) is too large, leaving no valid region between $valid_start and $valid_end",
                ))
            (valid_start < 1 || valid_end > L) &&
                throw(ArgumentError(
                    "Nested search bounds ($valid_start:$valid_end) exceed MSA boundaries (1:$L)",
                ))

            if minimum(amplicon_len) > valid_end - valid_start + 1
                throw(ArgumentError(
                    "Specified minimum amplicon length ($(minimum(amplicon_len))) is larger than the available nested region ($(valid_end - valid_start + 1)bp)",
                ))
            end
        elseif nested_offset > 0
            min_theoretical_amplicon = (nested_amp_stop + nested_offset + 1) -
                                       (nested_amp_start - nested_offset - 1) +
                                       1
            if maximum(amplicon_len) < min_theoretical_amplicon
                throw(ArgumentError(
                    "Specified amplicon_len max ($(maximum(amplicon_len))) is smaller than the minimum possible outer amplicon length ($min_theoretical_amplicon)",
                ))
            end
        end

        use_nested = true
    end

    pairs = Amplicon[]

    total_comparisons = length(forwards) * length(reverses)
    prog = _progress_bar(
        length(forwards);
        desc=rpad("Paring…", 20),
        barlen=10,
        enabled=(total_comparisons > 10000),
    )
    for f in forwards
        for r in reverses
            if last(f.pos) >= first(r.pos)
                # overlapping primers
                continue
            end
            if max_tm_diff < abs(f.tm.mean - r.tm.mean)
                # too big melting T difference
                continue
            end

            amplicon = last(r.pos) - first(f.pos) + 1
            if !(amplicon in amplicon_len)
                continue
            end

            if use_nested
                if nested_offset < 0
                    if first(f.pos) < nested_amp_start - nested_offset ||
                       last(r.pos) > nested_amp_stop + nested_offset
                        continue
                    end
                elseif nested_offset > 0
                    if last(f.pos) >= nested_amp_start - nested_offset ||
                       first(r.pos) <= nested_amp_stop + nested_offset
                        continue
                    end
                end
            end

            push!(pairs, Amplicon(f, r))
        end
        _progress_next!(prog)
    end

    if sortby == :default || sortby == :tm_diff
        sort!(pairs; by = a -> abs(a.forward.tm.mean - a.reverse.tm.mean))
    elseif sortby == :tm
        sort!(pairs; by = a -> (a.forward.tm.mean + a.reverse.tm.mean) / 2)
    elseif sortby == :startpos
        sort!(pairs; by = a -> first(a.forward.pos))
    elseif sortby == :length
        sort!(pairs; by = a -> last(a.reverse.pos) - first(a.forward.pos) + 1)
    end
    return pairs
end

"""
    construct_nested_primers(msa::AbstractMSA; kwargs...) -> Vector{NestedAmplicon}

Construct complete two-round (nested) PCR designs for an MSA: an outer flanking
outer amplicon plus the best inner pair strictly inside its amplicon.

# Arguments
- `msa::AbstractMSA`: The multiple sequence alignment.
- `inner_margin::Integer=3`: Number of bases to trim from each side of the outer
  amplicon before searching for inner primers (must be non-negative).
- `max_outer_pairs::Integer=5`: Maximum number of outer pairs to consider when
  constructing outer pairs automatically.
- `outer_pair=nothing`: Optional ready-made external flanking pair. When given,
  outer construction/pairing is skipped.
- `outer_construct_kwargs::NamedTuple=(;)`: Keyword arguments passed to
  [`construct_primers`](@ref) for the outer pair.
- `outer_pair_kwargs::NamedTuple=(;)`: Keyword arguments passed to
  [`best_pairs`](@ref) for the outer pair.
- `inner_construct_kwargs::NamedTuple=(;)`: Keyword arguments passed to
  [`construct_primers`](@ref) for inner candidates (`nested_pair` is set
  internally and must not be supplied).
- `inner_pair_kwargs::NamedTuple=(;)`: Keyword arguments passed to
  [`best_pairs`](@ref) for inner pairs (`nested_pair` and `sortby` are set
  internally and must not be supplied).
- `sortby::Symbol=:tm`: Sorting rule for both outer and inner pairs.

# Returns
- `Vector{NestedAmplicon}`: One design per eligible outer pair (best inner
  pair), ordered by the outer pair order. Outer pairs with no room for an inner
  primer under `inner_margin` or with no valid inner pair are skipped; if none
  remain, returns an empty vector.

See also [`NestedAmplicon`](@ref), [`construct_primers`](@ref),
[`best_pairs`](@ref), [`Primer`](@ref).
"""
function construct_nested_primers(
    msa::AbstractMSA;
    inner_margin::Integer = 3,
    max_outer_pairs::Integer = 5,
    outer_pair = nothing,
    outer_construct_kwargs::NamedTuple = (;),
    outer_pair_kwargs::NamedTuple = (;),
    inner_construct_kwargs::NamedTuple = (;),
    inner_pair_kwargs::NamedTuple = (;),
    sortby::Symbol = :tm,
)
    inner_margin >= 0 || throw(ArgumentError("inner_margin must be non-negative"))
    max_outer_pairs >= 1 || throw(ArgumentError("max_outer_pairs must be at least 1"))
    allowed_sort_symbols = (:default, :tm_diff, :tm, :startpos, :length)
    sortby in allowed_sort_symbols ||
        throw(ArgumentError("Allowed `sortby` values: $allowed_sort_symbols"))

    outer_amps = Amplicon[]

    if isnothing(outer_pair)
        outer_primers = construct_primers(msa; outer_construct_kwargs...)
        outer_kw = merge(outer_pair_kwargs, (; sortby = sortby))
        auto_amps = best_pairs(outer_primers; outer_kw...)
        n_outer = min(length(auto_amps), Int(max_outer_pairs))
        for k in 1:n_outer
            push!(outer_amps, auto_amps[k])
        end
    else
        outer_pair isa Amplicon ||
            throw(ArgumentError("outer_pair must be an Amplicon"))
        fwd = outer_pair.forward
        rev = outer_pair.reverse
        (fwd isa AbstractPrimer && rev isa AbstractPrimer) ||
            throw(ArgumentError("outer_pair must contain two primers"))
        fwd.is_forward || throw(ArgumentError("outer_pair forward primer must be forward"))
        rev.is_forward && throw(ArgumentError("outer_pair reverse primer must be reverse"))
        if root(fwd.msa) != root(msa) || root(rev.msa) != root(msa)
            throw(ArgumentError("outer_pair must refer to the same MSA"))
        end
        L = width(msa)
        1 <= first(fwd.pos) <= last(fwd.pos) < first(rev.pos) <= last(rev.pos) <= L ||
            throw(ArgumentError("outer_pair positions must form a valid flanking amplicon within 1:$L"))
        push!(outer_amps, outer_pair)
    end

    isempty(outer_amps) && return NestedAmplicon[]

    results = NestedAmplicon[]
    min_inner_len = minimum(get(inner_construct_kwargs, :length_range, 17:23))
    for outer in outer_amps
        amp_start = first(outer.forward.pos)
        amp_stop = last(outer.reverse.pos)
        search_start = amp_start + inner_margin
        search_end = amp_stop - inner_margin
        if search_start > search_end || search_end - search_start + 1 < min_inner_len
            continue
        end

        inner_construct_kw = merge(
            inner_construct_kwargs,
            (; nested_pair = (outer, -inner_margin)),
        )
        inner_primers = construct_primers(msa; inner_construct_kw...)
        isempty(inner_primers) && continue

        inner_pair_kw = merge(
            inner_pair_kwargs,
            (; nested_pair = (outer, -inner_margin), sortby = sortby),
        )
        inner_best = best_pairs(inner_primers; inner_pair_kw...)
        isempty(inner_best) && continue

        push!(results, NestedAmplicon(outer, inner_best[1]))
    end
    return results
end

"""
    DifferentialSite

A design-time differential site: two alternative [`DifferentialPrimer`](@ref)
reagents occupying the same or strongly overlapping MSA coordinates, with
matching orientation, that are scored as preferring the chosen subset and the
remaining sequences respectively. It is a site object rather than a PCR
reaction.

Fields:
- `subset_primer`, `other_primer`: `DifferentialPrimer` alternatives carrying
  their underlying primer, target/other indices, binding and cross-binding
  scores (see [`DifferentialPrimer`](@ref) for the scoring heuristic).
- `discrimination`: `min(subset_primer.discrimination,
  other_primer.discrimination)` — the smaller of the two target-over-cross
  binding advantages, so the score is limited by the weaker direction.

`discrimination` inherits the heuristic limits of [`DifferentialPrimer`](@ref):
it is a difference of mean sequence-compatibility scores, not a probability of
selective amplification in either direction.
"""
struct DifferentialSite{S<:DifferentialPrimer,O<:DifferentialPrimer}
    subset_primer::S
    other_primer::O
    discrimination::Float64
end

"""
    DifferentialAmplicon

A differential PCR design containing two alternative reactions:
- `subset`: [`Amplicon`](@ref) for the chosen subset;
- `other`: alternative `Amplicon` for the remaining sequences;
- `forward_site`, `reverse_site`: the underlying [`DifferentialSite`](@ref)s.
- `subset_binding`, `subset_cross_binding`: reaction-level binding scores of
  the `subset` reaction on the subset and other groups respectively.
- `other_binding`, `other_cross_binding`: the same for the `other` reaction
  (target group first, cross group second).

Reaction-level binding fields use the bottleneck score `min(forward_binding,
reverse_binding)` per row, then average over the group's rows, using the
per-row compatibility scores of [`DifferentialPrimer`](@ref). `discrimination`
is `min(forward_site.discrimination, reverse_site.discrimination,
subset_binding - subset_cross_binding, other_binding - other_cross_binding)`:
the minimum over both sites and both reaction-level target-over-cross
advantages.

As with [`DifferentialPrimer`](@ref), these are sequence-compatibility
heuristic scores — not nearest-neighbor mismatch thermodynamics, 3'-end
mismatch sensitivity, elongation efficiency, or amplification probabilities.
A value such as `0.8` is a difference of mean compatibility scores, not `80%`
selective amplification.
"""
struct DifferentialAmplicon{S<:Amplicon,O<:Amplicon,F<:DifferentialSite,R<:DifferentialSite} <: AbstractAmplicon
    subset::S
    other::O
    forward_site::F
    reverse_site::R
    subset_binding::Float64
    subset_cross_binding::Float64
    other_binding::Float64
    other_cross_binding::Float64
    discrimination::Float64
end

"""
    NestedDifferentialAmplicon

A two-round nested differential design: an outer [`DifferentialAmplicon`](@ref)
and an inner differential design lying inside its amplicon.

No score is computed for the pair as a whole: `outer.discrimination` and
`inner.discrimination` are the independent heuristic scores of each round
(see [`DifferentialAmplicon`](@ref)). Nesting does not combine them into a
joint selectivity or amplification probability.
"""
struct NestedDifferentialAmplicon{O<:DifferentialAmplicon,I<:DifferentialAmplicon} <: AbstractNestedAmplicon
    outer::O
    inner::I
end

const _DIFF_BASE_MASK = let
    masks = Dict{Char, UInt8}()
    for (code, bases) in IUPAC_B2V
        mask = UInt8(0)
        for (idx, base) in enumerate(NON_DEGEN_BASES)
            base in bases && (mask |= UInt8(1) << (idx - 1))
        end
        masks[code] = mask
    end
    masks
end

@inline _diff_base_mask(c::Char) = get(_DIFF_BASE_MASK, c, UInt8(0))
@inline _diff_complement_char(c::Char) = Char(DNA_COMP_TABLE_DEG[UInt8(c) + 0x01])

function _differential_subset_indices(msa::AbstractMSA, subset)
    n = nseqs(msa)
    indices = if subset isa AbstractVector{Bool}
        length(subset) == n ||
            throw(ArgumentError("subset mask length must equal nseqs(msa)=$n"))
        [i for i in 1:n if subset[i]]
    elseif subset isa AbstractVector{<:Integer}
        idx = Int[Int(i) for i in subset]
        all(i -> 1 <= i <= n, idx) ||
            throw(ArgumentError("subset indices must be in 1:$n"))
        length(unique(idx)) == length(idx) ||
            throw(ArgumentError("subset indices must be unique"))
        sort(idx)
    else
        throw(ArgumentError("subset must be a vector of sequence indices or a Bool mask"))
    end
    isempty(indices) && throw(ArgumentError("subset must be non-empty"))
    length(indices) < n || throw(ArgumentError("subset must not contain all sequences"))
    return indices, setdiff(1:n, indices)
end

function _differential_group_msa(msa::AbstractMSA, indices::Vector{Int})
    seqs = [getsequence(msa, i) for i in indices]
    return MSA(seqs; bootstrap = bval(msa), seed = root(msa).seed)
end

function _rebase_primer(msa::AbstractMSA, p::Primer{T}) where {T<:Union{Oligo,DegenOligo}}
    return Primer{T}(
        msa,
        p.pos,
        p.is_forward,
        p.consensus,
        p.tail_length,
        p.tm,
        p.dg,
        p.gc,
        p.slack,
        p.adapter,
    )
end

# Positional IUPAC match probability: dot product of the two codes' uniform
# base distributions (see the `DifferentialPrimer` docstring). Heuristic
# sequence-compatibility score, not mismatch thermodynamics.
@inline function _diff_match_prob(c1::Char, c2::Char)::Float64
    p1 = _iupac_probs(c1)
    p2 = _iupac_probs(c2)
    return p1[1] * p2[1] + p1[2] * p2[2] + p1[3] * p2[3] + p1[4] * p2[4]
end

# Mean positional match probability of `primer` against one MSA row over its
# primer length. Reverse primers compare the complement of the row character
# in reverse position order; row gaps contribute 0 to the numerator.
function _diff_row_binding(primer::AbstractPrimer, row::AbstractString)::Float64
    pseq = String(primer.consensus)
    n = length(pseq)
    n == length(primer.pos) ||
        throw(ArgumentError("Primer consensus length must match its MSA interval"))
    total = 0.0
    forward = primer.is_forward
    start = first(primer.pos)
    stop = last(primer.pos)
    @inbounds for j in 1:n
        col = forward ? start + j - 1 : stop - j + 1
        rc = row[col]
        rc == '-' && continue
        target = forward ? rc : _diff_complement_char(rc)
        total += _diff_match_prob(pseq[j], target)
    end
    return total / n
end

# Mean `_diff_row_binding` over the rows in `indices` (0.0 if empty).
function _diff_group_binding(
    primer::AbstractPrimer,
    rows::Vector{String},
    indices::Vector{Int},
)::Float64
    isempty(indices) && return 0.0
    total = 0.0
    @inbounds for i in indices
        total += _diff_row_binding(primer, rows[i])
    end
    return total / length(indices)
end

# Mean per-row bottleneck `min(forward_binding, reverse_binding)` over the
# rows in `indices` (0.0 if empty).
function _diff_pair_group_binding(
    amplicon::Amplicon,
    rows::Vector{String},
    indices::Vector{Int},
)::Float64
    isempty(indices) && return 0.0
    total = 0.0
    @inbounds for i in indices
        row = rows[i]
        f_bind = _diff_row_binding(amplicon.forward, row)
        r_bind = _diff_row_binding(amplicon.reverse, row)
        total += min(f_bind, r_bind)
    end
    return total / length(indices)
end

function _diff_exclusive_positions(pS::AbstractPrimer, pO::AbstractPrimer)::Int
    pseqS = String(pS.consensus)
    pseqO = String(pO.consensus)
    ov_start = max(first(pS.pos), first(pO.pos))
    ov_end = min(last(pS.pos), last(pO.pos))
    ov_end < ov_start && return 0
    count = 0
    @inbounds for col in ov_start:ov_end
        cS = pS.is_forward ?
             _diff_base_mask(pseqS[col - first(pS.pos) + 1]) :
             _diff_base_mask(_diff_complement_char(pseqS[last(pS.pos) - col + 1]))
        cO = pO.is_forward ?
             _diff_base_mask(pseqO[col - first(pO.pos) + 1]) :
             _diff_base_mask(_diff_complement_char(pseqO[last(pO.pos) - col + 1]))
        iszero(cS & cO) && (count += 1)
    end
    return count
end

"""
    construct_differential_primers(msa::AbstractMSA, subset; kwargs...) -> Vector{DifferentialSite}

Find pairs of alternative primers at the same or strongly overlapping MSA
coordinates that are scored as preferring the selected `subset` versus the
remaining sequences.

`subset` is a vector of 1-based sequence indices or a `Bool` mask; it must be
non-empty and must not cover all sequences.

Differential-specific keyword arguments:
- `min_overlap::Real=0.8`: minimum overlap fraction relative to the longer primer.
- `max_length_diff::Integer=3`: maximum allowed primer length difference.
- `max_tm_diff::Real=4.0`, `max_dg_diff::Real=2.0`, `max_gc_diff::Real=0.1`: maximum
  thermodynamic/GC differences between the two alternative primers.
- `min_binding::Real=0.75`: minimum mean target binding score for each primer
  (see "Scoring" below).
- `min_discrimination::Real=0.05`: minimum target-minus-cross binding advantage
  required in both directions.
- `min_exclusive_positions::Integer=1`: minimum number of overlapping columns where
  the allowed IUPAC base sets of the two primers are disjoint.
- `sortby::Symbol=:discrimination`: `:discrimination`, `:tm_diff`, `:startpos`, or
  `:length`.
- `subset_construct_kwargs`, `other_construct_kwargs`: `NamedTuple` overrides for
  `construct_primers` when building subset/other candidates; shared `construct_primers`
  keywords may be passed directly as keyword arguments.

# Scoring

Each returned [`DifferentialSite`](@ref) carries the heuristic
sequence-compatibility scores of [`DifferentialPrimer`](@ref): per-primer
`target_binding` / `cross_binding` are group means of per-row positional IUPAC
match probabilities, and `discrimination` is their difference (the site score
is the minimum of the two directions' differences). `min_binding` and
`min_discrimination` are thresholds on these scores, not calibrated
amplification-success probabilities; the scores do not model nearest-neighbor
mismatch thermodynamics, 3'-end mismatch sensitivity, or elongation efficiency.
`sortby=:discrimination` ranks by this heuristic advantage, not by an
expected success rate. Validation on independent MSA/assay datasets is
planned with issue #45 (https://github.com/phlaster/DePPA.jl/issues/45).

See also [`DifferentialSite`](@ref), [`construct_differential_amplicons`](@ref),
[`construct_nested_differential_primers`](@ref).
"""
function construct_differential_primers(
    msa::AbstractMSA,
    subset;
    min_overlap::Real = 0.8,
    max_length_diff::Integer = 3,
    max_tm_diff::Real = 4.0,
    max_dg_diff::Real = 2.0,
    max_gc_diff::Real = 0.1,
    min_binding::Real = 0.75,
    min_discrimination::Real = 0.05,
    min_exclusive_positions::Integer = 1,
    sortby::Symbol = :discrimination,
    subset_construct_kwargs::NamedTuple = (;),
    other_construct_kwargs::NamedTuple = (;),
    kwargs...
)
    0 < min_overlap <= 1 || throw(ArgumentError("min_overlap must be in (0, 1]"))
    max_length_diff >= 0 || throw(ArgumentError("max_length_diff must be non-negative"))
    isfinite(max_tm_diff) && max_tm_diff >= 0 ||
        throw(ArgumentError("max_tm_diff must be finite and non-negative"))
    isfinite(max_dg_diff) && max_dg_diff >= 0 ||
        throw(ArgumentError("max_dg_diff must be finite and non-negative"))
    isfinite(max_gc_diff) && max_gc_diff >= 0 ||
        throw(ArgumentError("max_gc_diff must be finite and non-negative"))
    0 <= min_binding <= 1 || throw(ArgumentError("min_binding must be in [0,1]"))
    isfinite(min_discrimination) && min_discrimination >= 0 ||
        throw(ArgumentError("min_discrimination must be finite and non-negative"))
    min_exclusive_positions >= 1 ||
        throw(ArgumentError("min_exclusive_positions must be at least 1"))
    allowed_sort_symbols = (:discrimination, :tm_diff, :startpos, :length)
    sortby in allowed_sort_symbols ||
        throw(ArgumentError("Allowed `sortby` values: $allowed_sort_symbols"))

    subset_indices, other_indices = _differential_subset_indices(msa, subset)
    shared_kw = (; kwargs...)
    msa_subset = _differential_group_msa(msa, subset_indices)
    msa_other = _differential_group_msa(msa, other_indices)
    sub_kw = merge(shared_kw, subset_construct_kwargs)
    oth_kw = merge(shared_kw, other_construct_kwargs)
    primers_subset = construct_primers(msa_subset; sub_kw...)
    primers_other = construct_primers(msa_other; oth_kw...)
    (isempty(primers_subset) || isempty(primers_other)) &&
        return DifferentialSite[]

    subset_candidates = [_rebase_primer(msa, p) for p in primers_subset]
    other_candidates = [_rebase_primer(msa, p) for p in primers_other]
    rows = String[String(getsequence(msa, i)) for i in 1:nseqs(msa)]
    results = DifferentialSite[]

    for pS in subset_candidates, pO in other_candidates
        pS.is_forward == pO.is_forward || continue
        lenS = length(pS.pos)
        lenO = length(pO.pos)
        abs(lenS - lenO) <= max_length_diff || continue
        ov_start = max(first(pS.pos), first(pO.pos))
        ov_end = min(last(pS.pos), last(pO.pos))
        ov_len = ov_end >= ov_start ? ov_end - ov_start + 1 : 0
        ov_len / max(lenS, lenO) >= min_overlap || continue
        abs(pS.tm.mean - pO.tm.mean) <= max_tm_diff || continue
        abs(pS.dg - pO.dg) <= max_dg_diff || continue
        abs(pS.gc - pO.gc) <= max_gc_diff || continue
        _diff_exclusive_positions(pS, pO) >= min_exclusive_positions || continue

        s_bind = _diff_group_binding(pS, rows, subset_indices)
        s_cross = _diff_group_binding(pS, rows, other_indices)
        o_bind = _diff_group_binding(pO, rows, other_indices)
        o_cross = _diff_group_binding(pO, rows, subset_indices)
        (s_bind >= min_binding && o_bind >= min_binding) || continue
        s_adv = s_bind - s_cross
        o_adv = o_bind - o_cross
        (s_adv >= min_discrimination && o_adv >= min_discrimination) || continue

        dS = DifferentialPrimer(
            pS, subset_indices, other_indices, s_bind, s_cross, s_adv,
        )
        dO = DifferentialPrimer(
            pO, other_indices, subset_indices, o_bind, o_cross, o_adv,
        )
        push!(results, DifferentialSite(dS, dO, min(s_adv, o_adv)))
    end

    if sortby === :discrimination
        sort!(results; by = d -> d.discrimination, rev = true)
    elseif sortby === :tm_diff
        sort!(results; by = d -> abs(d.subset_primer.tm.mean - d.other_primer.tm.mean))
    elseif sortby === :startpos
        sort!(results; by = d -> first(d.subset_primer.pos))
    elseif sortby === :length
        sort!(results; by = d -> length(d.subset_primer.pos))
    end
    return results
end

"""
    construct_differential_amplicons(sites::AbstractVector{<:DifferentialSite}; kwargs...)
    construct_differential_amplicons(msa::AbstractMSA, subset; site_kwargs=(;), kwargs...)

Assemble forward and reverse differential sites into complete differential
amplicons, preserving both subset and other alternative reactions at matching
amplicon geometry.

Keyword arguments: `amplicon_len::AbstractRange{<:Integer}=0:9999`,
`max_tm_diff::Real=4.0`, `min_binding::Real=0.75`, `min_discrimination::Real=0.05`,
`sortby::Symbol=:discrimination` (`:discrimination`, `:tm_diff`, `:amplicon`,
`:startpos`). For the `MSA`+`subset` convenience form, `site_kwargs` is forwarded to
[`construct_differential_primers`](@ref).

# Scoring (heuristic)

Reaction-level `*_binding` / `*_cross_binding` fields are per-row bottleneck
scores `min(forward, reverse)` averaged over each group, and each returned
[`DifferentialAmplicon`](@ref) `discrimination` is the minimum of the two site
scores and the two reaction-level target-over-cross advantages. These are the
same sequence-compatibility heuristic scores as [`DifferentialPrimer`](@ref):
they do not model nearest-neighbor mismatch thermodynamics, 3'-end mismatch
sensitivity, elongation efficiency, or amplification probability, and
`min_binding` / `min_discrimination` are ranking/filter thresholds, not
calibrated success probabilities. Validation on independent MSA/assay
datasets is planned with issue #45
(https://github.com/phlaster/DePPA.jl/issues/45).
"""
function construct_differential_amplicons(
    sites::AbstractVector{<:DifferentialSite};
    amplicon_len::AbstractRange{<:Integer} = 0:9999,
    max_tm_diff::Real = 4.0,
    min_binding::Real = 0.75,
    min_discrimination::Real = 0.05,
    sortby::Symbol = :discrimination,
)
    allowed_sort_symbols = (:discrimination, :tm_diff, :amplicon, :startpos)
    sortby in allowed_sort_symbols ||
        throw(ArgumentError("Allowed `sortby` values: $allowed_sort_symbols"))
    isfinite(max_tm_diff) && max_tm_diff >= 0 ||
        throw(ArgumentError("max_tm_diff must be finite and non-negative"))
    0 <= min_binding <= 1 || throw(ArgumentError("min_binding must be in [0,1]"))
    isfinite(min_discrimination) && min_discrimination >= 0 ||
        throw(ArgumentError("min_discrimination must be finite and non-negative"))
    first(amplicon_len) >= 0 && first(amplicon_len) <= last(amplicon_len) ||
        throw(ArgumentError("amplicon_len must be a non-negative ordered range"))
    all(d -> d.subset_primer.is_forward == d.other_primer.is_forward, sites) ||
        throw(ArgumentError("Differential site primers must share orientation"))

    forwards = [d for d in sites if d.subset_primer.is_forward]
    reverses = [d for d in sites if !d.subset_primer.is_forward]
    (isempty(forwards) || isempty(reverses)) && return DifferentialAmplicon[]

    first_site = first(sites)
    subset_indices = first_site.subset_primer.target_indices
    other_indices = first_site.subset_primer.other_indices
    all(
        s -> s.subset_primer.target_indices == subset_indices &&
             s.subset_primer.other_indices == other_indices,
        sites,
    ) || throw(ArgumentError("All differential sites must use the same subset indices"))
    msa = root(first_site.subset_primer.msa)
    all(s -> root(s.subset_primer.msa) == msa && root(s.other_primer.msa) == msa, sites) ||
        throw(ArgumentError("All differential sites must refer to the same MSA"))
    rows = String[String(getsequence(msa, i)) for i in 1:nseqs(msa)]

    pairs = DifferentialAmplicon[]
    for f in forwards, r in reverses
        fs, fo = f.subset_primer, f.other_primer
        rs, ro = r.subset_primer, r.other_primer
        last(fs.pos) < first(rs.pos) && last(fo.pos) < first(ro.pos) || continue
        amp_s = last(rs.pos) - first(fs.pos) + 1
        amp_o = last(ro.pos) - first(fo.pos) + 1
        (amp_s in amplicon_len && amp_o in amplicon_len) || continue
        abs(fs.tm.mean - rs.tm.mean) <= max_tm_diff || continue
        abs(fo.tm.mean - ro.tm.mean) <= max_tm_diff || continue

        subset_amp = Amplicon(fs, rs)
        other_amp = Amplicon(fo, ro)
        s_pair_bind = _diff_pair_group_binding(subset_amp, rows, subset_indices)
        s_pair_cross = _diff_pair_group_binding(subset_amp, rows, other_indices)
        o_pair_bind = _diff_pair_group_binding(other_amp, rows, other_indices)
        o_pair_cross = _diff_pair_group_binding(other_amp, rows, subset_indices)
        (s_pair_bind >= min_binding && o_pair_bind >= min_binding) || continue
        s_pair_adv = s_pair_bind - s_pair_cross
        o_pair_adv = o_pair_bind - o_pair_cross
        (s_pair_adv >= min_discrimination && o_pair_adv >= min_discrimination) || continue

        push!(pairs, DifferentialAmplicon(
            subset_amp,
            other_amp,
            f,
            r,
            s_pair_bind,
            s_pair_cross,
            o_pair_bind,
            o_pair_cross,
            min(f.discrimination, r.discrimination, s_pair_adv, o_pair_adv),
        ))
    end

    if sortby === :discrimination
        sort!(pairs; by = d -> d.discrimination, rev = true)
    elseif sortby === :tm_diff
        sort!(pairs; by = d -> abs(d.subset.forward.tm.mean - d.subset.reverse.tm.mean) +
                                abs(d.other.forward.tm.mean - d.other.reverse.tm.mean))
    elseif sortby === :amplicon
        sort!(pairs; by = d -> last(d.subset.reverse.pos) - first(d.subset.forward.pos) + 1)
    elseif sortby === :startpos
        sort!(pairs; by = d -> first(d.subset.forward.pos))
    end
    return pairs
end

function construct_differential_amplicons(
    msa::AbstractMSA,
    subset;
    site_kwargs::NamedTuple = (;),
    kwargs...
)
    sites = construct_differential_primers(msa, subset; site_kwargs...)
    return construct_differential_amplicons(sites; kwargs...)
end

"""
    construct_nested_differential_primers(msa::AbstractMSA, subset; kwargs...)

Build two-round nested differential designs by selecting outer differential pairs
and matching inner differential pairs that lie inside the outer amplicon with
`inner_margin` bases separating them from the outer primer ends.

Keyword arguments: `inner_margin::Integer=3`, `max_outer_pairs::Integer=5`,
`sortby::Symbol=:discrimination`, `site_kwargs::NamedTuple=(;)`,
`outer_pair_kwargs::NamedTuple=(;)`, `inner_pair_kwargs::NamedTuple=(;)`.

`sortby` is forwarded to both rounds' `construct_differential_amplicons`
calls. No new score is computed: each returned
[`NestedDifferentialAmplicon`](@ref) carries the independent heuristic
`discrimination` scores of its outer and inner [`DifferentialAmplicon`](@ref)s
(see [`DifferentialPrimer`](@ref) for the scoring heuristic and its limits).
Combining the two rounds into a joint selectivity or amplification probability
is not supported by the score.
"""
function construct_nested_differential_primers(
    msa::AbstractMSA,
    subset;
    inner_margin::Integer = 3,
    max_outer_pairs::Integer = 5,
    sortby::Symbol = :discrimination,
    site_kwargs::NamedTuple = (;),
    outer_pair_kwargs::NamedTuple = (;),
    inner_pair_kwargs::NamedTuple = (;),
)
    inner_margin >= 0 || throw(ArgumentError("inner_margin must be non-negative"))
    max_outer_pairs >= 1 || throw(ArgumentError("max_outer_pairs must be at least 1"))

    sites = construct_differential_primers(msa, subset; site_kwargs...)
    isempty(sites) && return NestedDifferentialAmplicon[]
    outer_kw = merge(outer_pair_kwargs, (; sortby = sortby))
    inner_kw = merge(inner_pair_kwargs, (; sortby = sortby))
    outer_amplicons = construct_differential_amplicons(sites; outer_kw...)
    inner_amplicons = construct_differential_amplicons(sites; inner_kw...)
    (isempty(outer_amplicons) || isempty(inner_amplicons)) &&
        return NestedDifferentialAmplicon[]

    results = NestedDifferentialAmplicon[]
    for outer in outer_amplicons[1:min(length(outer_amplicons), Int(max_outer_pairs))]
        left = max(last(outer.subset.forward.pos), last(outer.other.forward.pos)) +
               inner_margin + 1
        right = min(first(outer.subset.reverse.pos), first(outer.other.reverse.pos)) -
                inner_margin - 1
        left <= right || continue
        inner = nothing
        for candidate in inner_amplicons
            ok = first(candidate.subset.forward.pos) >= left &&
                 last(candidate.subset.reverse.pos) <= right &&
                 first(candidate.other.forward.pos) >= left &&
                 last(candidate.other.reverse.pos) <= right
            if ok
                inner = candidate
                break
            end
        end
        isnothing(inner) && continue
        push!(results, NestedDifferentialAmplicon(outer, inner))
    end
    return results
end

function Base.convert(::Type{Primer{T1}}, p::Primer{T2})::Primer{T1} where {T1<:Union{Oligo,DegenOligo},T2<:Union{Oligo,DegenOligo}}
    T2 === T1 && return p
    return Primer{T1}(
        p.msa,
        p.pos,
        p.is_forward,
        convert(T1, p.consensus),
        p.tail_length,
        p.tm,
        p.dg,
        p.gc,
        p.slack,
        p.adapter,
    )
end


include("show_primers.jl")
include("export_primers.jl")

end # module