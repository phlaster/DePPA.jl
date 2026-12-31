module SeqFoldExt

using Random
using Statistics

using SeqFold

using DePPA.Oligos
using DePPA.Primers

"""
    SeqFold.revcomp(oligo::T) where T <: AbstractOligo -> T

Return the reverse complement of an [`AbstractOligo`](@ref).

Delegates to `SeqFold.revcomp` for the underlying string representation, using
[`Oligos.DNA_COMP_TABLE_DEG`](@ref) for fast, degenerate-aware complementation.

See also [`SeqFold.complement`](@ref), [`SeqFold.tm`](@ref).
"""
SeqFold.revcomp(oligo::T) where T <: AbstractOligo = T(SeqFold.revcomp(String(oligo); table=Oligos.DNA_COMP_TABLE_DEG), "Reverse complement of " * description(oligo))

"""
    SeqFold.complement(oligo::T) where T <: AbstractOligo -> T

Return the complement of an [`AbstractOligo`](@ref).

Delegates to `SeqFold.complement` for the underlying string representation, using
[`Oligos.DNA_COMP_TABLE_DEG`](@ref) for fast, degenerate-aware complementation.

See also [`SeqFold.revcomp`](@ref).
"""
SeqFold.complement(oligo::T) where T <: AbstractOligo = T(SeqFold.complement(String(oligo); table=Oligos.DNA_COMP_TABLE_DEG), "Complement of " * description(oligo))

"""
    SeqFold.gc_content(oligo::AbstractOligo) -> Float64

Calculate the GC content of an [`AbstractOligo`](@ref) as a fraction between 0.0 and 1.0.

For gapped oligomers, delegate to the parent sequence. For degenerate bases, use the
expected GC content from [`Oligos.IUPAC_GC_CONTENT`](@ref).

See also [`SeqFold.complement`](@ref).
"""
function SeqFold.gc_content(oligo::AbstractOligo)::Float64
    hasgaps(oligo) && return SeqFold.gc_content(parent(oligo))
    isempty(oligo) && return NaN
    total_gc = sum(get(Oligos.IUPAC_GC_CONTENT, c, 0.5) for c in oligo, init=0.0)
    return total_gc / length(oligo)
end

"""
    logsumexp(x::Vector{T}) -> T

Compute the logarithm of the sum of exponentials of the elements in `x` in a numerically stable way.
"""
function logsumexp(x::Vector{T}) where T
    m = maximum(x)
    isinf(m) && return m
    s = sum(exp(val - m) for val in x, init=zero(T))
    return m + log(s)
end

"""
    SeqFold.dg(oligo::AbstractOligo; temp::Real=37.0, max_samples::Int=1000, mode::Symbol=:ensemble, salt=nothing, conditions=nothing, rng::AbstractRNG=Random.default_rng()) -> Float64

Compute the minimum free energy (ΔG, kcal/mol⁻¹) of an [`AbstractOligo`](@ref) at a specified temperature.

For degenerate oligomers, calculate the free energy by sampling or enumerating all unique
non-degenerate variants and aggregating them with `mode`.

# Arguments
- `oligo::AbstractOligo`: The oligomer to fold.
- `temp::Real=37.0`: The temperature (°C) at which to perform the folding.
- `max_samples::Int=1000`: Maximum number of variants to sample if the total number exceeds this limit.
- `mode::Symbol=:ensemble`: Aggregation mode for degenerate oligomers.
  `:ensemble` computes the effective ensemble free energy
  `-RT * log(mean(exp(-ΔG_i/RT)))` (log-sum-exp over variants, where more stable variants
  contribute more strongly); `:worstcase` computes `minimum(ΔG_i)` (the most negative/
  most stable variant). Arithmetic mean, median and quantile statistics are not computed
  by this scalar API. When sampling is used (`total_variants > max_samples`), both modes
  depend on the sampled variants; `:worstcase` is conservative and sample-limited.
- `salt=nothing`: Optional DNA monovalent cation concentration in mM (`50`–`1100`),
  forwarded to [`SeqFold.dg`](@ref). Mutually exclusive with `conditions`.
- `conditions=nothing`: Optional `SeqFold.FoldingConditions` / `SeqFold.MeltingConditions`
  object or a preset `Symbol`/`String` such as `:pcr` or `:std` (resolved via
  `SeqFold.MeltingConditions`; strand concentrations are ignored for folding).
  Default `nothing` is the 1 M NaCl reference. Current Mg²⁺ ionic folding support is
  limited to the validated hairpin-loop correction; stem/bulge/internal Mg²⁺ effects
  remain documented limitations.
- `rng::AbstractRNG=Random.default_rng()`: Random number generator used when
  degenerate variant sampling is triggered. Pass a fixed seeded generator (for example
  `MersenneTwister(42)`) for reproducible sampling; the default uses the task-local
  generator and does not mutate global RNG state.

# Returns
- `Float64`: The calculated free energy (ΔG) in kcal/mol⁻¹, rounded to two decimal places.

See also [`SeqFold.fold`](@ref), [`SeqFold.tm`](@ref), [`Oligos.unfolded_proportion`](@ref).
"""
function _deppa_fold_conditions(conditions)
    conditions === nothing && return nothing
    conditions isa Union{Symbol,AbstractString} && return SeqFold.MeltingConditions(conditions)
    return conditions
end

function SeqFold.dg(
    oligo::AbstractOligo;
    temp::Real=37.0,
    max_samples::Int=1000,
    mode::Symbol=:ensemble,
    salt=nothing,
    conditions=nothing,
    rng::AbstractRNG=Random.default_rng(),
)::Float64
    hasgaps(oligo) && error("Folding not supported for gapped sequences")
    isempty(oligo) && return NaN
    mode === :ensemble || mode === :worstcase ||
        error("Invalid mode: $mode. Supported modes are :ensemble and :worstcase.")
    max_samples >= 1 || throw(ArgumentError("max_samples must be at least 1"))
    fold_conditions = _deppa_fold_conditions(conditions)
    total_variants = n_unique_oligos(oligo)
    total_variants == 1 && return SeqFold.dg(
        String(oligo);
        temp=temp,
        molecule=:dna,
        salt=salt,
        conditions=fold_conditions,
    )

    T_K::Float64 = temp + 273.15
    R::Float64 = 1.9872e-3
    RT::Float64 = R * T_K
    N::Int = Int(min(total_variants, max_samples))
    ΔGs::Float64 = Inf64
    if mode === :ensemble || mode === :worstcase
        seqs = String[]
        if total_variants <= max_samples
            sizehint!(seqs, N)
            for o in nondegens(oligo)
                push!(seqs, String(o))
            end
        else
            sizehint!(seqs, N)
            for _ in 1:N
                push!(seqs, Oligos._sample_nondegen_string(oligo; rng=rng))
            end
        end
        energies = SeqFold.dg_batch(
            seqs;
            temp=temp,
            molecule=:dna,
            salt=salt,
            conditions=fold_conditions,
        )
        if mode === :ensemble
            log_terms = [-ΔG / RT for ΔG in energies]
            log_Q = logsumexp(log_terms) - log(N)
            ΔGs = -RT * log_Q
        else
            ΔGs = minimum(energies)
        end
    end
    return round(ΔGs, digits=2)
end

"""
    SeqFold.tm(oligo1::AbstractOligo, oligo2::AbstractOligo; conditions=:pcr, quantile_level::Real=0.8, max_samples::Int=1000, rng::AbstractRNG=Random.default_rng(), kwargs...) -> NamedTuple

Calculate the melting temperature (Tm, °C) for the duplex formation of two [`AbstractOligo`](@ref) sequences.

For degenerate oligomers, calculate the Tm by sampling or enumerating all unique non-degenerate
variant pairs. Returns a `NamedTuple` containing the mean Tm, a central quantile interval of the
variant Tm distribution, and min/max statistics.

# Arguments
- `oligo1::AbstractOligo`: The first DNA sequence.
- `oligo2::AbstractOligo`: The second DNA sequence, must be the same length as `oligo1`.
- `conditions=:pcr`: Buffer conditions specification (see `SeqFold.tm`).
- `quantile_level::Real=0.8`: Central quantile coverage in `(0, 1]` for the variant Tm
distribution: bounds are `(quantile(T, α), quantile(T, 1-α))`, `α=(1-quantile_level)/2`.
  This is a quantile interval of variants, not a confidence interval for the mean.
- `max_samples::Int=1000`: Maximum number of variant pairs to sample if the total combinations exceed this limit.
- `rng::AbstractRNG=Random.default_rng()`: Random number generator used when sampling is
  triggered. Pass a fixed seeded generator (for example `MersenneTwister(42)`) for
  reproducible sampling; the default uses the task-local generator and does not mutate
  global RNG state.
- `kwargs...`: Additional parameters to override preset conditions.

# Returns
- `NamedTuple`: `(mean=Float64, quantile=Tuple{Float64, Float64}, min=Float64, max=Float64)`.
  `mean` and `quantile` describe the evaluated variants; for a single variant `quantile == (mean, mean)`.
  With full enumeration `min`/`max` are exact extrema. When `max_samples` triggers sampling,
  `min`/`max` are estimated extrema among the sampled variants plus heuristic min-GC/max-GC probe
  pairs (probes are excluded from `mean`/`quantile`), so they are not guaranteed absolute bounds.

See also [`SeqFold.tm`](@ref), [`SeqFold.dg`](@ref).
"""
function SeqFold.tm(
    oligo1::AbstractOligo,
    oligo2::AbstractOligo; 
    
    conditions=:pcr,
    quantile_level::Real=0.8,
    max_samples::Int=1000,
    rng::AbstractRNG=Random.default_rng(),
    kwargs...
)
    (hasgaps(oligo1) || hasgaps(oligo2)) && error("Melting temperature calculation not supported for gapped sequences")
    !(0 < quantile_level <= 1) && throw(ArgumentError("quantile_level must be in range (0, 1]"))
    max_samples >= 1 || throw(ArgumentError("max_samples must be at least 1"))

    i = n_unique_oligos(oligo1)
    j = n_unique_oligos(oligo2)

    if i == 1 && j == 1
        mean_Tm = SeqFold.tm(String(oligo1), String(oligo2); conditions=conditions, kwargs...)
        return (
            mean = mean_Tm,
            quantile = (mean_Tm, mean_Tm),
            min = mean_Tm,
            max = mean_Tm
        )
    end

    N::Int = Int(min(i * j, max_samples))
    seq1s = String[]
    seq2s = String[]
    sizehint!(seq1s, N + 2)
    sizehint!(seq2s, N + 2)
    if i * j > max_samples
        for _ in 1:N
            push!(seq1s, Oligos._sample_nondegen_string(oligo1; rng=rng))
            push!(seq2s, Oligos._sample_nondegen_string(oligo2; rng=rng))
        end
        min1 = String(sample_min_gc(oligo1; rng=rng))
        min2 = String(sample_min_gc(oligo2; rng=rng))
        max1 = String(sample_max_gc(oligo1; rng=rng))
        max2 = String(sample_max_gc(oligo2; rng=rng))
        push!(seq1s, min1, max1)
        push!(seq2s, min2, max2)
        vals = SeqFold.tm_batch(seq1s, seq2s; conditions=conditions, kwargs...)
        T = vals[1:N]
        Tm_min_sample, Tm_max_sample = extrema(T)
        Tm_min = min(vals[N + 1], Tm_min_sample)
        Tm_max = max(vals[N + 2], Tm_max_sample)
    else
        for o1 in nondegens(oligo1)
            for o2 in nondegens(oligo2)
                push!(seq1s, String(o1))
                push!(seq2s, String(o2))
            end
        end
        T = SeqFold.tm_batch(seq1s, seq2s; conditions=conditions, kwargs...)
        Tm_min, Tm_max = extrema(T)
    end

    mean_Tm = mean(T)
    alpha = (1 - quantile_level) / 2
    low = quantile(T, alpha)
    high = quantile(T, 1 - alpha)

    return (
        mean = round(mean_Tm, digits=1),
        quantile = (round(low, digits=1), round(high, digits=1)),
        min = Tm_min,
        max = Tm_max
    )
end

"""
    SeqFold.tm(oligo::AbstractOligo; conditions=:pcr, quantile_level::Real=0.9, max_samples::Int=1000, rng::AbstractRNG=Random.default_rng(), kwargs...) -> NamedTuple

Calculate the melting temperature (Tm, °C) for the self-complementary duplex formation of an [`AbstractOligo`](@ref).

Matches each non-degenerate variant with its own exact complement (correlated variant pairs),
not all pairwise combinations of variants and complements. See [`SeqFold.tm`](@ref) for details on arguments and return values.

See also [`SeqFold.tm`](@ref), [`SeqFold.complement`](@ref).
"""
function SeqFold.tm(
    oligo::AbstractOligo;

    conditions=:pcr,
    quantile_level::Real=0.9,
    max_samples::Int=1000,
    rng::AbstractRNG=Random.default_rng(),
    kwargs...
)
    hasgaps(oligo) && error("Melting temperature calculation not supported for gapped sequences")
    !(0 < quantile_level <= 1) && throw(ArgumentError("quantile_level must be in range (0, 1]"))
    max_samples >= 1 || throw(ArgumentError("max_samples must be at least 1"))

    total_variants = n_unique_oligos(oligo)
    if total_variants == 1
        mean_Tm = SeqFold.tm(
            String(oligo), String(SeqFold.complement(oligo));
            conditions=conditions, kwargs...
        )
        return (
            mean = mean_Tm,
            quantile = (mean_Tm, mean_Tm),
            min = mean_Tm,
            max = mean_Tm
        )
    end

    N::Int = Int(min(total_variants, max_samples))
    seqs = String[]
    complements = String[]
    sizehint!(seqs, N + 2)
    sizehint!(complements, N + 2)
    if total_variants > max_samples
        for _ in 1:N
            v = Oligos._sample_nondegen_string(oligo; rng=rng)
            push!(seqs, v)
            push!(complements, String(SeqFold.complement(v)))
        end
        min_v = String(sample_min_gc(oligo; rng=rng))
        max_v = String(sample_max_gc(oligo; rng=rng))
        push!(seqs, min_v, max_v)
        push!(complements, String(SeqFold.complement(min_v)), String(SeqFold.complement(max_v)))
        vals = SeqFold.tm_batch(seqs, complements; conditions=conditions, kwargs...)
        T = vals[1:N]
        Tm_min_sample, Tm_max_sample = extrema(T)
        Tm_min = min(vals[N + 1], Tm_min_sample)
        Tm_max = max(vals[N + 2], Tm_max_sample)
    else
        for o in nondegens(oligo)
            v = String(o)
            push!(seqs, v)
            push!(complements, String(SeqFold.complement(o)))
        end
        T = SeqFold.tm_batch(seqs, complements; conditions=conditions, kwargs...)
        Tm_min, Tm_max = extrema(T)
    end

    mean_Tm = mean(T)
    alpha = (1 - quantile_level) / 2
    low = quantile(T, alpha)
    high = quantile(T, 1 - alpha)

    return (
        mean = round(mean_Tm, digits=1),
        quantile = (round(low, digits=1), round(high, digits=1)),
        min = Tm_min,
        max = Tm_max
    )
end

"""
    SeqFold.dot_bracket(oligo::AbstractOligo, folded::SeqFold.FoldResult) -> String

Generate the dot-bracket notation representation of a predicted nucleic acid secondary structure for an [`AbstractOligo`](@ref).

Delegates to `SeqFold.dot_bracket(folded)`; the sequence is taken from `folded.sequence`.

See also [`SeqFold.dot_bracket`](@ref), [`SeqFold.fold`](@ref).
"""
SeqFold.dot_bracket(
    oligo::AbstractOligo, folded::SeqFold.FoldResult
) = SeqFold.dot_bracket(folded)


"""
    SeqFold.tm(primer::AbstractPrimer) -> NamedTuple

Return the precomputed melting temperature (Tm) statistics stored in an [`AbstractPrimer`](@ref).

See also [`SeqFold.dg`](@ref), [`SeqFold.gc_content`](@ref).
"""
SeqFold.tm(primer::AbstractPrimer) = primer.tm

"""
    SeqFold.dg(primer::AbstractPrimer) -> Float64

Return the precomputed minimum free energy (ΔG) stored in an [`AbstractPrimer`](@ref).

See also [`SeqFold.tm`](@ref), [`SeqFold.gc_content`](@ref).
"""
SeqFold.dg(primer::AbstractPrimer) = primer.dg

"""
    SeqFold.gc_content(primer::AbstractPrimer) -> Float64

Return the precomputed GC content stored in an [`AbstractPrimer`](@ref).

See also [`SeqFold.tm`](@ref), [`SeqFold.dg`](@ref).
"""
SeqFold.gc_content(primer::AbstractPrimer) = primer.gc

"""
    Oligos.unfolded_proportion(oligo::AbstractOligo; temp::Real, max_samples::Int, rng::AbstractRNG=Random.default_rng()) -> Float64

Calculate the expected proportion of the oligomer population that remains unfolded (single-stranded) at a given temperature.

For degenerate oligomers, calculate the unfolded fraction by sampling or enumerating all unique
non-degenerate variants and averaging their individual unfolded probabilities based on their ΔG.

This is a two-state approximation based on the minimum-free-energy (MFE) folding model returned
by [`SeqFold.dg`](@ref), not a full partition-function equilibrium probability. Non-empty
sequences shorter than 5 nt cannot form a hairpin in the SeqFold model and return `1.0`
(all population unfolded); the empty sequence returns `NaN`.

# Arguments
- `oligo::AbstractOligo`: The oligomer to evaluate.
- `temp::Real`: The temperature (°C) at which to evaluate the folding equilibrium.
- `max_samples::Int`: Maximum number of variants to sample if the total number exceeds this limit.
- `rng::AbstractRNG=Random.default_rng()`: Random number generator used when sampling is
  triggered. Pass a fixed seeded generator for reproducible sampling; the default uses
  the task-local generator and does not mutate global RNG state.

# Returns
- `Float64`: The unfolded proportion, clamped between 0.0 and 1.0.

See also [`SeqFold.dg`](@ref), [`Oligos.sampleNondeg`](@ref).
"""
function Oligos.unfolded_proportion(oligo; temp, max_samples, rng::AbstractRNG=Random.default_rng())
    hasgaps(oligo) && error("Folding not supported for gapped sequences")
    isempty(oligo) && return NaN
    max_samples >= 1 || throw(ArgumentError("max_samples must be at least 1"))
    length(oligo) < 5 && return 1.0
    total_variants = n_unique_oligos(oligo)
    T_K::Float64 = temp + 273.15
    R = 1.9872e-3
    RT = R * T_K
    if total_variants == 1
        ΔG = SeqFold.dg(String(oligo); temp=temp, molecule=:dna)
        K_f = exp(-ΔG / RT)
        return clamp(inv(1 + K_f), 0.0, 1.0)
    end
    N = Int(min(total_variants, max_samples))
    seqs = String[]
    sizehint!(seqs, N)
    if total_variants <= max_samples
        for o in nondegens(oligo)
            push!(seqs, String(o))
        end
    else
        for _ in 1:N
            push!(seqs, Oligos._sample_nondegen_string(oligo; rng=rng))
        end
    end
    energies = SeqFold.dg_batch(seqs; temp=temp, molecule=:dna)
    avg_unfolded = mean(inv(1 + exp(-ΔG / RT)) for ΔG in energies)
    return clamp(avg_unfolded, 0.0, 1.0)
end

"""
    Primers._ext_revcomp(o::AbstractOligo)

Compute the reverse complement of an [`AbstractOligo`](@ref) using `SeqFold`.

This is an internal extension hook used by the `Primers` module to dynamically load
thermodynamic calculations without creating a hard dependency on `SeqFold`.
"""
function Primers._ext_revcomp(o::AbstractOligo)
    SeqFold.revcomp(o)
end

"""
    Primers._ext_tm(oligo::AbstractOligo; max_samples, quantile_level, conditions, rng=Random.default_rng())

Calculate the melting temperature (Tm) of an [`AbstractOligo`](@ref) using `SeqFold`.

This is an internal extension hook used by the `Primers` module to dynamically load
thermodynamic calculations without creating a hard dependency on `SeqFold`.
"""
function Primers._ext_tm(
    oligo::AbstractOligo;
    max_samples,
    quantile_level,
    conditions,
    rng::AbstractRNG=Random.default_rng(),
)
    return SeqFold.tm(
        oligo;
        max_samples=max_samples,
        quantile_level=quantile_level,
        conditions=conditions,
        rng=rng,
    )
end

"""
    Primers._ext_dg(oligo::AbstractOligo; max_samples, temp, mode=:ensemble, salt=nothing, conditions=nothing, rng=Random.default_rng())

Compute the minimum free energy (ΔG) of an [`AbstractOligo`](@ref) using `SeqFold`.
`mode` selects degenerate-variant aggregation (`:ensemble` or `:worstcase`).

This is an internal extension hook used by the `Primers` module to dynamically load
thermodynamic calculations without creating a hard dependency on `SeqFold`.
"""
function Primers._ext_dg(
    oligo::AbstractOligo;
    max_samples,
    temp,
    mode=:ensemble,
    salt=nothing,
    conditions=nothing,
    rng::AbstractRNG=Random.default_rng(),
)
    return SeqFold.dg(
        oligo;
        max_samples=max_samples,
        temp=temp,
        mode=mode,
        salt=salt,
        conditions=conditions,
        rng=rng,
    )
end

"""
    Primers._ext_gc_content(oligo::AbstractOligo)

Calculate the GC content of an [`AbstractOligo`](@ref) using `SeqFold`.

This is an internal extension hook used by the `Primers` module to dynamically load
thermodynamic calculations without creating a hard dependency on `SeqFold`.
"""
function Primers._ext_gc_content(oligo::AbstractOligo)
    SeqFold.gc_content(oligo)
end

end  # module
