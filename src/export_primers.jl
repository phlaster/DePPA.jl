# fatou-ignore-file undefined-name

"""
    export_evrogen(io::IO, primers; scale=0.04)
    export_evrogen(io::IO, amplicons; scale=0.04)
    export_evrogen(filename::AbstractString, primers; scale=0.04)
    export_evrogen(filename::AbstractString, amplicons; scale=0.04)

Export primers to a text stream or file formatted for the Evrogen DNA synthesis order form (Form I).

The format used is: `Name; Sequence; Scale` (e.g., `Primer_F_18; AGACYGACCGHGAAYTMGACCT; 0.04`).
IUPAC ambiguity codes are preserved, as required by Evrogen.

# Arguments
- `io::IO`: An output stream (e.g., `stdout` or a buffer).
- `filename::AbstractString`: Path to the output text file.
- `primers`: A single primer or a vector of primers.
- `amplicons`: A single `AbstractAmplicon` or a vector of amplicons (e.g., output from
  `best_pairs`, `construct_nested_primers`, or differential constructors).
- `scale`: Synthesis scale (e.g., `0.04`, `0.2`, `1.0`). Defaults to `0.04`. Must be a
  positive finite `Real` or a non-empty string parseable as a positive finite number.

Amplicon inputs are flattened depth-first into concrete reaction amplicons:
`NestedAmplicon` outer then inner; `DifferentialAmplicon` subset then other; and
`NestedDifferentialAmplicon` outer subset, outer other, inner subset, inner other.
Each reaction writes its forward then reverse primer. Duplicate reagents with the
same base name, sequence, and scale are written once and skipped with a warning.
Different reagents that would get the same base name receive a deterministic `_2`,
`_3`, ... suffix with a warning. `DifferentialSite` is not a PCR reaction and is
not accepted directly.

# Returns
- For `IO` methods: returns `nothing`;
- For file methods: returns the `filename`.
"""
function _validate_scale(scale)
    if scale isa Real
        (isfinite(scale) && scale > 0) ||
            throw(ArgumentError("scale must be a positive finite number"))
        return scale
    elseif scale isa AbstractString
        parsed = tryparse(Float64, strip(scale))
        (isnothing(parsed) || !isfinite(parsed) || parsed <= 0) &&
            throw(ArgumentError("scale string must parse to a positive finite number"))
        return scale
    else
        throw(ArgumentError("scale must be a positive finite number or a numeric string"))
    end
end

function export_evrogen(
    io::IO,
    primers::AbstractVector{<:AbstractPrimer};
    scale::Union{Real, AbstractString} = 0.04,
)
    scale = _validate_scale(scale)
    return _write_evrogen!(io, primers; scale = scale)
end

function export_evrogen(
    io::IO,
    primer::AbstractPrimer;
    scale::Union{Real, AbstractString} = 0.04,
)
    scale = _validate_scale(scale)
    return _write_evrogen!(io, [primer]; scale = scale)
end

function export_evrogen(
    io::IO,
    amplicons::AbstractVector{<:AbstractAmplicon};
    scale::Union{Real, AbstractString} = 0.04,
)
    scale = _validate_scale(scale)
    flat = Amplicon[]
    for amplicon in amplicons
        append!(flat, _flatten_amplicons(amplicon))
    end
    return _write_evrogen!(io, flat; scale = scale)
end

function export_evrogen(
    io::IO,
    amplicon::AbstractAmplicon;
    scale::Union{Real, AbstractString} = 0.04,
)
    scale = _validate_scale(scale)
    return _write_evrogen!(io, _flatten_amplicons(amplicon); scale = scale)
end

function export_evrogen(
    filename::AbstractString,
    primers::AbstractVector{<:AbstractPrimer};
    scale::Union{Real, AbstractString} = 0.04,
)
    scale = _validate_scale(scale)
    open(filename, "w") do io
        _write_evrogen!(io, primers; scale = scale)
    end
    return filename
end

function export_evrogen(
    filename::AbstractString,
    primer::AbstractPrimer;
    scale::Union{Real, AbstractString} = 0.04,
)
    scale = _validate_scale(scale)
    open(filename, "w") do io
        _write_evrogen!(io, [primer]; scale = scale)
    end
    return filename
end

function export_evrogen(
    filename::AbstractString,
    amplicons::AbstractVector{<:AbstractAmplicon};
    scale::Union{Real, AbstractString} = 0.04,
)
    scale = _validate_scale(scale)
    flat = Amplicon[]
    for amplicon in amplicons
        append!(flat, _flatten_amplicons(amplicon))
    end
    open(filename, "w") do io
        _write_evrogen!(io, flat; scale = scale)
    end
    return filename
end

function export_evrogen(
    filename::AbstractString,
    amplicon::AbstractAmplicon;
    scale::Union{Real, AbstractString} = 0.04,
)
    scale = _validate_scale(scale)
    open(filename, "w") do io
        _write_evrogen!(io, _flatten_amplicons(amplicon); scale = scale)
    end
    return filename
end

function _flatten_amplicons(a::Amplicon)
    return Amplicon[a]
end

function _flatten_amplicons(d::DifferentialAmplicon)
    return vcat(_flatten_amplicons(d.subset), _flatten_amplicons(d.other))
end

function _flatten_amplicons(n::NestedAmplicon)
    return vcat(_flatten_amplicons(n.outer), _flatten_amplicons(n.inner))
end

function _flatten_amplicons(n::NestedDifferentialAmplicon)
    return vcat(_flatten_amplicons(n.outer), _flatten_amplicons(n.inner))
end

function _flatten_amplicons(a::AbstractAmplicon)
    throw(ArgumentError("Unsupported amplicon type $(typeof(a)) for export_evrogen"))
end

function _unique_evrogen_name(base::String, seen::Set{String})
    name = base
    suffix = 2
    while name in seen
        name = "$(base)_$(suffix)"
        suffix += 1
    end
    name == base ||
        @warn "Evrogen name collision for $(base); using $(name)"
    push!(seen, name)
    return name
end

function _write_evrogen_reagent!(
    io::IO,
    p::AbstractPrimer,
    base_name::String,
    scale::Union{Real, AbstractString},
    seen_names::Set{String},
    seen_reagents::Set{Tuple{String, String, Any}},
)
    seq = String(p)
    key = (base_name, seq, scale)
    if key in seen_reagents
        @warn "Skipping duplicate Evrogen reagent: name=$(base_name), sequence=$(seq), scale=$(scale)"
        return nothing
    end
    push!(seen_reagents, key)
    name = _unique_evrogen_name(base_name, seen_names)
    println(io, "$name; $seq; $scale")
    return nothing
end

function _write_evrogen!(
    io::IO,
    primers::AbstractVector{<:AbstractPrimer};
    scale::Union{Real, AbstractString} = 0.04,
)
    seen_names = Set{String}()
    seen_reagents = Set{Tuple{String, String, Any}}()
    for (i, p) in enumerate(primers)
        _write_evrogen_reagent!(io, p, _evrogen_name(p, i), scale, seen_names, seen_reagents)
    end
    return nothing
end

function _write_evrogen!(
    io::IO,
    amplicons::AbstractVector{<:Amplicon};
    scale::Union{Real, AbstractString} = 0.04,
)
    seen_names = Set{String}()
    seen_reagents = Set{Tuple{String, String, Any}}()
    idx = 1
    for amplicon in amplicons
        _write_evrogen_reagent!(
            io, amplicon.forward, _evrogen_name(amplicon.forward, idx),
            scale, seen_names, seen_reagents,
        )
        _write_evrogen_reagent!(
            io, amplicon.reverse, _evrogen_name(amplicon.reverse, idx),
            scale, seen_names, seen_reagents,
        )
        idx += 1
    end
    return nothing
end

function _evrogen_name(p::AbstractPrimer, idx::Int)
    base_desc = replace(description(p), r"[;\t\n\r]" => " ")
    dir = p.is_forward ? "F" : "R"

    pos = p.is_forward ? first(p.pos) : last(p.pos)

    if isempty(base_desc)
        return "DePPA_$(dir)_$(pos)_$(idx)"
    else
        return "$(base_desc)_$(dir)_$(pos)"
    end
end
