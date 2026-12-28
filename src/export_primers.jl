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
- `amplicons`: A single `Amplicon` or a vector of amplicons (e.g., output from `best_pairs`).
- `scale`: Synthesis scale (e.g., `0.04`, `0.2`, `1.0`). Defaults to `0.04`. Must be a
  positive finite `Real` or a non-empty string parseable as a positive finite number.

When two exported primers would get the same name (for example, duplicate descriptions at
 the same position and direction), the later name gets a deterministic `_2`, `_3`, ...
suffix.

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
    amplicons::AbstractVector{<:Amplicon};
    scale::Union{Real, AbstractString} = 0.04,
)
    scale = _validate_scale(scale)
    return _write_evrogen!(io, amplicons; scale = scale)
end

function export_evrogen(
    io::IO,
    amplicon::Amplicon;
    scale::Union{Real, AbstractString} = 0.04,
)
    scale = _validate_scale(scale)
    return _write_evrogen!(io, [amplicon]; scale = scale)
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
    amplicons::AbstractVector{<:Amplicon};
    scale::Union{Real, AbstractString} = 0.04,
)
    scale = _validate_scale(scale)
    open(filename, "w") do io
        _write_evrogen!(io, amplicons; scale = scale)
    end
    return filename
end

function export_evrogen(
    filename::AbstractString,
    amplicon::Amplicon;
    scale::Union{Real, AbstractString} = 0.04,
)
    scale = _validate_scale(scale)
    open(filename, "w") do io
        _write_evrogen!(io, [amplicon]; scale = scale)
    end
    return filename
end

function _unique_evrogen_name(base::String, seen::Set{String})
    name = base
    suffix = 2
    while name in seen
        name = "$(base)_$(suffix)"
        suffix += 1
    end
    push!(seen, name)
    return name
end

function _write_evrogen!(
    io::IO,
    primers::AbstractVector{<:AbstractPrimer};
    scale::Union{Real, AbstractString} = 0.04,
)
    seen = Set{String}()
    for (i, p) in enumerate(primers)
        name = _unique_evrogen_name(_evrogen_name(p, i), seen)
        seq = String(p)
        println(io, "$name; $seq; $scale")
    end
    return nothing
end

function _write_evrogen!(
    io::IO,
    amplicons::AbstractVector{<:Amplicon};
    scale::Union{Real, AbstractString} = 0.04,
)
    seen = Set{String}()
    idx = 1
    for amplicon in amplicons
        name_f = _unique_evrogen_name(_evrogen_name(amplicon.forward, idx), seen)
        seq_f = String(amplicon.forward)
        println(io, "$name_f; $seq_f; $scale")

        name_r = _unique_evrogen_name(_evrogen_name(amplicon.reverse, idx), seen)
        seq_r = String(amplicon.reverse)
        println(io, "$name_r; $seq_r; $scale")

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
