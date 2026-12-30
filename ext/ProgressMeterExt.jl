module ProgressMeterExt

using ProgressMeter
using DePPA.Utils

function make_progress(
    n::Integer;
    desc::AbstractString="",
    barlen::Integer=10,
    color::Symbol=:white,
)
    return Progress(n; desc=desc, barlen=barlen, color=color)
end

function Utils._progress_next!(p::Progress)
    next!(p)
    return nothing
end

end # module