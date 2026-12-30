module FastaIOExt

using FastaIO

function read_fasta_file(path::AbstractString)
    records = Tuple{String, String}[]
    FastaReader(path) do fr
        for (desc, seq) in fr
            push!(records, (String(desc), String(seq)))
        end
    end
    return records
end

function read_fasta_string(text::AbstractString)
    return [(String(desc), String(seq)) for (desc, seq) in readfasta(IOBuffer(text))]
end

function write_fasta_records(records::AbstractVector{<:NTuple{2,AbstractString}})
    buffer = IOBuffer()
    writefasta(buffer, records; check_description=false)
    return String(take!(buffer))
end

end # module