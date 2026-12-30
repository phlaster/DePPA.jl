module MAFFTExt

using MAFFT_jll

import DePPA.Alignments: _align!
import DePPA.Utils: _write_fasta_records, _read_fasta_string

function _align!(fasta_content::Vector{NTuple{2, String}})
    frombuffer = _write_fasta_records(fasta_content)

    proc = open(`$(MAFFT_jll.mafft()) --quiet -`, "r+")
    # proc = open(pipeline(`$(MAFFT_jll.mafft()) -`, stderr=devnull), "r+")
    write(proc, frombuffer)
    close(proc.in)
    aligned_output = read(proc, String)

    fasta_content .= _read_fasta_string(aligned_output)
    return
end

end  # module
