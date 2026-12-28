#!/usr/bin/env julia
# CPU hot-path benchmarks for DePPA.jl.
# Run in an environment that has DePPA and SeqFold available, e.g.:
#   julia --startup-file=no --project=<env-with-DePPA-and-SeqFold> benchmarks/bench_cpu.jl

using DePPA
using DePPA.Alignments
using DePPA.Oligos
using DePPA.Primers
using SeqFold
using Random
using Statistics

function planted_msa()
    rng = MersenneTwister(2222)
    L = 160
    blocks = [12:31, 52:71, 100:119, 132:151]
    protected = falses(L)
    for r in blocks
        protected[r] .= true
    end
    base = Char[]
    for _ in 1:1000
        cand = [rand(rng, collect("ACGT")) for _ in 1:L]
        if all(0.35 <= count(in("GC"), cand[r]) / length(r) <= 0.65 for r in blocks)
            base = cand
            break
        end
    end
    seqs = String[]
    for i in 1:10
        s = copy(base)
        for j in 1:L
            if !protected[j] && rand(rng) < 0.08
                s[j] = rand(rng, filter(!=(s[j]), collect("ACGT")))
            end
        end
        if i in (3, 7)
            for j in (42, 43, 44, 88, 89, 124, 125)
                s[j] = '-'
            end
        end
        push!(seqs, String(s))
    end
    return MSA(seqs)
end

function bench(label, f; n=3)
    f() # warm up / compile
    times = Float64[]
    bytes = Int[]
    for _ in 1:n
        result = @timed f()
        push!(times, result.time)
        push!(bytes, result.bytes)
    end
    println(
        rpad(label, 42),
        " time(ms)=", round(1000 * minimum(times), digits=2),
        " alloc(MB)=", round(minimum(bytes) / 1e6, digits=2),
    )
end

seqs86 = [
    "GATCTGTAATGAGCGGCAGACCGACCGCGAATTAGACCTCGCCGAAGCCCTGGCCGCCAAGCTCAATTCGAAGCTCATTCAC----",
    "CATTTGCAACGAGCGTCAGACCGACCGCGAACTCGACCTGGCCGAAGCGCTGGCTGCCAAACTCAATTCTAAGCTCATC-------",
    "CATTTGTAACGAGCGTCAGACCGACCGTGAACTCGACCTCGCCGA-------GCTGCCAAACTCAATTCCAAGCTCATCCACTT--",
    "---CTGTAACGAGCGGCAGACTGACCGAGAATTAGACCTCGCTGAAGCGCTGGCCGCCAAGCTCAATTCGAAGCTCATTCACTTTG",
    "----TGTAACGAGCGGCAGACTGACCGAGAATTAGACCTCGCTGAAGCGCTGGCCGCCAAGCTCAATTCGAAGCTCATTCACTTAG",
]
msa86 = MSA(seqs86)
msa_planted = planted_msa()

relaxed = (
    length_range = 15:16,
    gc_range = 0:100,
    tm_range = 0:100,
    min_delta_g = -Inf,
    min_msadepth = 0.0,
    max_oligo_variants = 100,
    offtarget_reject_threshold = 1.0,
    tail_length = 3,
    head_degen_pos = 20,
    tail_degen_pos = 20,
)

p86 = construct_primers(msa86; offtarget_reject_threshold = 0.9)
pp86 = best_pairs(p86)

bench("construct_primers msa86 default-relaxed", () -> construct_primers(msa86; offtarget_reject_threshold = 0.9), n=2)
bench("construct_primers planted relaxed", () -> construct_primers(msa_planted; relaxed...), n=2)
bench("best_pairs msa86", () -> best_pairs(p86), n=5)
bench("pseudoblast msa86", () -> pseudoblast(msa86, "GATCTGTAATGAGCGGCAGAC"), n=5)
bench("_has_nonspecific_match", () -> DePPA.Primers._has_nonspecific_match("GATCTGTAATGAGCGGCAGAC", msa86, 1:20; min_identity=0.75), n=5)
bench("consensus_degen msa86", () -> consensus_degen(msa86, 1:86; slack=0.02), n=5)
bench("nucleotide_diversity 80x120", () -> begin
    m = MSA([join(rand("ACGT", 120)) for _ in 1:80])
    nucleotide_diversity(m)
end, n=3)
bench("MSA bootstrap 100x100", () -> MSA([join(rand("ACGT", 100)) for _ in 1:100]; bootstrap=10, seed=123), n=2)
bench("dry_msa msa86", () -> dry_msa(msa86), n=5)

println("counts: primers86=", length(p86), " pairs86=", length(pp86))