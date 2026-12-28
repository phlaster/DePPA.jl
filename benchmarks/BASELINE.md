# CPU benchmark baseline (#28)

Environment: local Julia 1.13.5, temporary env with `DePPA` dev checkout and
`SeqFold` 1.0.0. Script: `benchmarks/bench_cpu.jl` (minimum of repeated `@timed`
runs after warm-up).

| Workload | Before (#28) | After optimization |
|---|---:|---:|
| `construct_primers` msa86 default-relaxed | 64.54 ms / 91.95 MB | 64.72 ms / 79.87 MB |
| `construct_primers` planted relaxed | 799.61 ms / 877.43 MB | 259.98 ms / 239.54 MB |
| `best_pairs` msa86 | 0.09 ms / 0.37 MB | 0.07 ms / 0.37 MB |
| `pseudoblast` msa86 | 0.02 ms / 0.10 MB | <0.01 ms / <0.01 MB |
| `_has_nonspecific_match` msa86 | 0.03 ms / 0.07 MB | <0.01 ms / <0.01 MB |
| `consensus_degen` msa86 | 0.03 ms / 0.04 MB | <0.01 ms / <0.01 MB |
| `nucleotide_diversity` 80x120 | 285.24 ms / 574.78 MB | 2.10 ms / 0.38 MB |
| `MSA` bootstrap 100x100 (10 it.) | 1.03 ms / 1.85 MB | 0.67 ms / 0.36 MB |
| `dry_msa` msa86 | 0.42 ms / 0.80 MB | 0.12 ms / 0.24 MB |

Chairmarks probes (warm persistent Julia session, after final changes):

| Probe | Time | Allocations | Bytes |
|---|---:|---:|---:|
| `consensus_degen(msa, 1:86; slack=0.02)` | 2.25 µs | 77 | 3.6 kB |
| `consensus_major(msa, 1:86)` | 2.02 µs | 29 | 2.4 kB |
| `pseudoblast(msa, 20nt)` | 1.9 µs | 27 | 2.6 kB |
| `_has_nonspecific_match(20nt, msa, 1:20)` | 1.5 µs | 25 | 2.4 kB |
| `nucleotide_diversity(msa86)` | 5.9 µs | 88 | 7.6 kB |
| `dry_msa(msa86)` | 100.6 µs | 1545 | 248 kB |
| `MSA(seqs; bootstrap=10, seed=123)` | 1.14 ms | 823 | 99 kB |
| `DegenOligo("TGTAGACCTTCTGAWG")` | 448 B | - | - |
| `GappedOligo("A-CG")` | 808 B | - | - |

Main changes: cached row strings in nucleotide diversity, allocation-free
off-target/mini-BLAST matching loops, allocation-free IUPAC mask in
`consensus_degen`, fast non-degenerate sampling string path in SeqFoldExt,
direct depth checks in `construct_primers`, scalar base-count accumulation
with `Threads.@threads :static` in `_bootstrap_base_counts`, cheaper
`DegenOligo` construction (no BigInt reduction for non-degenerate characters),
cached row strings/column masks in `dry_msa`, and buffer-based consensus
intervals.