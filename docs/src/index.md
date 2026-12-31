# DePPA.jl

**D**egenerate **P**rimer **P**air **A**ssembler

`DePPA.jl` is a high-performance pure Julia package for multiple sequence alignment (MSA) analysis and PCR primer design. The package is specifically engineered to handle degenerate (IUPAC) nucleotide sequences and provides rigorous statistical calculations for the thermodynamic properties of primer pools.

## Features

- **Strict Oligonucleotide Typing:** Distinct, type-stable structures for pure, degenerate, and gapped sequences, with zero-allocation sequence slicing.
- **MSA Analysis:** Efficient parsing of FASTA alignments, calculation of position-specific metrics (depth, determinacy), and generation of consensus sequences. Includes a customizable terminal viewer.
- **Thermodynamic Primer Design:** Automated MSA scanning and multi-criteria filtering. Primers are evaluated based on the statistical distribution of $T_m$ and $\Delta G$ across their degenerate variants.
- **Specificity Filtering:** Evaluates candidate primers against the input MSA to reject off-target binding sites, using a probabilistic threshold (`offtarget_reject_threshold`) for both forward and reverse complement matches.
- **Lazy Thermodynamic Engine:** Core alignment and sequence manipulation requires no external dependencies. Nearest-neighbor (NN) thermodynamic calculations are seamlessly integrated via a Julia Extension linking to SeqFold.jl, loading the heavy dependencies only when required.

## Installation

To use the core alignment and sequence features, install `DePPA.jl`:

```julia
using Pkg
Pkg.add("DePPA")
```

For alignment and thermodynamic calculations, you also need to load the optional extensions:

```julia
Pkg.add("MAFFT_jll") # in-place multiple sequence alignment engine
Pkg.add("SeqFold")   # thermodynamic calculations for primer design
Pkg.add("FastaIO")   # FASTA file I/O

using DePPA.Alignments, DePPA.Primers, MAFFT_jll, SeqFold, FastaIO
```

`ProgressMeter` is an optional weak dependency: install it and load it with
`using ProgressMeter` to enable progress bars for primer construction and
bootstrap calculations. Without it, the same computations run without progress
bars.

`FastaIO` is also an optional weak dependency: install and load it with
`using FastaIO` to read FASTA files via `MSA(path)`. Constructing an `MSA` from
strings or oligomers works without it; alignment from a FASTA file with
`MAFFT_jll` also requires `FastaIO`.

## Quick Start

### Loading data
Here we define a small set of unaligned sequences in memory and write them to a temporary FASTA file. But you will use the actual fasta file from the disc.

```julia
julia> data = """>1
               GATCTGTAATGAGCGGCAGACCGACCGCGAATTAGACCTCGC
               CGAAGCCCTGGCCGCCAAGCTCAATTCGAAGCTCATTCAC
               >2
               CATTTGCAACGAGCGTCAGACCGACCGCGAACTCGACCTGGC
               CGAAGCGCTGGCTGCCAAACTCAATTCTAAGCTCATC
               >3
               CATTTGTAACGAGCGTCAGACCGACCGTGAACTCGACCTCGC
               CGAGCTGCCAAACTCAATTCCAAGCTCATCCACTT
               >4
               CTGTAACGAGCGGCAGACTGACCGAGAATTAGACCTCGCTGA
               AGCGCTGGCCGCCAAGCTCAATTCGAAGCTCATTCACTTTG
               >5
               TGTAACGAGCGGCAGACTGACCGAGAATTAGACCTCGCTGAA
               GCGCTGGCCGCCAAGCTCAATTCGAAGCTCATTCACTTAG""";

julia> temp_fasta = tempname(); open(temp_fasta, "w") do f write(f, data) end;
```

Next, we construct an `MSA` object. Passing `mafft=true` triggers the MAFFT engine (via `MAFFT_jll`) to align the sequences in-place. Your terminal output automatically displays a truncated, color-coded view with a consensus track.

```julia
julia> alignment = MSA(temp_fasta; mafft=true)
MSA with 5 sequences of length 86:
   CATCTGTAACGAGCGGCAGACCGACCGAGAATTAGACCTCGCCGAAGCGCTGGCCGCCAAGCTCAATTCGAAGCTCATTCACTT--
1 >G..C.....T.................C....................C.................................----
2 >C.....C........T...........C...C.C.....G..............T.....A........T........C-------
3 >C..............T...........T...C.C...........-------..T.....A........C........C.....--
4 >---C.................T....................T.........................................TG
5 >----.................T....................T.........................................AG
   1        ·         ·         ·         ·         ⌢         ·         ·         ·    86
```

### Main method

Now we generate candidate primers. The `construct_primers` function scans the alignment and returns a single vector containing both forward and reverse primers, filtering candidates based on GC content, $T_m$, $\Delta G$ distributions, and specificity (off-target binding within the MSA). The custom `Base.show` method provides a histogram of primer distribution across the alignment.

```julia
julia> primers = construct_primers(alignment)
Primer distribution for 5 seq MSA (L=86): 94 primers
32  ┤                                                    ▃▅▅▅▆██████▆▃                 
    │                                                  ▁▆█████████████▇▂▂▂             
    │                 ▂▂▂▂▂▄▅    ▁▁▁▁▁▁▁              ▅███████████████████▆▁           
    │              ▂▄▇████████▇█████████▇▃          ▂▇██████████████████████▄          
    │   ▁▃▅▇██████████████████████████████▇▇▇▇▇▇▇▅▃▅██████████████████████████▅▂▂▂▂    
0   ┼ ╞════════════════════════════════════════════════════════════════════════════════
    │           ▔▔▔▔▔▔█████████████████████▀▀▀▀▀▀▔▔▔████████████████████████▀▀▔▔       
    │                 ▔▔▔▔▔▀▀▀▀▀█████████▀▔         ▔████████████████████▀▔▔           
    │                           ▔▔▔▔▔▔▔▔▔            ▔█████████████████▀▔              
    │                                                 ▔▔▔▀███████████▀▔                
32  ┤                                                     ▔▔▔▔▔▔▔▔▔▔▔                  
      1                                                                              86
```

### Pairing

We pair the generated primers using `best_pairs`, which takes a single vector of mixed forward and reverse primers, matches them based on the desired amplicon length and $T_m$ compatibility, and can sort the results using the `sortby` keyword.

```julia
julia> amplicons = best_pairs(primers; amplicon_len=40:50, sortby=:startpos)
97 PCR amplicons for 5 seq. MSA:
     |==============================================================86|   Tm °C
[ 1]    >-------------46bp--------------<                              56.2±1.9
[ 2]    >--------------48bp---------------<                            57.4±0.7
[ 3]     >-------------45bp-------------<                              55.8±1.4
[ 4]     >--------------47bp--------------<                            57.0±0.3
[ 5]     >--------------47bp--------------<                            58.6±1.8
[ 6]      >------------44bp-------------<                              55.2±0.9
                              ... 85 more ...                             ...
[92]                       >--------------47bp--------------<          56.4±0.6
[93]                       >--------------48bp---------------<         55.6±1.4
[94]                       >--------------48bp---------------<         57.4±0.4
[95]                       >--------------49bp---------------<         55.9±1.1
[96]                       >--------------49bp---------------<         57.6±0.6
[97]                       >---------------50bp---------------<        56.3±0.7
```

### Renaming

Before exporting, you can rename the amplicons using `reannotated`. Let's select two distinct amplicons:

```julia
julia> a1 = reannotated(amplicons[6], "AMPL_1")
PCR amplicon for 5 seq. MSA: 6:49 (44bp)
      >________________44bp_________________<                                     
|==============================================================================86|
Forward: GYAAYGAGCGKCAGACYGAC at 6:25 (AMPL_1)
Reverse: SGCTTCRGCSAGGTCKARTTC at 29:49 (AMPL_1)
Tm: 55.2±0.9 °C

julia> a2 = reannotated(amplicons[92], "AMPL_2")
PCR amplicon for 5 seq. MSA: 30:76 (47bp)
                           >__________________47bp___________________<            
|==============================================================================86|
Forward: AAYTMGACCTSGCYGAAGCSCTG at 30:52 (AMPL_2)
Reverse: GAGCTTVGAATTGAGYTTGGC at 56:76 (AMPL_2)
Tm: 56.4±0.6 °C
```

### Folding Conditions for ΔG

By default, `Primer` and `construct_primers` calculate Tm with `tm_conds=:pcr` but
ΔG with SeqFold's 1 M NaCl reference (`dg_conds=nothing`, `dg_salt=nothing`).
Pass `dg_conds=:pcr` (or a `SeqFold.FoldingConditions`/`MeltingConditions`
instance) to evaluate ΔG under the same preset conditions as Tm, or pass a
DNA monovalent `dg_salt` in mM (`50`–`1100`); `dg_conds` and `dg_salt` are
mutually exclusive. The conditions are not stored in the `Primer`; only the
resulting `dg` scalar is stored.

```julia
conditions = SeqFold.MeltingConditions(:pcr)
primer = Primer(alignment, 17:34; tm_conds = :pcr, dg_conds = conditions)
primers = construct_primers(alignment; dg_conds = :pcr)
```

SeqFold 1.1's Mg²⁺ folding correction is currently validated only for hairpin
loops. Stem/bulge/internal Mg²⁺ effects and direct dNTP/Tris folding effects are
not validated, so a PCR-buffer ΔG should not be interpreted as a complete
buffer-specific free energy.

### ΔG Aggregation for Degenerate Primers

For degenerate primers, `Primer.dg` and the `min_delta_g` filter aggregate the
per-variant minimum-free-energy values using `dg_mode=:ensemble` by default:

```text
ΔG_eff = -RT · log( (1/N) · Σ exp(-ΔG_i / RT) )
```

This is the effective ensemble free energy of the variant pool (a log-sum-exp,
where more stable variants contribute more strongly), not an arithmetic mean.
Pass `dg_mode=:worstcase` to use `minimum(ΔG_i)`, the most stable/negative
variant, for conservative screening. Arithmetic means, medians and quantiles are
not exposed in this scalar API (they belong to a separate distribution/statistics
API). When `max_samples` triggers sampling, both aggregation modes depend on the
sampled variants; `:worstcase` is sample-limited and conservative. The selected
mode is not stored in the `Primer`; only the resulting `dg` scalar is stored.

```julia
primer = Primer(alignment, 17:34; dg_mode = :ensemble)
primers = construct_primers(alignment; dg_mode = :worstcase, min_delta_g = -8.0)
```

### Tm Statistics for Degenerate Primers

`SeqFold.tm` and `Primer.tm` return a NamedTuple with fields `mean`, `quantile`,
`min` and `max`. `quantile` is the central quantile interval of the variant Tm
distribution defined by `tm_quantile`/`quantile_level` (`(quantile(T, α),
quantile(T, 1-α))`, `α=(1-quantile_level)/2`); it is not a confidence interval
for the mean. For complete enumeration `min`/`max` are exact variant extrema;
when `max_samples` triggers sampling they are estimated extrema over the sampled
variants plus heuristic min-GC/max-GC probes (probes are excluded from
`mean`/`quantile`), so they are not guaranteed absolute bounds. In
`construct_primers`, `tm_range` is checked against the central `Tm.quantile`
interval: a candidate is rejected only if that interval does not overlap
`tm_range`.

### Reproducible Thermodynamic Sampling

When `max_samples` triggers sampling of degenerate variants, pass an explicit
`rng` to make results reproducible without mutating global RNG state:

```julia
using Random
rng = MersenneTwister(42)
tm_stats = SeqFold.tm(degenerate_oligo; rng=rng)
dg_val = SeqFold.dg(degenerate_oligo; rng=rng)
primer = Primer(alignment, 17:34; rng=MersenneTwister(42))
primers = construct_primers(alignment; rng=MersenneTwister(42))
```

`SeqFold.tm`, `SeqFold.dg`, `Oligos.unfolded_proportion`, `Primer`, and
`construct_primers` accept `rng::AbstractRNG=Random.default_rng()`. The default
uses the task-local generator (no global `Random.seed!` side effects). For
`construct_primers`, an explicit non-default RNG derives independent
per-candidate generators deterministically in candidate order, so sampled
values are reproducible regardless of thread scheduling. `MSA` bootstrap uses
its existing `seed` keyword separately.

### Designing Primers with Adapters

You can automatically append 5' adapters (e.g., for multiplexing or sequencing platforms) to your primers using `setAdapters!`. Once set, `construct_primers` will automatically append them, recalculate $\Delta G$ at `dg_temp` for both the consensus and the full adapter-containing sequence, and discard candidates where the adapter worsens $\Delta G$ by more than `max_dg_drop` (default: 1.0 kcal/mol).

```julia
julia> setAdapters!("TACGGGC", "GAACGAT"); # Set some adapters for the toy example

julia> adp_primers = construct_primers(alignment)
Primer distribution for 5 seq MSA (L=86): 53 primers
27  ┤                                                                                  
    │                                                        ▁▂▂▂▂▂▂▂▂▂▂▂▂▁            
    │                                                    ▄▇▇▇██████████████▄           
    │                                                   ▆███████████████████▆▂         
    │     ▁▁▂▂▂▂▂▂▂▂▂▂▂▂▂▂▂▂▄▁▁▁▁▁▁▁▁▁▁▁▁▁▁▁▁▁▁▁▁     ▄███████████████████████▅▂▂▂▂    
0   ┼ ╞════════════════════════════════════════════════════════════════════════════════
    │           ▔▔▔▔▔▔▔▔▔▔▔▀▀▀▀▀▀▀▀▀▀▀▀▀▀▀▀▀▀▀▀▀▔▔▔▔█████████████████████████▀▀▔       
    │                                               ▔████████████████████▀▔▔▔          
    │                                                ▀█████████████████▀▔              
    │                                                 ▀▀▀██████████████                
27  ┤                                                    ▔██████████▀▔▔                
      1                                                                              86

julia> setAdapters!(); # to reset or pass `adapter_pair=nothing` kwarg to `construct_primers`
```

Now we assemble the generated primers into amplicons with adapters:

```julia
julia> adp_amplicons = best_pairs(adp_primers; amplicon_len=40:50, sortby=:startpos)
16 PCR amplicons for 5 seq. MSA:
     |===================================================================86|   Tm °C
[ 1]      >--------------44bp--------------<                                55.2±0.9
[ 2]      >---------------46bp---------------<                              56.4±0.3
[ 3]       >-------------42bp--------------<                                54.2±0.2
[ 4]       >--------------44bp---------------<                              55.4±1.4
[ 5]                     >-------------42bp-------------<                   55.0±1.1
                                 ... 6 more ...                                ...
[12]                     >---------------46bp---------------<               55.6±1.7
[13]                     >---------------47bp---------------<               55.2±1.3
[14]                     >---------------48bp----------------<              54.8±0.9
[15]                     >---------------48bp----------------<              55.9±2.0
[16]                     >----------------49bp----------------<             55.6±1.7

julia> a1a = reannotated(adp_amplicons[1], "AMPL_1_ADP")
PCR amplicon for 5 seq. MSA: 6:49 (44bp)
      >__________________44bp__________________<                                       
|===================================================================================86|
Forward: [TACGGGC]GYAAYGAGCGKCAGACYGAC at 6:25 (AMPL_1_ADP)
Reverse: [GAACGAT]SGCTTCRGCSAGGTCKARTTC at 29:49 (AMPL_1_ADP)
Tm: 55.2±0.9 °C
```

### Specificity Check

To manually ensure a primer doesn't bind elsewhere, you can use `pseudoblast`. It performs a fast, probabilistic sliding-window search for high-probability matches of a query sequence within the target MSA, evaluating both forward and reverse complement orientations. Note that `pseudoblast` automatically queries the core primer sequence (ignoring the adapter).

```julia
julia> # Let's check the binding sites of the first pair's forward primer
julia> pseudoblast(alignment, a1a.forward, 0.45)
5-element Vector{PseudoBlastHit}:
 PseudoBlastHit(6:25, :forward, 0.9)
 PseudoBlastHit(62:81, :reverse, 0.5349999999999999)
 PseudoBlastHit(18:37, :forward, 0.49000000000000005)
 PseudoBlastHit(15:34, :reverse, 0.475)
 PseudoBlastHit(10:29, :forward, 0.47000000000000003)

julia> # We can also search for a short conserved motif manually
julia> pseudoblast(alignment, "CAT", 0.7)
11-element Vector{PseudoBlastHit}:
 PseudoBlastHit(76:78, :forward, 1.0)
 PseudoBlastHit(9:11, :reverse, 0.7333333333333334)
```

### Exporting

Finally, you can easily export your designed primers for ordering:

```julia
julia> export_evrogen(stdout, [a1, a1a, a2], scale=0.02)
AMPL_1_F_6; GYAAYGAGCGKCAGACYGAC; 0.02
AMPL_1_R_49; SGCTTCRGCSAGGTCKARTTC; 0.02
AMPL_1_ADP_F_6; TACGGGCGYAAYGAGCGKCAGACYGAC; 0.02
AMPL_1_ADP_R_49; GAACGATSGCTTCRGCSAGGTCKARTTC; 0.02
AMPL_2_F_30; AAYTMGACCTSGCYGAAGCSCTG; 0.02
AMPL_2_R_76; GAGCTTVGAATTGAGYTTGGC; 0.02

julia> export_evrogen("primers.txt", [a1, a1a, a2])
"primers.txt"
```

`export_evrogen` also accepts `NestedAmplicon`, `DifferentialAmplicon` and
`NestedDifferentialAmplicon`, as well as vectors of `AbstractAmplicon`. Nested
designs are flattened outer then inner; differential designs subset then other;
nested-differential designs outer subset, outer other, inner subset, inner
other; each reaction writes forward then reverse. Duplicate reagents with the
same base name, sequence and scale are written once and skipped with a warning;
name collisions between different reagents get deterministic `_2`, `_3`, ...
suffixes with a warning. `DifferentialSite` is not a PCR reaction and is not
exported directly.