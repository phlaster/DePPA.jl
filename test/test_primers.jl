using Test
using DePPA.Primers
using DePPA.Alignments
using DePPA.Oligos
using SeqFold
using ProgressMeter
using Random

function _planted_nested_msa()
    rng = MersenneTwister(2222)
    L = 160
    blocks = (outer_fwd = 12:31, inner_fwd = 52:71, inner_rev = 100:119, outer_rev = 132:151)
    protected = falses(L)
    for r in values(blocks)
        protected[r] .= true
    end
    base = nothing
    for _ in 1:1000
        candidate = [rand(rng, collect("ACGT")) for _ in 1:L]
        if all(0.35 <= count(in("GC"), candidate[r]) / length(r) <= 0.65 for r in values(blocks))
            base = candidate
            break
        end
    end
    isnothing(base) && error("Could not generate planted nested MSA")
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
    return MSA(seqs), blocks
end

function _planted_differential_msa()
    rng = MersenneTwister(42)
    L = 80
    base = [rand(rng, collect("ACGT")) for _ in 1:L]
    subset_seq = String(base)
    other = copy(base)
    rot = Dict('A' => 'C', 'C' => 'G', 'G' => 'T', 'T' => 'A')
    for p in (17, 31, 49, 67)
        other[p] = rot[other[p]]
    end
    other_seq = String(other)
    return MSA([subset_seq, subset_seq, other_seq, other_seq, other_seq])
end

@testset "Primers Tests" begin

    @testset "ProgressMeter extension" begin
        prog = DePPA.Utils._progress_bar(2; desc="test", barlen=5)
        @test prog isa Progress
    end

    @testset "Reproducible sampling with explicit RNG" begin
        msa_rng = MSA(["NNNNNNNN", "NNNNNNNN"])
        p1 = Primer(msa_rng, 1:8; max_samples=5, rng=MersenneTwister(321))
        p2 = Primer(msa_rng, 1:8; max_samples=5, rng=MersenneTwister(321))
        @test p1.tm == p2.tm
        @test p1.dg == p2.dg

        kwargs = (
            length_range=8:8,
            tail_degen_pos=3,
            head_degen_pos=8,
            tm_range=0:100,
            gc_range=0:100,
            min_delta_g=-100.0,
            min_msadepth=0.0,
            offtarget_reject_threshold=1.0,
            max_oligo_variants=100000,
            max_samples=5,
            dg_temp=37.0,
        )
        ps1 = construct_primers(msa_rng; rng=MersenneTwister(77), kwargs...)
        ps2 = construct_primers(msa_rng; rng=MersenneTwister(77), kwargs...)
        @test !isempty(ps1)
        sig(ps) = sort([(p.pos, p.is_forward, p.tm, p.dg) for p in ps])
        @test sig(ps1) == sig(ps2)
    end

    @testset "Primer Constructor & Extensions" begin
        msa = MSA(["ACGTACGT", "ACGTACGT"])

        # Argument validation passed down to consensus_degen
        @test_throws ArgumentError Primer(msa, 1:4; slack = -0.1)
        @test_throws ArgumentError Primer(msa, 1:4; slack = 1.0)
        @test_throws BoundsError Primer(msa, 0:4)
        @test_throws BoundsError Primer(msa, 7:10)
    end

    @testset "Primer Struct & Base Methods" begin
        msa = MSA(["ACGTACGT", "ACGTACGT"])
        tm = (mean = 55.0, quantile = (53.0, 57.0), min = 53.0, max = 57.0)

        # Test with Oligo consensus
        oligo_cons = Oligo("ACGTTGCA", "TestOligoPrimer")
        p1 = Primer(msa, 1:8, true, oligo_cons, 3, tm, -5.0, 0.5, 0.0)

        @test String(p1) == "ACGTTGCA"
        @test length(p1) == 8
        @test !isempty(p1)
        @test collect(p1) == ['A', 'C', 'G', 'T', 'T', 'G', 'C', 'A']
        @test p1[1] == 'A'
        @test String(p1[2:4]) == "CGT"
        @test convert(DegenOligo, p1) isa DegenOligo
        @test String(convert(DegenOligo, p1)) == String(oligo_cons)
        @test n_unique_oligos(p1) == BigInt(1)
        @test iszero(n_deg_pos(p1))
        @test description(p1) == "TestOligoPrimer"
        @test !hasgaps(p1)
        @test nondegens(p1)[1] == oligo_cons
        @test oligo_range(p1) == 1:8

        # Test with DegenOligo consensus
        degen_cons = DegenOligo("ACGTSWCA", "TestDegenPrimer")
        p2 = Primer(msa, 1:8, true, degen_cons, 3, tm, -5.0, 0.5, 0.0)

        @test String(p2) == "ACGTSWCA"
        @test length(p2) == 8
        @test n_unique_oligos(p2) == BigInt(4)
        @test n_deg_pos(p2) == 2
        @test description(p2) == "TestDegenPrimer"
        @test !hasgaps(p2)
        @test oligo_range(p2) == 1:8

        # Test empty primer
        empty_cons = Oligo("", "EmptyPrimer")
        p_empty = Primer{DegenOligo}(msa, 1:0, true, empty_cons, 3, tm, -5.0, 0.5, 0.0)
        @test isempty(p_empty)
        @test iszero(length(p_empty))

        # Adapter-bearing primer views and conversions
        p_adapter = Primer(msa, 1:8; adapter_pair = PrimerAdapters("GGG", "CCC"), max_dg_drop = Inf)
        @test p_adapter.adapter == Oligo("GGG")
        @test String(p_adapter) == "GGGACGTACGT"
        @test String(p_adapter) == String(p_adapter.adapter) * String(p_adapter.consensus)
        @test length(p_adapter) == 11
        @test collect(p_adapter) == collect("GGGACGTACGT")
        @test p_adapter[1] == 'G'
        @test !isempty(p_adapter)
        @test collect(p_adapter[9:11]) == ['C', 'G', 'T']
        @test n_unique_oligos(p_adapter) == n_unique_oligos(p_adapter.consensus)
        @test n_deg_pos(p_adapter) == n_deg_pos(p_adapter.consensus)
        @test description(p_adapter) == description(p_adapter.consensus)
        @test oligo_range(p_adapter) == 1:8
        @test !hasgaps(p_adapter)
        @test String(convert(DegenOligo, p_adapter)) == "GGGACGTACGT"
        @test description(convert(DegenOligo, p_adapter)) == description(p_adapter)
        @test first(collect(nondegens(p_adapter))) == "GGGACGTACGT"

        # Degenerate consensus with adapter
        p_deg_adp = Primer{DegenOligo}(
            msa,
            1:8,
            true,
            DegenOligo("ACGTSWCA", "DegenAdp"),
            3,
            tm,
            -5.0,
            0.5,
            0.0,
            Oligo("GGG"),
        )
        @test String(p_deg_adp) == "GGGACGTSWCA"
        @test length(p_deg_adp) == 11
        @test String(p_deg_adp.consensus) == "ACGTSWCA"
        @test n_unique_oligos(p_deg_adp) == 4
        @test n_deg_pos(p_deg_adp) == 2
        @test description(p_deg_adp) == "DegenAdp"
        @test String(convert(DegenOligo, p_deg_adp)) == "GGGACGTSWCA"
        variants = collect(nondegens(p_deg_adp))
        @test length(variants) == 4
        @test all(v isa Oligo for v in variants)
        @test all(startswith(String(v), "GGG") for v in variants)
        expected_variants = Set("GGG" * String(v) for v in nondegens(DegenOligo("ACGTSWCA", "DegenAdp")))
        @test Set(String.(variants)) == expected_variants

        # Empty consensus with adapter is non-empty as a sequence
        p_empty_adapter = Primer{DegenOligo}(
            msa,
            1:0,
            true,
            Oligo("", "EmptyAdp"),
            3,
            tm,
            -5.0,
            0.5,
            0.0,
            Oligo("GGG"),
        )
        @test String(p_empty_adapter) == "GGG"
        @test length(p_empty_adapter) == 3
        @test !isempty(p_empty_adapter)
        @test String(convert(DegenOligo, p_empty_adapter)) == "GGG"
        @test String(first(collect(nondegens(p_empty_adapter)))) == "GGG"

        p1_conv = convert(Primer{Oligo}, p1)
        @test p1_conv isa Primer{Oligo}
        @test String(p1_conv) == String(p1)
        @test convert(Primer{DegenOligo}, p1_conv) isa Primer{DegenOligo}
        @test_throws ErrorException convert(Primer{Oligo}, p2)
        @test Amplicon(p1, p1).forward isa Primer{Oligo}
    end

    @testset "construct_primers" begin
        msa = MSA(["ACGTACGT", "ACGTACGT"])

        # Argument validation
        @test_throws ArgumentError construct_primers(msa; slack = -0.1)
        @test_throws ArgumentError construct_primers(msa; slack = 1.0)
        @test_throws ArgumentError construct_primers(msa; min_msadepth = -0.1)
        @test_throws ArgumentError construct_primers(msa; min_msadepth = 1.1)
        @test_throws ArgumentError construct_primers(msa; max_oligo_variants = 0)
        @test_throws ArgumentError construct_primers(msa; length_range = -3:2)
        @test_throws ArgumentError construct_primers(msa; tail_length = -3)
        @test_throws ArgumentError construct_primers(msa; tail_length = 100)
        @test_throws ArgumentError construct_primers(msa; gc_range = -3:10)
        @test_throws ArgumentError construct_primers(msa; gc_range = 60:40)
        @test_throws ArgumentError construct_primers(msa; gc_range = 40:101)
        @test_throws ArgumentError construct_primers(msa; tm_range = -30:200)
        @test_throws ArgumentError construct_primers(msa; tm_range = 60:55)
        @test_throws ArgumentError construct_primers(msa; offtarget_reject_threshold = 1.2)
        @test_throws ArgumentError construct_primers(msa; offtarget_reject_threshold = -0.1)
        @test_throws ArgumentError construct_primers(msa; negative_msa = [(msa, -0.1)])
        @test_throws ArgumentError construct_primers(msa; negative_msa = [(msa, 1.1)])
        @test_throws ArgumentError construct_primers(msa; head_degen_pos = -1)
        @test_throws ArgumentError construct_primers(msa; tail_degen_pos = -1)
        @test_throws ArgumentError construct_primers(msa; max_samples = 0)
        @test_throws ArgumentError construct_primers(msa; tm_quantile = 0.0)
        @test_throws ArgumentError construct_primers(msa; tm_quantile = 1.1)
        @test_throws ArgumentError construct_primers(msa; dg_temp = NaN)
        @test_throws ArgumentError construct_primers(msa; dg_temp = Inf)
        @test_throws ArgumentError construct_primers(msa; dg_temp = 200.0)
        @test_throws ArgumentError construct_primers(msa; dg_temp = -60.0)
        @test_throws ArgumentError construct_primers(msa; dg_conds = :pcr, dg_salt = 100.0)
        @test_throws ArgumentError construct_primers(msa; dg_salt = 10.0)
        @test_throws ArgumentError construct_primers(msa; dg_salt = NaN)
        @test_throws ArgumentError construct_primers(msa; dg_mode = :average)
        @test_throws ArgumentError construct_primers(msa; dg_mode = :mean)

        seq1 = "GATCTGTAATGAGCGGCAGACCGACCGCGAATTAGACCTCGCCGAAGCCCTGGCCGCCAAGCTCAATTCGAAGCTCATTCAC----"
        seq2 = "CATTTGCAACGAGCGTCAGACCGACCGCGAACTCGACCTGGCCGAAGCGCTGGCTGCCAAACTCAATTCTAAGCTCATC-------"
        seq3 = "CATTTGTAACGAGCGTCAGACCGACCGTGAACTCGACCTCGCCGA-------GCTGCCAAACTCAATTCCAAGCTCATCCACTT--"
        seq4 = "---CTGTAACGAGCGGCAGACTGACCGAGAATTAGACCTCGCTGAAGCGCTGGCCGCCAAGCTCAATTCGAAGCTCATTCACTTTG"
        seq5 = "----TGTAACGAGCGGCAGACTGACCGAGAATTAGACCTCGCTGAAGCGCTGGCCGCCAAGCTCAATTCGAAGCTCATTCACTTAG"

        msa_1 = MSA([seq1, seq2, seq3, seq4, seq5])

        primers_relaxed = construct_primers(msa_1; offtarget_reject_threshold = 0.9)
        @test !isempty(primers_relaxed)
        @test eltype(primers_relaxed) == Union{Primer{Oligo},Primer{DegenOligo}}
        @test all(p -> p isa Union{Primer{Oligo},Primer{DegenOligo}}, primers_relaxed)
        @test all(p -> last(p.tm.quantile) >= 55 && first(p.tm.quantile) <= 60, primers_relaxed)

        primers_strict = construct_primers(msa_1; offtarget_reject_threshold = 0.1)
        @test isempty(primers_strict)

        # dg_mode is propagated and controls min_delta_g filtering
        msa_deg = MSA(["GCGCGCGCGCGCGCGC", "GCGCGCGCGCGCGCGA"])
        base_kwargs = (;
            length_range = 16:16,
            tail_degen_pos = 1,
            tm_range = 0:100,
            gc_range = 0:100,
            min_msadepth = 0.0,
            offtarget_reject_threshold = 1.0,
            dg_temp = 37.0,
        )
        ens_all = construct_primers(msa_deg; dg_mode = :ensemble, min_delta_g = -100.0, base_kwargs...)
        wc_all = construct_primers(msa_deg; dg_mode = :worstcase, min_delta_g = -100.0, base_kwargs...)
        @test !isempty(ens_all) && !isempty(wc_all)
        pe = first(ens_all)
        pw = only(filter(p -> p.pos == pe.pos && p.is_forward == pe.is_forward, wc_all))
        @test pe.dg == SeqFold.dg(pe.consensus; temp = 37.0, mode = :ensemble)
        @test pw.dg == SeqFold.dg(pw.consensus; temp = 37.0, mode = :worstcase)
        @test pw.dg < pe.dg
        threshold = (pe.dg + pw.dg) / 2
        filt_ens = construct_primers(msa_deg; dg_mode = :ensemble, base_kwargs..., min_delta_g = threshold)
        filt_wc = construct_primers(msa_deg; dg_mode = :worstcase, base_kwargs..., min_delta_g = threshold)
        @test any(p -> p.pos == pe.pos && p.is_forward == pe.is_forward, filt_ens)
        @test !any(p -> p.pos == pe.pos && p.is_forward == pe.is_forward, filt_wc)

        # dg conditions/salt are propagated to candidate evaluation
        msa_short = MSA(["ACGTACGT", "ACGTACGT"])
        for (kwargs, fold_kwargs) in (
            ((; dg_conds = :pcr), (; conditions = :pcr)),
            ((; dg_salt = 100.0), (; salt = 100.0)),
        )
            ps = construct_primers(
                msa_short;
                length_range = 8:8,
                tm_range = 0:100,
                gc_range = 0:100,
                min_delta_g = -100.0,
                min_msadepth = 0.0,
                offtarget_reject_threshold = 1.0,
                dg_temp = 37.0,
                kwargs...,
            )
            @test !isempty(ps)
            p = ps[1]
            expected = SeqFold.dg(
                DegenOligo(String(p));
                temp = 37.0,
                fold_kwargs...,
            )
            @test p.dg == expected
        end
    end

    @testset "best_pairs" begin
        msa1 = MSA(["ACGTACGT", "ACGTACGT"])
        msa2 = MSA(["TGCATGCA", "TGCATGCA"])

        tm1 = (mean = 55.0, quantile = (53.0, 57.0), min = 53.0, max = 57.0)
        tm2 = (mean = 56.0, quantile = (54.0, 58.0), min = 54.0, max = 58.0)
        tm3 = (mean = 60.0, quantile = (58.0, 62.0), min = 58.0, max = 62.0)

        # Forwards
        f1 = Primer{DegenOligo}(msa1, 1:4, true, Oligo("ACGT"), 3, tm1, -5.0, 0.5, 0.0)
        f2 = Primer{DegenOligo}(msa1, 1:3, true, Oligo("ACG"), 3, tm1, -5.0, 0.5, 0.0)

        # Reverses
        r1 = Primer{DegenOligo}(msa1, 5:8, false, Oligo("ACGT"), 3, tm1, -5.0, 0.5, 0.0)
        r2 = Primer{DegenOligo}(msa1, 3:6, false, Oligo("GTAC"), 3, tm1, -5.0, 0.5, 0.0)
        r3 = Primer{DegenOligo}(msa1, 5:8, false, Oligo("ACGT"), 3, tm3, -5.0, 0.5, 0.0)
        r4 = Primer{DegenOligo}(msa2, 5:8, false, Oligo("ACGT"), 3, tm1, -5.0, 0.5, 0.0)
        r5 = Primer{DegenOligo}(msa1, 5:8, false, Oligo("ACGT"), 3, tm2, -5.0, 0.5, 0.0)

        # Valid pair
        pairs = best_pairs([f1, r1])
        @test length(pairs) == 1
        @test pairs[1].forward === f1
        @test pairs[1].reverse === r1

        # Overlapping primers
        @test isempty(best_pairs([f1, r2]))

        # Tm difference too large (default max_tm_diff=4.0)
        @test isempty(best_pairs([f1, r3]))

        # Tm difference acceptable
        @test length(best_pairs([f1, r3]; max_tm_diff = 6.0)) == 1

        # Amplicon length filter (f1=1:4, r1=5:8 -> amplicon = 8 - 1 + 1 = 8)
        @test isempty(best_pairs([f1, r1]; amplicon_len = 1:7))
        @test length(best_pairs([f1, r1]; amplicon_len = 8:10)) == 1
        @test length(best_pairs([f1, r1]; amplicon_len = 6:2:10)) == 1
        @test_throws ArgumentError best_pairs([f1, r1]; amplicon_len = -1:5)
        @test_throws ArgumentError best_pairs([f1, r1]; amplicon_len = 5:3)
        @test_throws ArgumentError best_pairs([f1, r1]; max_tm_diff = -1.0)
        @test_throws ArgumentError best_pairs([f1, r1]; max_tm_diff = NaN)
        @test_throws ArgumentError best_pairs([f1, r1]; max_tm_diff = Inf)

        # Invalid MSA
        @test_throws ArgumentError best_pairs([f1, r4])

        # No forwards / no reverses -> empty result
        @test isempty(best_pairs([r1]))   # only reverses
        @test isempty(best_pairs([f1]))   # only forwards

        # Empty list
        @test isempty(best_pairs(Primer{DegenOligo}[]))

        # Sort by Tm diff (explicit and default)
        pairs_sorted = best_pairs([f1, r1, r5]; sortby = :tm_diff)
        @test length(pairs_sorted) == 2
        @test pairs_sorted[1].reverse === r1 # diff 0.0
        @test pairs_sorted[2].reverse === r5 # diff 1.0
        pairs_default = best_pairs([f1, r1, r5])
        @test pairs_default[1].reverse === r1
        @test pairs_default[2].reverse === r5

        # Sort by mean Tm and invalid sortby
        f_high = Primer{DegenOligo}(msa1, 1:4, true, Oligo("ACGT"), 3, tm3, -5.0, 0.5, 0.0)
        pairs_tm = best_pairs([f_high, r1, f1, r5]; sortby = :tm)
        @test length(pairs_tm) == 3
        @test all((pairs_tm[i].forward.tm.mean + pairs_tm[i].reverse.tm.mean) <=
                  (pairs_tm[i+1].forward.tm.mean + pairs_tm[i+1].reverse.tm.mean) for i in 1:2)
        @test_throws ArgumentError best_pairs([f1, r1]; sortby = :bad)
    end

    @testset "Adapter Management" begin
        # Ensure we start with a clean state
        setAdapters!()
        @test isnothing(getAdapters())

        # Set via strings
        setAdapters!("AAA", "TTT")
        @test getAdapters() == PrimerAdapters("AAA", "TTT")

        # Set via Oligo
        setAdapters!(PrimerAdapters(Oligo("CCC"), Oligo("GGG")))
        @test getAdapters() == PrimerAdapters(Oligo("CCC"), Oligo("GGG"))

        # Invalid adapter strings are rejected
        @test_throws ErrorException setAdapters!("XYZ", "AAA")

        # Reset
        setAdapters!()
        @test isnothing(getAdapters())

        # Global adapters are picked up by default Primer construction
        msa_v = MSA(["AACCGTTA", "AACCGTTA"])
        setAdapters!("AAA", "TTT")
        p_fwd = Primer(msa_v, 1:8; max_dg_drop = Inf)
        p_rev = Primer(msa_v, 1:8; is_forward = false, max_dg_drop = Inf)
        @test String(p_fwd) == "AAAAACCGTTA"
        @test String(p_rev) == "TTTTAACGGTT"
        @test p_fwd.adapter == Oligo("AAA", "Custom Fwd Adapter")
        @test p_rev.adapter == Oligo("TTT", "Custom Rev Adapter")
        setAdapters!()
        @test isnothing(Primer(msa_v, 1:8).adapter)
    end

    @testset "Primer Constructor & Hooks" begin
        msa = MSA(["ACGTACGT", "ACGTACGT"])

        # 1. Basic constructor with default kwargs
        p1 = Primer(msa, 1:8)
        @test p1 isa Primer{Oligo}
        @test isnothing(p1.adapter)
        @test String(p1) == "ACGTACGT"
        @test p1.dg == SeqFold.dg("ACGTACGT"; temp = 37.0, molecule = :dna)

        # Explicit ΔG conditions and salt
        p_pcr = Primer(msa, 1:8; dg_conds = :pcr)
        @test p_pcr.dg == SeqFold.dg("ACGTACGT"; temp = 37.0, molecule = :dna,
            conditions = SeqFold.MeltingConditions(:pcr))
        p_fold = Primer(msa, 1:8; dg_conds = SeqFold.FoldingConditions(Na = 100.0))
        @test p_fold.dg == SeqFold.dg("ACGTACGT"; temp = 37.0, molecule = :dna,
            conditions = SeqFold.FoldingConditions(Na = 100.0))
        p_salt = Primer(msa, 1:8; dg_salt = 100.0)
        @test p_salt.dg == SeqFold.dg("ACGTACGT"; temp = 37.0, molecule = :dna,
            salt = 100.0)
        @test_throws ArgumentError Primer(msa, 1:8; dg_conds = :pcr, dg_salt = 100.0)
        @test_throws ArgumentError Primer(msa, 1:8; dg_salt = 10.0)
        @test_throws ArgumentError Primer(msa, 1:8; dg_mode = :average)
        @test_throws ArgumentError Primer(msa, 1:8; dg_mode = :mean)

        # Degenerate ΔG aggregation: effective ensemble vs worstcase
        msa_deg = MSA(["GCGCGCGCGCGCGCGC", "GCGCGCGCGCGCGCGA"])
        p_ens = Primer(msa_deg, 1:16; dg_mode = :ensemble)
        p_wc = Primer(msa_deg, 1:16; dg_mode = :worstcase)
        @test p_ens.consensus isa DegenOligo
        @test p_ens.dg == SeqFold.dg(p_ens.consensus; temp = 37.0, mode = :ensemble)
        @test p_wc.dg == SeqFold.dg(p_wc.consensus; temp = 37.0, mode = :worstcase)
        @test p_wc.dg < p_ens.dg

        # 2. Constructor with explicit adapter_pair
        p2 = Primer(msa, 1:8; adapter_pair = PrimerAdapters("GGG", "CCC"), max_dg_drop = Inf)
        @test p2.adapter == Oligo("GGG")
        @test String(p2) == "GGGACGTACGT" # Check that adapter was added to the 5' end

        # Adapter ΔG is computed at dg_temp for both consensus and full sequence
        adp = PrimerAdapters("GGG", "CCC")
        p_adp = Primer(msa, 1:8; adapter_pair = adp, dg_temp = 50.0, max_dg_drop = Inf)
        @test p_adp.dg == SeqFold.dg("GGGACGTACGT"; temp = 50.0, molecule = :dna)
        @test_throws ArgumentError Primer(msa, 1:8; adapter_pair = adp, dg_temp = 50.0, max_dg_drop = -100.0)
        p_adp_cond = Primer(msa, 1:8; adapter_pair = adp, dg_conds = :pcr, max_dg_drop = Inf)
        @test p_adp_cond.dg == SeqFold.dg("GGGACGTACGT"; temp = 37.0, molecule = :dna,
            conditions = SeqFold.MeltingConditions(:pcr))

        # 3. Constructor with custom description (descr)
        p3 = Primer(msa, 1:8; descr = "MyCustomPrimer")
        @test description(p3) == "MyCustomPrimer"

        # 4. Error when gaps are present in consensus
        # If both sequences have gaps in the interval, sum(p) will be 0.0 < 0.5 -> '-'
        msa_gap = MSA(["A---ACGT", "T---TGCA"])
        @test_throws ArgumentError Primer(msa_gap, 1:4)
    end

    @testset "Reannotation" begin
        msa = MSA(["ACGTACGT", "ACGTACGT"])
        tm = (mean = 55.0, quantile = (53.0, 57.0), min = 53.0, max = 57.0)

        p1 = Primer{DegenOligo}(msa, 1:4, true, Oligo("ACGT", "OldFwd"), 3, tm, -5.0, 0.5, 0.0)
        p2 = Primer{DegenOligo}(msa, 5:8, false, Oligo("TGCA", "OldRev"), 3, tm, -5.0, 0.5, 0.0)

        # Reannotation of a single primer (immutability)
        p1_new = reannotated(p1, "NewFwd")
        @test p1_new.pos == p1.pos
        @test p1_new.tm == p1.tm
        @test description(p1_new) == "NewFwd"
        @test description(p1) == "OldFwd" # Original unchanged

        # Reannotation of a pair
        pair = Amplicon(p1, p2)
        pair_new = reannotated(pair, "PairAnnot")
        @test description(pair_new.forward) == "PairAnnot"
        @test description(pair_new.reverse) == "PairAnnot"

        # Oligo-typed primer, empty annotation, and adapter preservation
        p_oligo = Primer{Oligo}(msa, 1:4, true, Oligo("ACGT", "OldOligo"), 3, tm, -5.0, 0.5, 0.0)
        @test reannotated(p_oligo, "NewOligo") isa Primer{Oligo}
        @test description(reannotated(p_oligo, "NewOligo")) == "NewOligo"
        @test description(reannotated(p_oligo, "")) == ""
        p_with_adapter = Primer{DegenOligo}(msa, 1:4, true, Oligo("ACGT", "Old"), 3, tm, -5.0, 0.5, 0.0, Oligo("GGG"))
        @test reannotated(p_with_adapter, "New").adapter == Oligo("GGG")
    end

    @testset "pseudoblast" begin
        # MSA with forward and reverse (reverse-complement) matches
        msa = MSA([
            "ATTGGTTCCCCCCCCCCCCCCAACCAAT",
            "ATTGGTACCCCCCCCCCCCCCTACCAAT"
        ])

        # 1. Exact match (should find 2 hits: forward and reverse-complement)
        hits = pseudoblast(msa, "ATTGGTT")
        @test length(hits) == 2
        @test :forward in [h.strand for h in hits]
        @test :reverse in [h.strand for h in hits]

        # 2. High threshold (no partial matches)
        hits_none = pseudoblast(msa, "ATTGGTT", 0.99)
        @test isempty(hits_none)

        # 3. Low threshold
        hits_partial = pseudoblast(msa, "ATTGGTT", 0.8)
        @test !isempty(hits_partial)
        @test all(h.identity ≈ 0.9285714285714286 for h in hits_partial)

        # 4. Query as a Primer object
        p = Primer(msa, 1:8; descr="query")
        hits_p = pseudoblast(msa, p)
        @test length(hits_p) == 2

        # 5. Edge cases
        @test isempty(pseudoblast(msa, "")) # Empty query
        @test isempty(pseudoblast(msa, "ACGTACGTACGTACGTACGTACGT")) # Too long query
        @test length(pseudoblast(msa, "attggtt")) == 2 # Lowercase query normalized
        @test_throws ArgumentError pseudoblast(msa, "ATTGGTT", -0.1)
        @test_throws ArgumentError pseudoblast(msa, "ATTGGTT", 1.5)
        @test_throws ErrorException pseudoblast(msa, "ATT-GTT")

        # Degenerate query and gapped low-depth columns
        msa_const = MSA(["ACGT", "ACGT"])
        hits_deg = pseudoblast(msa_const, "ACNT", 0.6)
        @test !isempty(hits_deg)
        @test all(h.identity >= 0.6 for h in hits_deg)
        msa_gapped = MSA(["AC-T", "AC-T"])
        @test isempty(pseudoblast(msa_gapped, "ACGT")) # <=? threshold window has low depth

        # Hit type validation
        @test PseudoBlastHit(1:3, :forward, 1) isa PseudoBlastHit
        @test_throws ArgumentError PseudoBlastHit(1:0, :forward, 0.9)
        @test_throws ArgumentError PseudoBlastHit(1:3, :sideways, 0.9)
        @test_throws ArgumentError PseudoBlastHit(1:3, :forward, -0.1)
        @test_throws ArgumentError PseudoBlastHit(1:3, :forward, 1.1)
        @test_throws ArgumentError PseudoBlastHit(1:3, :forward, NaN)
    end

    @testset "Non-specific binding check" begin
        # MSA with exact off-target duplications
        msa_exact = MSA(["ACGTACGTGGGGACGTACGT", "ACGTACGTGGGGACGTACGT"])
        # Target 1:8 (ACGTACGT). Off-target at 13:20 (ACGTACGT).
        primer_exact = "ACGTACGT"

        @test DePPA.Primers._has_nonspecific_match(
            primer_exact,
            msa_exact,
            1:8;
            min_identity = 0.8,
        )
        @test DePPA.Primers._has_nonspecific_match(
            primer_exact,
            msa_exact,
            1:8;
            min_identity = 1.0,
        )

        # MSA with partial off-target (75% identity: 6/8 matches)
        # ACGTACGT vs ACGGAGGT -> 6/8 match = 0.75
        msa_partial = MSA(["ACGTACGTGGGGACGGAGGT", "ACGTACGTGGGGACGGAGGT"])
        @test !DePPA.Primers._has_nonspecific_match(
            primer_exact,
            msa_partial,
            1:8;
            min_identity = 0.8,
        )
        @test DePPA.Primers._has_nonspecific_match(
            primer_exact,
            msa_partial,
            1:8;
            min_identity = 0.7,
        )

        # MSA with reverse complement off-target
        # Target: AAAAAAAA (1:8)
        # RC of AAAAAAAA is TTTTTTTT. Located at 13:20.
        msa_rc = MSA(["AAAAAAAATTTTCCCCTTTTTTTT", "AAAAAAAATTTTCCCCTTTTTTTT"])
        primer_a = "AAAAAAAA"
        @test DePPA.Primers._has_nonspecific_match(
            primer_a,
            msa_rc,
            1:8;
            min_identity = 0.8,
        )

        # Clean MSA (no off-targets)
        msa_clean = MSA(["AAAAAAAATTTTCCCCGGGG", "AAAAAAAATTTTCCCCGGGG"])
        @test !DePPA.Primers._has_nonspecific_match(
            primer_a,
            msa_clean,
            1:8;
            min_identity = 0.8,
        )

        # Make sure it doesn't flag the target itself as off-target
        @test !DePPA.Primers._has_nonspecific_match(
            primer_a,
            msa_clean,
            1:8;
            min_identity = 1.0,
        )

        # Empty, lowercase, too-long and invalid-threshold cases
        @test !DePPA.Primers._has_nonspecific_match("", msa_clean, 1:8)
        @test !DePPA.Primers._has_nonspecific_match("aaaaaaaa", msa_clean, 1:8)
        @test !DePPA.Primers._has_nonspecific_match(repeat("A", 30), msa_clean, 1:8)
        @test DePPA.Primers._has_nonspecific_match(primer_a, msa_clean)
        @test_throws ArgumentError DePPA.Primers._has_nonspecific_match(
            primer_a,
            msa_clean,
            1:8;
            min_identity = 1.5,
        )
    end

    @testset "construct_primers Advanced" begin
        # Use MSA from previous tests
        seq1 = "GATCTGTAATGAGCGGCAGACCGACCGCGAATTAGACCTCGCCGAAGCCCTGGCCGCCAAGCTCAATTCGAAGCTCATTCAC----"
        seq2 = "CATTTGCAACGAGCGTCAGACCGACCGCGAACTCGACCTGGCCGAAGCGCTGGCTGCCAAACTCAATTCTAAGCTCATC-------"
        seq3 = "CATTTGTAACGAGCGTCAGACCGACCGTGAACTCGACCTCGCCGA-------GCTGCCAAACTCAATTCCAAGCTCATCCACTT--"
        seq4 = "---CTGTAACGAGCGGCAGACTGACCGAGAATTAGACCTCGCTGAAGCGCTGGCCGCCAAGCTCAATTCGAAGCTCATTCACTTTG"
        seq5 = "----TGTAACGAGCGGCAGACTGACCGAGAATTAGACCTCGCTGAAGCGCTGGCCGCCAAGCTCAATTCGAAGCTCATTCACTTAG"
        msa_1 = MSA([seq1, seq2, seq3, seq4, seq5])

        @testset "Negative MSA & Adapters" begin
            # 1. negative_msa validation branch
            @test_throws ArgumentError construct_primers(msa_1; negative_msa=[(msa_1, 1.5)])
            
            # 2. _evaluate filtering branch: if !isempty(negative_msa)
            # Use PERFECT MSA (no gaps or degeneracies).
            # Any primer generated from it will 100% match it.
            msa_clean = MSA(["ACGTACGTACGTACGTACGT", "ACGTACGTACGTACGTACGT"])
            
            # Pass it as negative with threshold 1.0 (strict 100% match)
            primers_neg = construct_primers(msa_clean; negative_msa=[(msa_clean, 1.0)])
            @test isempty(primers_neg) # All primers should be rejected

            # 3. if !isnothing(adapter_pair) branch - rejection by max_dg_drop
            adp = PrimerAdapters(Oligo("GCGCGC", "FwdAdp"), Oligo("GCGCGC", "RevAdp"))
            
            # max_dg_drop = -100.0 means that the condition (final_dg - dg_val) < 100.0
            # will trigger for any primer (since the ΔG difference is actually units).
            # Thus we test the rejection mechanics itself, independent of thermodynamics.
            primers_adp_strict = construct_primers(msa_1; adapter_pair=adp, offtarget_reject_threshold=0.9, max_dg_drop=-100.0)
            @test isempty(primers_adp_strict)
            
            # max_dg_drop = 100.0 means that the condition (final_dg - dg_val) < -100.0
            # will never trigger, so all primers with adapter will pass the filter.
            primers_adp = construct_primers(msa_1; adapter_pair=adp, offtarget_reject_threshold=0.9, max_dg_drop=100.0)
            @test !isempty(primers_adp)
            @test all(!isnothing(p.adapter) for p in primers_adp)
            @test all(p.is_forward ? p.adapter == adp.forward : p.adapter == adp.reverse for p in primers_adp)
        end
    end

    @testset "best_pairs Advanced" begin
        msa_sort = MSA(["ACGTACGTACGTACGTACGT", "ACGTACGTACGTACGTACGT"])
        tm1 = (mean = 55.0, quantile = (53.0, 57.0), min = 53.0, max = 57.0)
        tm2 = (mean = 56.0, quantile = (54.0, 58.0), min = 54.0, max = 58.0)
        
        # 4 primers: 2 forward, 2 reverse
        f1 = Primer{DegenOligo}(msa_sort, 1:4, true, Oligo("ACGT"), 3, tm1, -5.0, 0.5, 0.0)
        f2 = Primer{DegenOligo}(msa_sort, 5:8, true, Oligo("ACGT"), 3, tm2, -5.0, 0.5, 0.0)
        r1 = Primer{DegenOligo}(msa_sort, 13:16, false, Oligo("ACGT"), 3, tm1, -5.0, 0.5, 0.0)
        r2 = Primer{DegenOligo}(msa_sort, 17:20, false, Oligo("ACGT"), 3, tm2, -5.0, 0.5, 0.0)
        primers_all = [f1, f2, r1, r2]

        @testset "Sorting" begin
            # Sort by :startpos (f1=1, f2=5)
            pairs_startpos = best_pairs(primers_all; sortby=:startpos)
            @test first(pairs_startpos[1].forward.pos) < first(pairs_startpos[end].forward.pos)
            
            # Sort by :length (f2->r1 = 12bp, f1->r2 = 20bp)
            pairs_length = best_pairs(primers_all; sortby=:length)
            len1 = last(pairs_length[1].reverse.pos) - first(pairs_length[1].forward.pos) + 1
            len_end = last(pairs_length[end].reverse.pos) - first(pairs_length[end].forward.pos) + 1
            @test len1 < len_end
        end

        @testset "Nested Pairs (construct_primers)" begin
            s = "AGTCTATTCATGTGGTTTTCCTGTAAAGCAGGGGACCATAACTGATACAGCTTGGGTCCGACAATTAACTTAGCACAGTTTCTGAATTGCTTGCCCATCCTGGTACATCGCATATCCACG"
            msa_n = MSA([s, s])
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
            tm = (mean = 55.0, quantile = (53.0, 57.0), min = 53.0, max = 57.0)
            flank_f = Primer{DegenOligo}(msa_n, 40:45, true, Oligo("ACGTAC"), 3, tm, -5.0, 0.5, 0.0)
            flank_r = Primer{DegenOligo}(msa_n, 75:80, false, Oligo("ACGTAC"), 3, tm, -5.0, 0.5, 0.0)
            flank = Amplicon(flank_f, flank_r)

            inner = construct_primers(msa_n; relaxed..., nested_pair = (flank, -5))
            @test !isempty(inner)
            @test all(first(p.pos) >= 45 && last(p.pos) <= 75 for p in inner)

            outer = construct_primers(msa_n; relaxed..., nested_pair = (flank, 5))
            @test !isempty(outer)
            @test all(p.is_forward ? last(p.pos) <= 34 : first(p.pos) >= 86 for p in outer)

            msa_other = MSA([join(fill('A', 120))])
            other_f = Primer{DegenOligo}(msa_n, 40:45, true, Oligo("ACGTAC"), 3, tm, -5.0, 0.5, 0.0)
            bad_flank = Amplicon(other_f, Primer{DegenOligo}(msa_other, 75:80, false, Oligo("AAAAAA"), 3, tm, -5.0, 0.5, 0.0))
            @test_throws ArgumentError construct_primers(msa_n; relaxed..., nested_pair = (bad_flank, 0))
            @test_throws ArgumentError construct_primers(msa_n; relaxed..., nested_pair = (flank, -30))
            @test_throws ArgumentError construct_primers(msa_n; relaxed..., nested_pair = (flank, -20))

            f_late = Primer{DegenOligo}(msa_n, 5:10, true, Oligo("ACGTAC"), 3, tm, -5.0, 0.5, 0.0)
            @test_throws ArgumentError construct_primers(msa_n; relaxed..., nested_pair = ((Amplicon(f_late, flank_r)), 10))
            f_short = Primer{DegenOligo}(msa_n, 15:20, true, Oligo("ACGTAC"), 3, tm, -5.0, 0.5, 0.0)
            @test_throws ArgumentError construct_primers(msa_n; relaxed..., nested_pair = ((Amplicon(f_short, flank_r)), 5))
            r_late = Primer{DegenOligo}(msa_n, 110:115, false, Oligo("ACGTAC"), 3, tm, -5.0, 0.5, 0.0)
            @test_throws ArgumentError construct_primers(msa_n; relaxed..., nested_pair = ((Amplicon(flank_f, r_late)), 10))
            r_short = Primer{DegenOligo}(msa_n, 100:105, false, Oligo("ACGTAC"), 3, tm, -5.0, 0.5, 0.0)
            @test_throws ArgumentError construct_primers(msa_n; relaxed..., nested_pair = ((Amplicon(flank_f, r_short)), 10))
        end

        @testset "Nested Pairs (best_pairs)" begin
            # Flanking pair: 3:6 and 15:18
            f_flank = Primer{DegenOligo}(msa_sort, 3:6, true, Oligo("ACGT"), 3, tm1, -5.0, 0.5, 0.0)
            r_flank = Primer{DegenOligo}(msa_sort, 15:18, false, Oligo("ACGT"), 3, tm1, -5.0, 0.5, 0.0)
            flank_pair = Amplicon(f_flank, r_flank)

            # 1. MSA validation for flanking pair
            msa_other = MSA(["TTTTTTTT", "TTTTTTTT"])
            f_other = Primer{DegenOligo}(msa_other, 1:4, true, Oligo("TTTT"), 3, tm1, -5.0, 0.5, 0.0)
            r_other = Primer{DegenOligo}(msa_other, 5:8, false, Oligo("AAAA"), 3, tm1, -5.0, 0.5, 0.0)
            @test_throws ArgumentError best_pairs(primers_all; nested_pair=(Amplicon(f_other, r_other), 0))
            
            # 2. Validation: amp_start > amp_stop
            f_oob = Primer{DegenOligo}(msa_sort, 15:18, true, Oligo("ACGT"), 3, tm1, -5.0, 0.5, 0.0)
            r_oob = Primer{DegenOligo}(msa_sort, 1:4, false, Oligo("ACGT"), 3, tm1, -5.0, 0.5, 0.0)
            @test_throws ArgumentError best_pairs(primers_all; nested_pair=(Amplicon(f_oob, r_oob), 0))

            # 3. Validation: offset < 0 out of bounds (nesting region goes negative)
            @test_throws ArgumentError best_pairs(primers_all; nested_pair=(flank_pair, -10))
            # 4. Validation: offset < 0 amplicon_len too large
            @test_throws ArgumentError best_pairs(primers_all; nested_pair=(flank_pair, -1), amplicon_len=20:30)

            # 5. Validation: offset > 0 amplicon_len too small (min amplicon larger than theoretical)
            @test_throws ArgumentError best_pairs(primers_all; nested_pair=(flank_pair, 5), amplicon_len=1:10)

            # Offset 0 validates the flanking pair but does not filter
            @test best_pairs(primers_all; nested_pair=(flank_pair, 0)) == best_pairs(primers_all)
            @test_throws ArgumentError best_pairs(primers_all; nested_pair=(Amplicon(f_other, r_other), 0))

            # Exact outer boundary: strict inequality on both sides
            msa_b = MSA([repeat("ACGT", 10), repeat("ACGT", 10)])
            flank_b = Amplicon(Primer{DegenOligo}(msa_b, 10:13, true, Oligo("ACGT"), 3, tm1, -5.0, 0.5, 0.0), Primer{DegenOligo}(msa_b, 28:31, false, Oligo("ACGT"), 3, tm1, -5.0, 0.5, 0.0))
            f_boundary = Primer{DegenOligo}(msa_b, 1:5, true, Oligo("ACGTA"), 3, tm1, -5.0, 0.5, 0.0)
            r_good = Primer{DegenOligo}(msa_b, 34:40, false, Oligo("ACGTACG"), 3, tm1, -5.0, 0.5, 0.0)
            @test isempty(best_pairs([f_boundary, r_good]; nested_pair=(flank_b, 5)))
            f_good = Primer{DegenOligo}(msa_b, 1:4, true, Oligo("ACGT"), 3, tm1, -5.0, 0.5, 0.0)
            r_boundary = Primer{DegenOligo}(msa_b, 33:40, false, Oligo("ACGTACGT"), 3, tm1, -5.0, 0.5, 0.0)
            @test isempty(best_pairs([f_good, r_boundary]; nested_pair=(flank_b, 5)))

            # 6. Filtering: offset < 0 (Inner pairs)
            # bounds: 3-(-1)=4, 18+(-1)=17.
            # f1(1:4) excluded (first=1 < 4). f2(5:8) included.
            # r1(13:16) included. r2(17:20) excluded (last=20 > 17).
            inner_pairs = best_pairs(primers_all; nested_pair=(flank_pair, -1))
            @test length(inner_pairs) == 1
            @test inner_pairs[1].forward === f2
            @test inner_pairs[1].reverse === r1

            # 7. Filtering: offset > 0 (Outer pairs)
            msa_outer = MSA([repeat("ACGT", 10), repeat("ACGT", 10)]) # length 40
            f1_out = Primer{DegenOligo}(msa_outer, 1:4, true, Oligo("ACGT"), 3, tm1, -5.0, 0.5, 0.0)
            f2_out = Primer{DegenOligo}(msa_outer, 16:19, true, Oligo("ACGT"), 3, tm2, -5.0, 0.5, 0.0)
            r1_out = Primer{DegenOligo}(msa_outer, 22:25, false, Oligo("ACGT"), 3, tm1, -5.0, 0.5, 0.0)
            r2_out = Primer{DegenOligo}(msa_outer, 37:40, false, Oligo("ACGT"), 3, tm2, -5.0, 0.5, 0.0)
            primers_outer = [f1_out, f2_out, r1_out, r2_out]
            
            f_flank_out = Primer{DegenOligo}(msa_outer, 10:13, true, Oligo("ACGT"), 3, tm1, -5.0, 0.5, 0.0)
            r_flank_out = Primer{DegenOligo}(msa_outer, 28:31, false, Oligo("ACGT"), 3, tm1, -5.0, 0.5, 0.0)
            flank_pair_out = Amplicon(f_flank_out, r_flank_out)
            
            # bounds: 10-5=5, 28+5=33.
            # f1(1:4) included (last=4 < 5). f2(16:19) excluded (last=19 >= 5).
            # r1(22:25) excluded (first=22 <= 33). r2(37:40) included (first=37 > 33).
            outer_pairs = best_pairs(primers_outer; nested_pair=(flank_pair_out, 5))
            @test length(outer_pairs) == 1
            @test outer_pairs[1].forward === f1_out
            @test outer_pairs[1].reverse === r2_out
        end
    end

    @testset "Nested PCR constructor" begin
        msa, blocks = _planted_nested_msa()
        tm = (mean = 55.0, quantile = (53.0, 57.0), min = 53.0, max = 57.0)
        outer = Amplicon(Primer{DegenOligo}(msa, blocks.outer_fwd, true, Oligo("A"^20), 3, tm, -5.0, 0.5, 0.0), Primer{DegenOligo}(msa, blocks.outer_rev, false, Oligo("A"^20), 3, tm, -5.0, 0.5, 0.0))
        kw = (
            length_range = 20:20,
            gc_range = 35:65,
            tm_range = 40:70,
            min_delta_g = -100.0,
            min_msadepth = 0.6,
            max_oligo_variants = 10,
            offtarget_reject_threshold = 0.9,
            tail_length = 3,
            head_degen_pos = 1,
            tail_degen_pos = 0,
        )

        # Explicit planted outer pair: inner pair sits inside shrunk amplicon
        res = construct_nested_primers(
            msa;
            outer_pair = outer,
            inner_margin = 8,
            inner_construct_kwargs = kw,
            inner_pair_kwargs = (; amplicon_len = 20:120),
        )
        @test length(res) == 1
        @test res[1] isa NestedAmplicon
        @test res[1].outer.forward.pos == blocks.outer_fwd
        @test res[1].outer.reverse.pos == blocks.outer_rev
        inner = res[1].inner
        @test inner.forward.is_forward && !inner.reverse.is_forward
        @test first(outer.forward.pos) + 8 <= first(inner.forward.pos) <= last(inner.forward.pos) <
              first(inner.reverse.pos) <= last(inner.reverse.pos) <= last(outer.reverse.pos) - 8

        # Automatic outer selection
        auto = construct_nested_primers(
            msa;
            inner_margin = 8,
            max_outer_pairs = 2,
            outer_construct_kwargs = kw,
            outer_pair_kwargs = (; amplicon_len = 130:160),
            inner_construct_kwargs = kw,
            inner_pair_kwargs = (; amplicon_len = 20:120),
            sortby = :tm,
        )
        @test 1 <= length(auto) <= 2
        for x in auto
            @test x isa NestedAmplicon
            @test x.outer.forward.is_forward && !x.outer.reverse.is_forward
            @test x.inner.forward.is_forward && !x.inner.reverse.is_forward
            @test first(x.outer.forward.pos) + 8 <= first(x.inner.forward.pos) <= last(x.inner.forward.pos) <
                  first(x.inner.reverse.pos) <= last(x.inner.reverse.pos) <= last(x.outer.reverse.pos) - 8
        end

        # No room for an inner primer under the margin => empty result
        narrow_outer = Amplicon(Primer{DegenOligo}(msa, blocks.outer_fwd, true, Oligo("A"^20), 3, tm, -5.0, 0.5, 0.0), Primer{DegenOligo}(msa, 35:54, false, Oligo("A"^20), 3, tm, -5.0, 0.5, 0.0))
        @test isempty(construct_nested_primers(
            msa;
            outer_pair = narrow_outer,
            inner_margin = 20,
            inner_construct_kwargs = kw,
        ))

        # No outer candidates => empty result
        empty_kw = merge(kw, (; gc_range = 100:100))
        @test isempty(construct_nested_primers(
            msa;
            inner_margin = 8,
            outer_construct_kwargs = empty_kw,
            inner_construct_kwargs = kw,
        ))

        # Argument validation
        @test_throws ArgumentError construct_nested_primers(msa; outer_pair = outer, inner_margin = -1)
        @test_throws ArgumentError construct_nested_primers(msa; outer_pair = outer, max_outer_pairs = 0)
        @test_throws ArgumentError construct_nested_primers(msa; outer_pair = outer, sortby = :bad)
        @test_throws ArgumentError construct_nested_primers(msa; outer_pair = Amplicon(outer.reverse, outer.forward))
        msa2 = MSA([repeat("ACGT", 40), repeat("ACGT", 40)])
        other_outer = Amplicon(Primer{DegenOligo}(msa2, 1:20, true, Oligo("A"^20), 3, tm, -5.0, 0.5, 0.0), Primer{DegenOligo}(msa2, 100:119, false, Oligo("A"^20), 3, tm, -5.0, 0.5, 0.0))
        @test_throws ArgumentError construct_nested_primers(msa; outer_pair = other_outer)
        overlap_outer = Amplicon(Primer{DegenOligo}(msa, 12:31, true, Oligo("A"^20), 3, tm, -5.0, 0.5, 0.0), Primer{DegenOligo}(msa, 20:39, false, Oligo("A"^20), 3, tm, -5.0, 0.5, 0.0))
        @test_throws ArgumentError construct_nested_primers(msa; outer_pair = overlap_outer)
    end

    @testset "Differential Primers" begin
        msa = _planted_differential_msa()
        kw = (
            length_range = 12:12,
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

        # Unified pair/design hierarchy
        @test AbstractNestedAmplicon <: AbstractAmplicon
        @test !(DifferentialSite <: AbstractAmplicon)
        @test DifferentialPrimer <: AbstractPrimer
        @test DifferentialAmplicon <: AbstractAmplicon
        @test NestedAmplicon <: AbstractNestedAmplicon
        @test NestedDifferentialAmplicon <: AbstractNestedAmplicon

        # Validation of subset and differential parameters
        @test_throws ArgumentError construct_differential_primers(msa, Int[]; kw...)
        @test_throws ArgumentError construct_differential_primers(msa, [0]; kw...)
        @test_throws ArgumentError construct_differential_primers(msa, [6]; kw...)
        @test_throws ArgumentError construct_differential_primers(msa, [1, 1]; kw...)
        @test_throws ArgumentError construct_differential_primers(msa, 1:5; kw...)
        @test_throws ArgumentError construct_differential_primers(msa, [true, true, false, false]; kw...)
        @test_throws ArgumentError construct_differential_primers(msa, ["a"]; kw...)
        @test_throws ArgumentError construct_differential_primers(msa, [1, 2]; min_overlap = 0.0, kw...)
        @test_throws ArgumentError construct_differential_primers(msa, [1, 2]; max_tm_diff = -1.0, kw...)
        @test_throws ArgumentError construct_differential_primers(msa, [1, 2]; min_discrimination = -1.0, kw...)
        @test_throws ArgumentError construct_differential_primers(msa, [1, 2]; min_exclusive_positions = 0, kw...)
        @test_throws ArgumentError construct_differential_primers(msa, [1, 2]; sortby = :bad, kw...)

        sites = construct_differential_primers(msa, [1, 2]; kw...)
        @test !isempty(sites)
        @test all(s -> s isa DifferentialSite, sites)
        @test issorted(sites; by = d -> d.discrimination, rev = true)
        @test any(d -> d.subset_primer.is_forward, sites)
        @test any(d -> !d.subset_primer.is_forward, sites)
        for s in sites
            sp, op = s.subset_primer, s.other_primer
            @test sp.is_forward == op.is_forward
            len_sp = length(sp.pos)
            len_op = length(op.pos)
            @test abs(len_sp - len_op) <= 3
            ov = length(intersect(sp.pos, op.pos))
            @test ov / max(len_sp, len_op) >= 0.8 - 1e-12
            @test abs(sp.tm.mean - op.tm.mean) <= 4.0 + 1e-9
            @test abs(sp.dg - op.dg) <= 2.0 + 1e-9
            @test abs(sp.gc - op.gc) <= 0.1 + 1e-9
            @test s.subset_primer.target_binding >= 0.75 - 1e-12
            @test s.other_primer.target_binding >= 0.75 - 1e-12
            @test s.subset_primer.target_binding > s.subset_primer.cross_binding
            @test s.other_primer.target_binding > s.other_primer.cross_binding
            @test s.discrimination >= 0.05 - 1e-12
            @test s.subset_primer.target_indices == [1, 2]
            @test s.subset_primer.other_indices == [3, 4, 5]
            @test DePPA.Primers._diff_exclusive_positions(sp, op) >= 1
        end

        mask = BitVector([true, true, false, false, false])
        sites_mask = construct_differential_primers(msa, mask; kw...)
        @test length(sites_mask) == length(sites)

        pairs = construct_differential_amplicons(sites; amplicon_len = 45:70)
        @test !isempty(pairs)
        @test all(p -> p isa DifferentialAmplicon, pairs)
        @test issorted(pairs; by = d -> d.discrimination, rev = true)
        for p in pairs
            @test p.subset.forward.is_forward && !p.subset.reverse.is_forward
            @test p.other.forward.is_forward && !p.other.reverse.is_forward
            @test last(p.subset.forward.pos) < first(p.subset.reverse.pos)
            @test last(p.other.forward.pos) < first(p.other.reverse.pos)
            amp_s = last(p.subset.reverse.pos) - first(p.subset.forward.pos) + 1
            amp_o = last(p.other.reverse.pos) - first(p.other.forward.pos) + 1
            @test amp_s in 45:70 && amp_o in 45:70
            @test abs(p.subset.forward.tm.mean - p.subset.reverse.tm.mean) <= 4.0 + 1e-9
            @test abs(p.other.forward.tm.mean - p.other.reverse.tm.mean) <= 4.0 + 1e-9
            @test p.subset_binding >= 0.75 - 1e-12
            @test p.other_binding >= 0.75 - 1e-12
            @test p.subset_binding > p.subset_cross_binding
            @test p.other_binding > p.other_cross_binding
            @test p.discrimination <= min(p.forward_site.discrimination, p.reverse_site.discrimination) + 1e-12
            @test isapprox(
                p.discrimination,
                min(
                    p.forward_site.discrimination,
                    p.reverse_site.discrimination,
                    p.subset_binding - p.subset_cross_binding,
                    p.other_binding - p.other_cross_binding,
                );
                atol = 1e-12,
            )
        end
        @test_throws ArgumentError construct_differential_amplicons(sites; amplicon_len = -1:5)
        @test_throws ArgumentError construct_differential_amplicons(sites; max_tm_diff = -1.0)
        @test_throws ArgumentError construct_differential_amplicons(sites; min_binding = 1.1)
        @test_throws ArgumentError construct_differential_amplicons(sites; min_discrimination = -1.0)
        @test_throws ArgumentError construct_differential_amplicons(sites; sortby = :bad)

        pairs_convenience = construct_differential_amplicons(
            msa, [1, 2]; site_kwargs = kw, amplicon_len = 45:70,
        )
        @test length(pairs_convenience) == length(pairs)

        nested = construct_nested_differential_primers(
            msa, [1, 2];
            site_kwargs = kw,
            outer_pair_kwargs = (; amplicon_len = 55:75),
            inner_pair_kwargs = (; amplicon_len = 20:45),
            inner_margin = 2,
            max_outer_pairs = 20,
        )
        @test !isempty(nested)
        for n in nested
            @test n isa NestedDifferentialAmplicon
            outer, inner = n.outer, n.inner
            left = max(last(outer.subset.forward.pos), last(outer.other.forward.pos)) + 3
            right = min(first(outer.subset.reverse.pos), first(outer.other.reverse.pos)) - 3
            @test first(inner.subset.forward.pos) >= left
            @test last(inner.subset.reverse.pos) <= right
            @test first(inner.other.forward.pos) >= left
            @test last(inner.other.reverse.pos) <= right
        end
        @test_throws ArgumentError construct_nested_differential_primers(
            msa, [1, 2]; inner_margin = -1, site_kwargs = kw,
        )
        @test_throws ArgumentError construct_nested_differential_primers(
            msa, [1, 2]; max_outer_pairs = 0, site_kwargs = kw,
        )
        # `discrimination` is the target-minus-cross advantage, and a site
        # score is the weaker of the two directions (heuristic, not a
        # probability — see the DifferentialPrimer docstring).
        for s in sites
            for dp in (s.subset_primer, s.other_primer)
                @test isapprox(
                    dp.discrimination, dp.target_binding - dp.cross_binding; atol = 1e-12,
                )
                @test 0.0 <= dp.target_binding <= 1.0
                @test 0.0 <= dp.cross_binding <= 1.0
            end
            @test isapprox(
                s.discrimination,
                min(s.subset_primer.discrimination, s.other_primer.discrimination);
                atol = 1e-12,
            )
        end
    end

    @testset "Differential binding score computation (heuristic)" begin
        # Deterministic small case for the positional IUPAC match-probability
        # arithmetic behind DifferentialPrimer scores. These tests verify the
        # formula only; they do not validate biological selectivity.
        P = DePPA.Primers
        tm = (mean = 55.0, quantile = (53.0, 57.0), min = 53.0, max = 57.0)
        rows = ["ACGT", "ACCT", "AC-G", "ACNA", "AAGT"]
        msa = MSA(rows)
        fwd = Primer{DegenOligo}(msa, 1:4, true, Oligo("ACGT"), 0, tm, -5.0, 0.5, 0.0)
        degen = Primer{DegenOligo}(msa, 1:4, true, DegenOligo("ANNT"), 0, tm, -5.0, 0.5, 0.0)
        rev = Primer{DegenOligo}(msa, 1:4, false, DegenOligo("ACTT"), 0, tm, -5.0, 0.5, 0.0)

        # Positional match probability: dot product of uniform IUPAC base
        # distributions (A,C,G,T order).
        @test P._diff_match_prob('A', 'A') == 1.0
        @test P._diff_match_prob('A', 'R') == 0.5   # R = {A, G}
        @test P._diff_match_prob('R', 'R') == 0.5
        @test P._diff_match_prob('R', 'Y') == 0.0   # disjoint sets {A,G} / {C,T}
        @test P._diff_match_prob('N', 'A') == 0.25
        @test P._diff_match_prob('N', 'N') == 0.25
        @test P._diff_match_prob('C', 'S') == 0.5   # S = {C, G}

        # Reverse primers compare the complement of the row character.
        @test P._diff_complement_char('A') == 'T'
        @test P._diff_complement_char('C') == 'G'
        @test P._diff_complement_char('R') == 'Y'
        @test P._diff_complement_char('N') == 'N'

        # Forward per-row binding: mean over positions, gaps contribute 0
        # to the numerator but the denominator stays the primer length.
        @test P._diff_row_binding(fwd, rows[1]) == 1.0
        @test P._diff_row_binding(fwd, rows[2]) == 0.75
        @test P._diff_row_binding(fwd, rows[3]) == 0.5  # A, C match; gap scores 0; G vs T mismatches
        @test P._diff_row_binding(fwd, rows[4]) == 0.5625
        # Degenerate primer: N matches any single base with probability 1/4.
        @test P._diff_row_binding(degen, rows[1]) == 0.625
        @test P._diff_row_binding(degen, rows[4]) == 0.375
        # Reverse per-row binding: ACTT is the reverse complement of AAGT.
        @test P._diff_row_binding(rev, rows[5]) == 1.0
        @test P._diff_row_binding(rev, rows[1]) == 0.75
        @test P._diff_row_binding(rev, rows[2]) == 0.5
        @test_throws ArgumentError P._diff_row_binding(
            Primer{DegenOligo}(msa, 1:3, true, Oligo("ACGT"), 0, tm, -5.0, 0.5, 0.0),
            rows[1],
        )

        # Group binding averages per-row scores over the group's indices.
        @test P._diff_group_binding(fwd, rows, [1, 2]) == 0.875
        @test P._diff_group_binding(fwd, rows, [3, 4]) == 0.53125
        @test P._diff_group_binding(fwd, rows, Int[]) == 0.0

        # Pair binding uses the per-row bottleneck min(forward, reverse).
        amp = Amplicon(fwd, rev)
        @test P._diff_pair_group_binding(amp, rows, [1]) == 0.75
        @test P._diff_pair_group_binding(amp, rows, [5]) == 0.75
        @test P._diff_pair_group_binding(amp, rows, [2]) == 0.5

        # Target-vs-cross advantage: discrimination is a difference of mean
        # compatibility scores (0.25 here), not a success probability.
        target = P._diff_group_binding(fwd, rows, [1])
        cross = P._diff_group_binding(fwd, rows, [2])
        d = DifferentialPrimer(fwd, [1], [2], target, cross, target - cross)
        @test d.target_binding == 1.0
        @test d.cross_binding == 0.75
        @test d.discrimination == 0.25
        @test d.discrimination == d.target_binding - d.cross_binding
    end
end
