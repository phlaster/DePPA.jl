using Test
using SeqFold
using DePPA
using DePPA.Oligos
using DePPA.Alignments
using DePPA.Primers
using Random

Random.seed!(42)

function _test_linear_quantile(xs, p)
    sorted = sort(collect(xs))
    h = (length(sorted) - 1) * p
    lo = floor(Int, h) + 1
    hi = ceil(Int, h) + 1
    return sorted[lo] + (h - floor(h)) * (sorted[hi] - sorted[lo])
end

@testset "SeqFoldExt Tests" begin

    @testset "Complement and Reverse Complement" begin
        # Oligo
        o = Oligo("ACGTA", "test_o")
        rc_o = SeqFold.revcomp(o)
        @test rc_o isa Oligo
        @test String(rc_o) == "TACGT"
        @test occursin("Reverse complement of test_o", description(rc_o))

        c_o = SeqFold.complement(o)
        @test c_o isa Oligo
        @test String(c_o) == "TGCAT"
        @test occursin("Complement of test_o", description(c_o))

        # DegenOligo
        d = DegenOligo("ACNG", "test_d")
        rc_d = SeqFold.revcomp(d)
        @test rc_d isa DegenOligo
        @test String(rc_d) == "CNGT"

        c_d = SeqFold.complement(d)
        @test c_d isa DegenOligo
        @test String(c_d) == "TGNC"

        # GappedOligo
        g = GappedOligo("A-C-G", "test_g")
        rc_g = SeqFold.revcomp(g)
        @test rc_g isa GappedOligo
        @test String(rc_g) == "C-G-T"

        c_g = SeqFold.complement(g)
        @test c_g isa GappedOligo
        @test String(c_g) == "T-G-C"
    end

    @testset "GC Content" begin
        @test isnan(SeqFold.gc_content(Oligo("")))
        @test SeqFold.gc_content(Oligo("ACGT")) == 0.5
        @test SeqFold.gc_content(Oligo("GGCC")) == 1.0
        @test SeqFold.gc_content(Oligo("AATC")) == 0.25

        # Degenerate
        @test SeqFold.gc_content(DegenOligo("SSSS")) == 1.0 # S = C/G
        @test SeqFold.gc_content(DegenOligo("WWWW")) == 0.0 # W = A/T
        @test SeqFold.gc_content(DegenOligo("SW")) == 0.5

        # Gapped delegates to parent
        @test SeqFold.gc_content(GappedOligo("A-C-G")) == SeqFold.gc_content(Oligo("ACG"))
        @test isnan(SeqFold.gc_content(GappedOligo("---")))
    end

    @testset "Free Energy (dg)" begin
        @test isnan(SeqFold.dg(Oligo("")))
        @test_throws ErrorException SeqFold.dg(GappedOligo("A-C"))
        @test_throws ErrorException SeqFold.dg(DegenOligo("ACNG"), mode = :invalid_mode)
        @test_throws ErrorException SeqFold.dg(DegenOligo("ACNG"), mode = :average)
        @test_throws ErrorException SeqFold.dg(DegenOligo("ACNG"), mode = :mean)
        @test_throws ErrorException SeqFold.dg(Oligo("ACGTACGT"), mode = :invalid_mode)
        @test_throws ArgumentError SeqFold.dg(Oligo("ACGTACGT"); max_samples = 0)
        @test_throws ArgumentError SeqFold.dg(DegenOligo("ACNG"); max_samples = 0)

        # Non-degenerate should match SeqFold.dg(String, ...) with explicit DNA model
        d1 = SeqFold.dg(Oligo("ATGGATTTAGATAGAT"))
        d2 = SeqFold.dg("ATGGATTTAGATAGAT"; molecule=:dna)
        @test d1 == d2

        # Conditions and salt are forwarded to SeqFold for DNA folding
        o_dna = Oligo("GCGCGCGCGCG")
        cond = SeqFold.MeltingConditions(:pcr)
        @test SeqFold.dg(o_dna; salt=100.0) ==
              SeqFold.dg(String(o_dna); molecule=:dna, salt=100.0)
        @test SeqFold.dg(o_dna; conditions=cond) ==
              SeqFold.dg(String(o_dna); molecule=:dna, conditions=cond)
        @test SeqFold.dg(o_dna; conditions=:pcr) ==
              SeqFold.dg(String(o_dna); molecule=:dna, conditions=cond)
        @test_throws ArgumentError SeqFold.dg(o_dna; salt=100.0, conditions=cond)
        @test_throws ArgumentError SeqFold.dg(o_dna; salt=10.0)

        # T-less (A/C/G-only) oligos must use DNA parameters, not :auto RNA detection
        @test SeqFold.dg(Oligo("GCGCGCGCGCG")) == SeqFold.dg("GCGCGCGCGCG"; molecule=:dna)
        @test SeqFold.dg(Oligo("GCGCGCGCGCG")) != SeqFold.dg("GCGCGCGCGCG"; molecule=:rna)

        # Degenerate expansion uses the batch API and preserves average/worstcase semantics
        deg2 = DegenOligo("GCGCGSCGC")
        variants = [String(o) for o in nondegens(deg2)]
        energies = SeqFold.dg_batch(variants; temp=37.0, molecule=:dna)
        RT = 1.9872e-3 * (37.0 + 273.15)
        expected_ensemble = round(-RT * (log(sum(exp(-e / RT) for e in energies)) - log(length(energies))), digits=2)
        @test SeqFold.dg(deg2; mode=:ensemble, max_samples=10) == expected_ensemble
        @test SeqFold.dg(deg2; mode=:worstcase, max_samples=10) == round(minimum(energies), digits=2)
        @test SeqFold.dg(DegenOligo("SSSSSSSS"); max_samples=10, mode=:ensemble) isa Float64
        @test !isnan(SeqFold.dg(DegenOligo("SSSSSSSS"); max_samples=10, mode=:worstcase))

        # Degenerate folding forwards conditions/salt through the batch path
        expected_salt = round(minimum(SeqFold.dg_batch(variants; temp=37.0, molecule=:dna, salt=100.0)), digits=2)
        @test SeqFold.dg(deg2; mode=:worstcase, max_samples=10, salt=100.0) == expected_salt
        cond = SeqFold.MeltingConditions(:pcr)
        expected_cond = round(minimum(SeqFold.dg_batch(variants; temp=37.0, molecule=:dna, conditions=cond)), digits=2)
        @test SeqFold.dg(deg2; mode=:worstcase, max_samples=10, conditions=cond) == expected_cond
        @test SeqFold.dg(deg2; mode=:worstcase, max_samples=10, conditions=:pcr) == expected_cond
        @test_throws ArgumentError SeqFold.dg(deg2; max_samples=10, salt=100.0, conditions=cond)

        # Degenerate: Average vs Worstcase
        deg = DegenOligo("ACNG", "test")
        ens_dg = SeqFold.dg(deg; mode = :ensemble, max_samples = 10)
        worst_dg = SeqFold.dg(deg; mode = :worstcase, max_samples = 10)
        @test ens_dg isa Float64
        @test worst_dg isa Float64
        @test worst_dg <= ens_dg # worstcase should be more negative or equal

        # Sampling path
        deg_large = DegenOligo("NNNNNNNN", "test_large")
        # 4^8 = 65536 variants, max_samples=100 forces sampling
        samp_dg = SeqFold.dg(deg_large; max_samples = 100, mode = :ensemble)
        @test samp_dg isa Float64
        @test !isnan(samp_dg)

        samp_dg_worst = SeqFold.dg(deg_large; max_samples = 100, mode = :worstcase)
        @test samp_dg_worst isa Float64
        @test !isnan(samp_dg_worst)
    end

    @testset "Melting Temperature (tm)" begin
        @test_throws ErrorException SeqFold.tm(GappedOligo("A-C"))
        @test_throws ArgumentError SeqFold.tm(Oligo("ACGT"), Oligo("ACGT"), quantile_level = 0.0)
        @test_throws ArgumentError SeqFold.tm(Oligo("ACGT"), Oligo("ACGT"), quantile_level = 1.5)
        @test_throws ArgumentError SeqFold.tm(DegenOligo("ACGN"); quantile_level = 0.0)
        @test_throws DimensionMismatch SeqFold.tm(Oligo("ACGT"), Oligo("ACG"))
        @test_throws DimensionMismatch SeqFold.tm(DegenOligo("ACGN"), DegenOligo("ACG"); max_samples = 10)
        @test_throws ArgumentError SeqFold.tm(Oligo("ACGTACGT"), Oligo("ACGTACGT"); max_samples = 0)

        # Non-degenerate pair
        tm1 = SeqFold.tm(Oligo("ACGTACGT"), Oligo("ACGTACGT"))
        tm2 = SeqFold.tm("ACGTACGT", "ACGTACGT")
        @test tm1.mean == tm2
        @test tm1.min == tm1.max == tm1.mean

        # T-less pair uses DNA Tm parameters
        tless_pair = SeqFold.tm(Oligo("GCGCGCGCGC"), Oligo("CGCGCGCGCG"))
        tless_str = SeqFold.tm("GCGCGCGCGC", "CGCGCGCGCG")
        @test tless_pair.mean == tless_str
        @test tless_pair.min == tless_pair.max == tless_pair.mean

        # Degenerate pair
        tm_deg = SeqFold.tm(
            DegenOligo("ACGTACGN"),
            DegenOligo("ACGTACGN"),
            max_samples = 10,
        )
        @test tm_deg.mean isa Float64
        @test tm_deg.min <= tm_deg.mean <= tm_deg.max
        @test length(tm_deg.quantile) == 2

        # Self-complementary
        tm_self = SeqFold.tm(Oligo("ACGTACGT"))
        @test tm_self.mean >= 0.0

        # Degenerate self-complementary Tm: each variant pairs with its own complement
        deg_self = DegenOligo("AR")
        self_variants = [String(o) for o in nondegens(deg_self)]
        self_complements = [String(SeqFold.complement(o)) for o in nondegens(deg_self)]
        @test self_variants == ["AA", "AG"]
        @test self_complements == ["TT", "TC"]
        expected_self_tm = SeqFold.tm_batch(
            self_variants, self_complements; conditions=:pcr
        )
        observed_self_tm = SeqFold.tm(deg_self; conditions=:pcr)
        @test observed_self_tm.mean == round(sum(expected_self_tm) / length(expected_self_tm), digits=1)
        @test observed_self_tm.min <= observed_self_tm.quantile[1] <= observed_self_tm.quantile[2] <= observed_self_tm.max
        @test observed_self_tm.min ≈ minimum(expected_self_tm)
        @test observed_self_tm.max ≈ maximum(expected_self_tm)

        # quantile is the central variant quantile interval, not a confidence interval of the mean
        q_stats = SeqFold.tm(deg_self; conditions=:pcr, quantile_level=0.8)
        alpha = (1 - 0.8) / 2
        @test q_stats.quantile == (
            round(_test_linear_quantile(expected_self_tm, alpha), digits=1),
            round(_test_linear_quantile(expected_self_tm, 1 - alpha), digits=1),
        )
        q_full = SeqFold.tm(deg_self; conditions=:pcr, quantile_level=1.0)
        @test q_full.quantile == (
            round(minimum(expected_self_tm), digits=1),
            round(maximum(expected_self_tm), digits=1),
        )

        # Full enumeration gives exact extrema; sampling gives estimates within them
        deg_enum = DegenOligo("ACGNACGN")
        enum_variants = [String(o) for o in nondegens(deg_enum)]
        enum_complements = [String(SeqFold.complement(o)) for o in nondegens(deg_enum)]
        enum_tms = SeqFold.tm_batch(enum_variants, enum_complements; conditions=:pcr)
        full_stats = SeqFold.tm(deg_enum; conditions=:pcr, max_samples=100)
        @test full_stats.min ≈ minimum(enum_tms)
        @test full_stats.max ≈ maximum(enum_tms)
        @test full_stats.quantile == (
            round(_test_linear_quantile(enum_tms, (1 - 0.9) / 2), digits=1),
            round(_test_linear_quantile(enum_tms, 1 - (1 - 0.9) / 2), digits=1),
        )
        sampled_stats = SeqFold.tm(deg_enum; conditions=:pcr, max_samples=2)
        @test sampled_stats.min >= minimum(enum_tms) - eps()
        @test sampled_stats.max <= maximum(enum_tms) + eps()
        @test sampled_stats.min <= sampled_stats.quantile[1] <= sampled_stats.quantile[2] <= sampled_stats.max

        # Sampling path
        deg_large = DegenOligo("NNNNNNNN", "test_large")
        tm_samp = SeqFold.tm(deg_large, deg_large, max_samples = 10)
        @test tm_samp.mean isa Float64
        tm_self_samp = SeqFold.tm(deg_large; max_samples = 10)
        @test tm_self_samp.mean isa Float64
        @test tm_self_samp.min <= tm_self_samp.max

        # Explicit RNG makes thermodynamic sampling reproducible
        deg_rng = DegenOligo("ACGNACGN")
        @test SeqFold.tm(
            deg_rng,
            deg_rng;
            max_samples=3,
            rng=MersenneTwister(123),
        ) == SeqFold.tm(
            deg_rng,
            deg_rng;
            max_samples=3,
            rng=MersenneTwister(123),
        )
        @test SeqFold.tm(deg_rng; max_samples=3, rng=MersenneTwister(123)) ==
              SeqFold.tm(deg_rng; max_samples=3, rng=MersenneTwister(123))
        @test SeqFold.dg(deg_rng; max_samples=3, rng=MersenneTwister(123)) ==
              SeqFold.dg(deg_rng; max_samples=3, rng=MersenneTwister(123))
        @test Oligos.unfolded_proportion(
            deg_rng;
            temp=37.0,
            max_samples=3,
            rng=MersenneTwister(123),
        ) == Oligos.unfolded_proportion(
            deg_rng;
            temp=37.0,
            max_samples=3,
            rng=MersenneTwister(123),
        )
        large = DegenOligo("NNNNNNNN")
        @test SeqFold.dg(large; max_samples=5, rng=MersenneTwister(1)) !=
              SeqFold.dg(large; max_samples=5, rng=MersenneTwister(2))
    end

    @testset "Removed legacy cache API" begin
        @test !isdefined(SeqFold, :dg_cache)
        @test !isdefined(SeqFold, :tm_cache)
        @test !isdefined(SeqFold, :gc_cache)
        @test !isdefined(SeqFold, :Structure)
    end

    @testset "Dot Bracket and FoldResult" begin
        seq_str = "GGGAGGTCGTTACATCTGGGTAACACCGGTACTGATCCGGTGACCTCCC"
        o = Oligo(seq_str)
        folded = SeqFold.fold(seq_str; molecule=:dna)

        @test folded isa SeqFold.FoldResult
        @test folded.sequence == seq_str
        db_str = SeqFold.dot_bracket(folded)
        db_o = SeqFold.dot_bracket(o, folded)

        @test db_o == db_str
        @test length(db_o) == length(seq_str)
    end

    @testset "Unfolded Proportion" begin
        @test isnan(Oligos.unfolded_proportion(Oligo(""), temp = 37.0, max_samples = 10))
        @test_throws ArgumentError Oligos.unfolded_proportion(DegenOligo("ACGN"); temp = 37.0, max_samples = 0)
        @test_throws ErrorException Oligos.unfolded_proportion(
            GappedOligo("A-C"),
            temp = 37.0,
            max_samples = 10,
        )

        # Sequences shorter than 5 nt cannot form a hairpin: no folded population
        for n in 1:4
            @test Oligos.unfolded_proportion(Oligo("A"^n), temp = 37.0, max_samples = 10) == 1.0
            @test Oligos.unfolded_proportion(DegenOligo("N"^n), temp = 37.0, max_samples = 10) == 1.0
        end
        @test 0.0 <= Oligos.unfolded_proportion(Oligo("ACGTA"), temp = 37.0, max_samples = 10) <= 1.0

        # Single variant
        p1 = Oligos.unfolded_proportion(Oligo("ACGTACGT"), temp = 37.0, max_samples = 10)
        @test 0.0 <= p1 <= 1.0

        # T-less single variant uses DNA parameters
        p_tless = Oligos.unfolded_proportion(Oligo("GCGCGCGCGCG"), temp = 37.0, max_samples = 10)
        RT = 1.9872e-3 * (37.0 + 273.15)
        dg_tless = SeqFold.dg("GCGCGCGCGCG"; temp=37.0, molecule=:dna)
        @test p_tless ≈ clamp(inv(1 + exp(-dg_tless / RT)), 0.0, 1.0)

        # Degenerate (enumeration)
        p2 = Oligos.unfolded_proportion(
            DegenOligo("ACGNACGN"),
            temp = 37.0,
            max_samples = 100,
        )
        @test 0.0 <= p2 <= 1.0

        # Degenerate (sampling)
        p3 = Oligos.unfolded_proportion(
            DegenOligo("NNNNNNNN"),
            temp = 37.0,
            max_samples = 10,
        )
        @test 0.0 <= p3 <= 1.0
    end

    @testset "Primer Integration & Hooks" begin
        msa = MSA(["ACGTACGT", "ACGTACGT"])
        o = Oligo("ACGTACGT", "hook_test")

        # Test internal hooks
        @test Primers._ext_revcomp(o) == SeqFold.revcomp(o)
        @test Primers._ext_tm(o; max_samples = 100, quantile_level = 0.8, conditions = :pcr) ==
            SeqFold.tm(o; max_samples = 100, quantile_level = 0.8, conditions = :pcr)
        @test Primers._ext_dg(o; max_samples = 100, temp = 37.0) ==
            SeqFold.dg(o; max_samples = 100, temp = 37.0)
        @test Primers._ext_dg(o; max_samples = 100, temp = 37.0, conditions = :pcr) ==
            SeqFold.dg(o; max_samples = 100, temp = 37.0, conditions = :pcr)
        @test Primers._ext_dg(o; max_samples = 100, temp = 37.0, salt = 100.0) ==
            SeqFold.dg(o; max_samples = 100, temp = 37.0, salt = 100.0)
        @test Primers._ext_dg(o; max_samples = 100, temp = 37.0, mode = :worstcase) ==
            SeqFold.dg(o; max_samples = 100, temp = 37.0, mode = :worstcase)
        @test Primers._ext_gc_content(o) == SeqFold.gc_content(o)

        # Test Primer field accessors
        tm_stats = (mean = 55.0, quantile = (53.0, 57.0), min = 53.0, max = 57.0)
        p = Primer(
            msa,
            1:8,
            true,
            Oligo("ACGTTGCA", "TestPrimer"),
            3,
            tm_stats,
            -5.0,
            0.5,
            0.0,
        )

        @test SeqFold.tm(p) === tm_stats
        @test SeqFold.dg(p) == -5.0
        @test SeqFold.gc_content(p) == 0.5
    end
end
