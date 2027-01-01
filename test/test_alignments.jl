using Test
using DePPA.Alignments
using DePPA.Oligos
using FastaIO
using Random

@testset "Alignments Tests" begin

    @testset "MSA Constructors" begin
        # Basic construction from strings
        seqs = ["ACGT", "ACGT"]
        msa = MSA(seqs)
        @test msa isa MSA

        # Empty MSA
        msa_empty = MSA(String[])
        @test msa_empty isa MSA
        @test isempty(msa_empty.seqs)

        # Lowercase handling
        msa_lower = MSA(["acgt", "tgca"])
        @test String(getsequence(msa_lower, 1)) == "ACGT"

        # Length mismatch
        @test_throws ArgumentError MSA(["ACGT", "ACG"])

        # Negative bootstrap
        @test_throws ArgumentError MSA(["ACGT"]; bootstrap = -1)

        # Bootstrap and seed
        msa_boot = MSA(["ACGT", "TGCA", "GGGG"]; bootstrap = 5, seed = 123)
        @test bval(msa_boot) == 5
        @test size(get_base_count(msa_boot)) == (4, 4)

        # Invalid characters and empty sequence edge cases
        @test_throws ErrorException MSA(["ACGT*"])
        @test_throws ArgumentError MSA(["ACGT", "ACG"])
        @test width(MSA(["", ""])) == 0
        @test nseqs(MSA(["", ""])) == 2
    end

    @testset "Bootstrap Base Counts and Variance" begin
        seqs = ["ACGT", "ACGT", "TGCA"]
        msa0 = MSA(seqs)
        @test bval(msa0) == 0
        @test all(iszero, get_base_var(msa0))
        @test get_base_count(msa0, 2) ≈ [0.0, 2 / 3, 1 / 3, 0.0]

        msa1 = MSA(seqs; bootstrap = 1, seed = 1)
        @test bval(msa1) == 1
        @test all(iszero, get_base_var(msa1))
        @test get_base_count(msa1, 1) ≈ [2 / 3, 0.0, 0.0, 1 / 3]

        mb1 = MSA(seqs; bootstrap = 5, seed = 123)
        mb2 = MSA(seqs; bootstrap = 5, seed = 123)
        @test mb1.seed == 123
        @test mb2.seed == 123
        @test get_base_count(mb1) == get_base_count(mb2)
        @test get_base_var(mb1) == get_base_var(mb2)
        @test size(get_base_var(mb1)) == (4, 4)
        @test all(>=(0.0), get_base_var(mb1))
        @test sum(get_base_count(mb1, 1)) ≈ 1.0

        # Explicit seed must use a local RNG and not perturb the global RNG
        Random.seed!(777)
        expected_rand = rand()
        Random.seed!(777)
        MSA(seqs; bootstrap = 5, seed = 123)
        @test rand() == expected_rand

        # Without a seed, global RNG seeding still determines the bootstrap
        Random.seed!(2024)
        g1 = MSA(seqs; bootstrap = 5)
        Random.seed!(2024)
        g2 = MSA(seqs; bootstrap = 5)
        @test isnothing(g1.seed)
        @test get_base_count(g1) == get_base_count(g2)
        @test get_base_var(g1) == get_base_var(g2)

        view = mb1[:, 2:3]
        @test bval(view) == bval(mb1)
        @test get_base_var(view) == get_base_var(mb1, 2:3)
        @test get_base_var(view, 1) == get_base_var(mb1, 2)
        @test msadepth(view) == msadepth(mb1, 2:3)
        @test msadet(view) == msadet(mb1, 2:3)
        @test String(consensus_major(view)) == String(consensus_major(mb1, 2:3))
        @test String(consensus_degen(view)) == String(consensus_degen(mb1, 2:3))
        row_view = mb1[1:2, :]
        @test_throws ArgumentError get_base_count(row_view)
        @test_throws ArgumentError get_base_count(row_view, 1)
        @test_throws ArgumentError get_base_var(row_view)
        @test_throws ArgumentError msadepth(row_view, 1)
        @test_throws ArgumentError msadet(row_view, 1)
        @test_throws ArgumentError consensus_major(row_view, 1)
        @test_throws ArgumentError consensus_degen(row_view, 1)
        @test_throws ArgumentError dry_msa(row_view)
        @test_throws BoundsError get_base_var(view, 3)
        @test_throws BoundsError get_base_count(view, 3)
        @test_throws BoundsError get_base_count(view, 0)
        @test_throws BoundsError get_base_count(view, 1:3)
    end

    @testset "Fasta I/O" begin
        tmpfile = tempname() * ".fasta"
        try
            # Write test fasta
            open(tmpfile, "w") do f
                println(f, ">seq1")
                println(f, "ACGT")
                println(f, ">seq2")
                println(f, "TGCA")
                println(f, ">seq3")
                println(f, "GGGG")
            end

            msa = MSA(tmpfile)
            @test nseqs(msa) == 3
            @test width(msa) == 4

            # Predicate filtering
            msa_f = MSA(desc -> desc == "seq1", tmpfile)
            @test nseqs(msa_f) == 1
            @test String(getsequence(msa_f, 1)) == "ACGT"

            # Invalid characters
            open(tmpfile, "w") do f
                println(f, ">bad")
                println(f, "ACGT*")
            end
            @test_throws ArgumentError MSA(tmpfile)

            # mafft=true without MAFFT loaded
            open(tmpfile, "w") do f
                println(f, ">seq1")
                println(f, "ACGT")
            end
            @test_throws ErrorException MSA(tmpfile; mafft = true)

        finally
            rm(tmpfile, force = true)
        end
    end

    @testset "Basic Properties" begin
        msa = MSA(["ACGT", "TGCA"])
        @test nseqs(msa) == 2
        @test width(msa) == 4
        @test height(msa) == 2
        @test length(msa) == 4
        @test size(msa) == (2, 4)
        @test size(msa, 1) == 2
        @test size(msa, 2) == 4
        @test axes(msa, 1) == Base.OneTo(2)
        @test axes(msa, 2) == Base.OneTo(4)
        @test lastindex(msa) == 4
        @test lastindex(msa, 1) == 2
        @test ndims(msa) == 2

        # Empty MSA properties
        msa_empty = MSA(String[])
        @test iszero(nseqs(msa_empty))
        @test iszero(width(msa_empty))
        @test iszero(height(msa_empty))
        @test iszero(length(msa_empty))
        @test size(msa_empty) == (0, 0)
    end

    @testset "Sequences & Base Counts" begin
        msa = MSA(["ACGT", "TGCA"])

        # getsequence
        @test getsequence(msa, 1) isa GappedOligo
        @test String(getsequence(msa, 1)) == "ACGT"
        @test getsequence(msa, 1, 1) == 'A'
        @test getsequence(msa, 2, 4) == 'A'

        # get_base_count
        # A=[1,0,0,0], T=[0,0,0,1] -> avg=[0.5, 0, 0, 0.5]
        @test get_base_count(msa, 1) ≈ [0.5, 0.0, 0.0, 0.5]
        @test get_base_count(msa, 1:2) isa AbstractMatrix{Float64}
        @test get_base_count(msa) isa AbstractMatrix{Float64}

        # Gaps
        msa_gap = MSA(["A---", "ACGT"])
        # col 2: -, C -> [0, 0.5, 0, 0]
        @test get_base_count(msa_gap, 2) ≈ [0.0, 0.5, 0.0, 0.0]

        # Degenerate bases
        msa_deg = MSA(["ACGT", "RNWS"])
        # col 1: A vs R(0.5, 0, 0.5, 0) -> [0.75, 0, 0.25, 0]
        @test get_base_count(msa_deg, 1) ≈ [0.75, 0.0, 0.25, 0.0]
    end

    @testset "Depth & Determinacy" begin
        msa = MSA(["ACGT", "ACGT"])
        @test msadepth(msa, 1) ≈ 1.0
        @test msadepth(msa, 1:4) ≈ [1.0, 1.0, 1.0, 1.0]
        @test msadepth(msa) ≈ [1.0, 1.0, 1.0, 1.0]

        @test msadet(msa, 1) ≈ 1.0
        @test msadet(msa, 1:4) ≈ [1.0, 1.0, 1.0, 1.0]
        @test msadet(msa) ≈ [1.0, 1.0, 1.0, 1.0]

        msa_gap = MSA(["A---", "ACGT"])
        @test msadepth(msa_gap, 1) ≈ 1.0
        @test msadepth(msa_gap, 2) ≈ 0.5
        @test msadet(msa_gap, 1) ≈ 1.0
        @test msadet(msa_gap, 2) ≈ 1.0
        @test msadepth(msa_gap) ≈ [1.0, 0.5, 0.5, 0.5]
        @test msadet(msa_gap) ≈ [1.0, 1.0, 1.0, 1.0]

        msa_mixed = MSA(["AC", "AC", "GT"])
        @test msadepth(msa_mixed, 1) ≈ 1.0
        @test msadet(msa_mixed, 1) ≈ 2 / 3

        # Gap-only column
        msa_gap_only = MSA(["---", "---"])
        @test msadepth(msa_gap_only, 1) ≈ 0.0
        @test msadet(msa_gap_only, 1) ≈ 0.0

        # Empty
        msa_empty = MSA(String[])
        @test msadepth(msa_empty) == Float64[]
        @test msadet(msa_empty) == Float64[]
    end

    @testset "Consensus" begin
        msa = MSA(["ACGT", "ACGT"])
        @test consensus_major(msa, 1) == 'A'
        @test consensus_major(msa, 1:4) isa GappedOligo
        @test String(consensus_major(msa, 1:4)) == "ACGT"
        @test String(consensus_major(msa)) == "ACGT"

        @test consensus_degen(msa, 1) == 'A'
        @test String(consensus_degen(msa)) == "ACGT"

        msa_mixed = MSA(["AC", "AG"])
        @test consensus_major(msa_mixed, 2) ==
            'C' # C and G both 0.5, argmax gives first -> C
        @test consensus_degen(msa_mixed, 2) == 'S' # S = C/G
        @test String(consensus_degen(msa_mixed)) == "AS"

        # slack parameter
        @test consensus_degen(msa_mixed, 2; slack = 0.0) == 'S'
        @test consensus_degen(msa_mixed, 2; slack = 0.6) == '-'

        # Gap-only column
        msa_gap = MSA(["---", "A--"])
        @test consensus_major(msa_gap, 1) == 'A'
        @test consensus_major(msa_gap, 2) == '-'
        @test consensus_degen(msa_gap, 2) == '-'

        @test_throws ArgumentError consensus_degen(msa, 1; slack = -0.1)
        @test_throws ArgumentError consensus_degen(msa, 1; slack = 1.0)

        # All IUPAC ambiguity codes round-trip through the probabilistic mask path
        for code in sort(collect(keys(DePPA.Oligos.IUPAC_B2V)))
            msa_code = MSA([string(code), string(code)])
            @test consensus_degen(msa_code, 1) == code
        end
    end

    @testset "Dry MSA" begin
        msa = MSA(["ACGT", "ACGT"])
        dry = dry_msa(msa)
        @test nseqs(dry) == 2
        @test String(getsequence(dry, 1)) == "ACGT"

        msa_gap = MSA(["A---", "ACGT", "----"])
        dry = dry_msa(msa_gap; gap_content = 0.8)
        # Row 1: prop=0.75 < 0.8 -> kept
        # Row 2: prop=0.0 < 0.8 -> kept
        # Row 3: prop=1.0 < 0.8 -> dropped
        @test nseqs(dry) == 2

        # Drop all-gap columns
        msa_gap_cols = MSA(["-A", "-C"])
        dry2 = dry_msa(msa_gap_cols)
        @test nseqs(dry2) == 2
        @test String(getsequence(dry2, 1)) == "A"
        @test width(dry2) == 1

        # Completely empty gap MSA
        msa_all_gaps = MSA(["----", "----"])
        dry3 = dry_msa(msa_all_gaps)
        @test dry3 isa MSAView
        @test nseqs(dry3) == 2
        @test width(dry3) == 0

        # Boundary semantics: maximum allowed gap proportion is inclusive
        @test nseqs(dry_msa(msa; gap_content = 0.0)) == 2
        @test nseqs(dry_msa(MSA(["ACGT", "----"]); gap_content = 1.0)) == 2
        @test nseqs(dry_msa(MSA(["A-CG", "A-C-"]); gap_content = 0.0)) == 1

        @test_throws ArgumentError dry_msa(msa; gap_content = -0.1)
        @test_throws ArgumentError dry_msa(msa; gap_content = 1.1)
        @test_throws ArgumentError dry_msa(msa[1:1, :])

        # Bootstrap seed is propagated and dry_msa stays reproducible
        msa_boot = MSA(["A-CG", "ACGT", "A--T"]; bootstrap = 5, seed = 99)
        d1 = dry_msa(msa_boot; gap_content = 0.75)
        d2 = dry_msa(msa_boot; gap_content = 0.75)
        @test bval(d1) == 5
        @test d1.seed == 99
        @test get_base_count(d1) == get_base_count(d2)
        @test get_base_var(d1) == get_base_var(d2)
    end

    @testset "Nucleotide Diversity" begin
        # Identical
        msa_id = MSA(["ACGT", "ACGT"])
        @test nucleotide_diversity(msa_id) ≈ 0.0

        # All different
        msa_diff = MSA(["ACGT", "TGCA"])
        @test nucleotide_diversity(msa_diff) ≈ 1.0

        # With gaps, ignore_gaps=true
        msa_gap = MSA(["ACGT", "A-GT"])
        @test DePPA.Alignments._pairwise_distance(msa_gap, 1, 2; ignore_gaps = true) ≈ 0.0
        @test nucleotide_diversity(msa_gap; ignore_gaps = true) ≈ 0.0

        # With gaps, ignore_gaps=false
        @test DePPA.Alignments._pairwise_distance(msa_gap, 1, 2; ignore_gaps = false) ≈ 0.25
        @test nucleotide_diversity(msa_gap; ignore_gaps = false) ≈ 0.25

        # Degenerate bases
        msa_deg = MSA(["ACGT", "RNWS"])
        # A vs R -> diff 0.5, C vs N -> diff 0.75, G vs W -> diff 1.0, T vs S -> diff 1.0
        # Total diff = 3.25. Sites = 4. dist = 3.25/4 = 0.8125
        @test nucleotide_diversity(msa_deg) ≈ 0.8125

        # Identical degenerate bases short-circuit to exact match in the code
        msa_deg_same = MSA(["R", "R"])
        @test nucleotide_diversity(msa_deg_same) ≈ 0.0

        # Different degenerate bases with overlapping probabilities
        msa_deg_overlap = MSA(["R", "S"]) # R=(A/G), S=(C/G). Match prob = 0.25, diff = 0.75
        @test nucleotide_diversity(msa_deg_overlap) ≈ 0.75

        # Empty / Single
        @test iszero(nucleotide_diversity(MSA(String[])))
        @test iszero(nucleotide_diversity(MSA(["ACGT"])))

        # Gap-gap positions are equal; gap-base positions are mismatches
        @test nucleotide_diversity(MSA(["A--", "A--"]); ignore_gaps = false) ≈ 0.0
        @test nucleotide_diversity(MSA(["A--", "ACG"]); ignore_gaps = false) ≈ 2 / 3
        @test nucleotide_diversity(MSA(["A--", "ACG"]); ignore_gaps = true) ≈ 0.0

        # View input and invalid sampling parameters
        msa_view = MSA(["ACGT", "ACGT"])
        @test nucleotide_diversity(msa_view[:, 1:2]) ≈ 0.0
        @test_throws ArgumentError nucleotide_diversity(msa_id; max_pairs = 0)

        # Large MSA sampling
        seqs_large = [Random.randstring("ACGT", 10) for _ in 1:250]
        msa_large = MSA(seqs_large)
        @test nucleotide_diversity(msa_large; max_pairs = 100) isa Float64
    end

    @testset "MSAView & Indexing" begin
        msa = MSA(["ACGT", "TGCA"])

        # Basic slicing
        view = msa[1:2, 2:3]
        @test view isa MSAView
        @test root(view) === msa
        @test bval(view) == bval(msa)
        @test nseqs(view) == 2
        @test width(view) == 2
        @test height(view) == 2
        @test size(view) == (2, 2)

        # Sequences from view
        @test getsequence(view, 1) isa OligoView
        @test String(getsequence(view, 1)) == "CG"
        @test String(getsequence(view, 2)) == "GC"
        @test getsequence(view, 1, 1) == 'C'
        @test getsequence(view, 2, 2) == 'C'

        # Base counts from full height view
        @test get_base_count(view, 1) == get_base_count(msa, 2)
        @test get_base_count(view, 1:2) == get_base_count(msa, 2:3)
        @test get_base_count(view) == get_base_count(msa, 2:3)

        # Base counts from partial height view (should throw)
        view_row = msa[1:1, 1:4]
        @test_throws ArgumentError get_base_count(view_row, 1)

        # Depth and determinacy on view
        @test msadepth(view, 1) == msadepth(msa, 2)
        @test msadet(view, 1) == msadet(msa, 2)

        # Consensus on view
        cons = consensus_major(view)
        @test length(cons) == 2

        # Colon indexing
        @test msa[1, :] isa GappedOligo
        @test String(msa[1, :]) == "ACGT"
        @test msa[:, 1] isa MSAView
        @test msa[:, :] isa MSAView

        # Single element
        @test msa[1, 1] == 'A'
        @test msa[2, 4] == 'A'

        # View of a view
        view2 = view[1:2, 1:1]
        @test root(view2) === msa
        @test String(getsequence(view2, 1)) == "C"

        # Materialized view and bootstrap propagation
        materialized = MSA(view)
        @test materialized isa MSA
        @test nseqs(materialized) == 2
        @test width(materialized) == 2
        @test String(getsequence(materialized, 1)) == "CG"

        # Empty views are allowed; out-of-bounds ranges are rejected
        empty_view = msa[1:0, 1:0]
        @test nseqs(empty_view) == 0
        @test width(empty_view) == 0
        @test_throws BoundsError msa[1:3, 1:4]
        @test_throws BoundsError msa[1:2, 1:5]
        @test_throws BoundsError msa[0:1, 1:2]
        @test_throws BoundsError view[1:3, 1:2]
        @test_throws BoundsError getsequence(view, 3)

        row_view = msa[1:1, 1:2]
        @test String(getsequence(row_view, 1)) == "AC"
        @test_throws BoundsError getsequence(row_view, 2)

        # Direct MSAView construction validates ranges
        @test_throws BoundsError MSAView(msa, 1:3, 1:4)
        @test_throws BoundsError MSAView(msa, 1:2, 1:5)
        @test_throws BoundsError MSAView(msa, 0:1, 1:2)
        empty_direct = MSAView(msa, 1:0, 1:0)
        @test nseqs(empty_direct) == 0
        @test width(empty_direct) == 0

        # Materializing a view inherits the root bootstrap seed by default
        msa_boot = MSA(["ACGT", "TGCA", "GGGG"]; bootstrap = 5, seed = 123)
        view_boot = msa_boot[:, 2:3]
        mat_boot = MSA(view_boot; bootstrap = 5)
        @test mat_boot.seed == 123
        @test bval(mat_boot) == 5
        direct_boot = MSA(["CG", "GC", "GG"]; bootstrap = 5, seed = 123)
        @test get_base_count(mat_boot) == get_base_count(direct_boot)
        @test get_base_var(mat_boot) == get_base_var(direct_boot)
        mat_override = MSA(view_boot; bootstrap = 5, seed = 456)
        @test mat_override.seed == 456
    end

    @testset "get_base_count / get_base_var view contract" begin
        # Unindexed MSA calls return the internal cache itself (===), not a copy.
        msa = MSA(["ACGT", "TGCA"])
        @test get_base_count(msa) === msa.base_count
        @test get_base_count(msa) isa Matrix{Float64}
        @test get_base_var(msa) === msa.base_var
        @test get_base_var(msa) isa Matrix{Float64}

        # Indexed MSA calls return SubArray views whose parent is the cache.
        @test get_base_count(msa, 1) isa SubArray
        @test parent(get_base_count(msa, 1)) === msa.base_count
        @test get_base_count(msa, 1:2) isa SubArray
        @test parent(get_base_count(msa, 1:2)) === msa.base_count
        @test get_base_var(msa, 1) isa SubArray
        @test parent(get_base_var(msa, 1)) === msa.base_var
        @test parent(get_base_var(msa, 2:3)) === msa.base_var

        # Empty MSA: unindexed call still returns its own (empty) cache.
        empty_msa = MSA(String[])
        @test size(get_base_count(empty_msa)) == (4, 0)
        @test get_base_count(empty_msa) === empty_msa.base_count
        @test get_base_var(empty_msa) === empty_msa.base_var

        # MSAView: every form is a view into the ROOT cache (never the root
        # matrix itself), offset by the view's columns.
        view = msa[:, 2:3]
        @test get_base_count(view) isa SubArray
        @test get_base_count(view) !== msa.base_count
        @test parent(get_base_count(view)) === msa.base_count
        @test parent(get_base_count(view, 1)) === msa.base_count
        @test parent(get_base_count(view, 1:2)) === msa.base_count
        @test parent(get_base_var(view)) === msa.base_var
        @test parent(get_base_var(view, 1)) === msa.base_var
        @test parent(get_base_var(view, 1:2)) === msa.base_var
        # Even a full-width view goes through the interval (view) path.
        @test get_base_count(msa[:, :]) !== msa.base_count
        @test parent(get_base_count(msa[:, :])) === msa.base_count

        # copy() isolates: mutating the copy leaves the cache untouched.
        isolated = MSA(["ACGT", "TGCA"])
        counts_copy = copy(get_base_count(isolated, 1))
        counts_copy[1] = 99.0
        @test get_base_count(isolated, 1)[1] == 0.5
        whole_copy = copy(get_base_count(isolated))
        whole_copy[1, 1] = 99.0
        @test get_base_count(isolated)[1, 1] == 0.5
        var_copy = copy(get_base_var(isolated, 1))
        var_copy[1] = 99.0
        @test get_base_var(isolated, 1)[1] == 0.0

        # Documented mutation consequence: writing through an MSA view
        # mutates the cache in place. Derived statistics observe the altered
        # value, while the underlying sequences are unchanged.
        mutated = MSA(["ACGT", "TGCA"])
        get_base_count(mutated, 1)[1] = 1.0
        @test get_base_count(mutated)[1, 1] == 1.0
        @test msadepth(mutated, 1) == 1.0
        @test String(getsequence(mutated, 1)) == "ACGT"

        # Writing through an MSAView mutates the root cache, visible via the
        # root and via another view sharing the column.
        shared = MSA(["ACGT", "TGCA"])
        get_base_count(shared[:, 2:3], 1)[1] = 0.75
        @test get_base_count(shared, 2)[1] == 0.75
        @test get_base_count(shared[:, 2:3], 1)[1] == 0.75
        @test get_base_count(shared[:, 2:2], 1)[1] == 0.75
        get_base_var(shared[:, 3:3], 1)[2] = 0.25
        @test get_base_var(shared, 3)[2] == 0.25

        # Materializing a view recomputes fresh caches: independent of root.
        source = MSA(["ACGT", "TGCA"])
        materialized = MSA(source[:, 2:3])
        @test get_base_count(materialized) !== source.base_count
        get_base_count(materialized, 1)[1] = 99.0
        @test get_base_count(source, 2)[1] == 0.0
    end
end
