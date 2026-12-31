using Test
using DePPA.Alignments
using DePPA.Oligos
using DePPA.Primers

@testset "Evrogen Export" begin
    msa = MSA(["ACGTACGT", "ACGTACGT"])
    tm = (mean = 55.0, quantile = (53.0, 57.0), min = 53.0, max = 57.0)

    # Setup primers with different descriptions
    p1 = Primer{DegenOligo}(
        msa,
        1:4,
        true,
        Oligo("ACGT", "MyForward"),
        3,
        tm,
        -5.0,
        0.5,
        0.0,
    )
    p2 = Primer{DegenOligo}(
        msa,
        5:8,
        false,
        Oligo("TGCA", "MyReverse"),
        3,
        tm,
        -5.0,
        0.5,
        0.0,
    )
    p3 = Primer{DegenOligo}(
        msa,
        1:4,
        true,
        Oligo("ACGT", ""),
        3,
        tm,
        -5.0,
        0.5,
        0.0,
    ) # Empty description
    # Description with forbidden characters (should be replaced with spaces)
    p4 = Primer{DegenOligo}(
        msa,
        5:8,
        false,
        Oligo("TGCA", "Bad;Desc\t"),
        3,
        tm,
        -5.0,
        0.5,
        0.0,
    )

    pair1 = Amplicon(p1, p2)

    # --- IO Export Tests ---
    @testset "IO Export" begin
        # Single primer
        io = IOBuffer()
        export_evrogen(io, p1)
        content = String(take!(io))
        @test content == "MyForward_F_1; ACGT; 0.04\n"

        # Vector of primers with custom scale (Float)
        io = IOBuffer()
        export_evrogen(io, [p1, p2]; scale = 1.0)
        content = String(take!(io))
        @test content == "MyForward_F_1; ACGT; 1.0\nMyReverse_R_8; TGCA; 1.0\n"

        # Single pair with scale as a string
        io = IOBuffer()
        export_evrogen(io, pair1; scale = "0.2")
        content = String(take!(io))
        @test content == "MyForward_F_1; ACGT; 0.2\nMyReverse_R_8; TGCA; 0.2\n"

        # Duplicate reagents with same name/sequence/scale are emitted once with warnings
        io = IOBuffer()
        @test_logs (:warn, r"Skipping duplicate Evrogen reagent") (:warn, r"Skipping duplicate Evrogen reagent") export_evrogen(io, [pair1, pair1])
        content = String(take!(io))
        @test content == "MyForward_F_1; ACGT; 0.04\nMyReverse_R_8; TGCA; 0.04\n"
        @test length(split(content, '\n')) == 3 # 2 lines + empty trailing line

        # Check name generation: empty description and sanitization
        io = IOBuffer()
        export_evrogen(io, [p3, p4])
        content = String(take!(io))
        # p3: desc empty -> DePPA_F_1_1
        @test occursin("DePPA_F_1_1; ACGT; 0.04", content)
        # p4: desc "Bad;Desc\t" -> "Bad Desc ", pos=5, idx=2
        @test occursin("Bad Desc _R_8; TGCA; 0.04", content)
    end

    # --- File Export Tests ---
    @testset "File Export" begin
        tmpfile = tempname() * ".txt"
        try
            # Vector of primers
            ret = export_evrogen(tmpfile, [p1, p2])
            @test ret == tmpfile
            lines = readlines(tmpfile)
            @test length(lines) == 2
            @test lines[1] == "MyForward_F_1; ACGT; 0.04"
            @test lines[2] == "MyReverse_R_8; TGCA; 0.04"

            # Single primer
            export_evrogen(tmpfile, p1; scale = 0.2)
            lines = readlines(tmpfile)
            @test length(lines) == 1
            @test lines[1] == "MyForward_F_1; ACGT; 0.2"

            # Vector of pairs
            export_evrogen(tmpfile, [pair1])
            lines = readlines(tmpfile)
            @test length(lines) == 2
            @test lines[1] == "MyForward_F_1; ACGT; 0.04"
            @test lines[2] == "MyReverse_R_8; TGCA; 0.04"

            # Single pair
            export_evrogen(tmpfile, pair1)
            lines = readlines(tmpfile)
            @test length(lines) == 2
            @test lines[1] == "MyForward_F_1; ACGT; 0.04"
            @test lines[2] == "MyReverse_R_8; TGCA; 0.04"
        finally
            rm(tmpfile, force = true)
        end
    end
end

@testset "Evrogen Export Edge Cases" begin
    msa = MSA(["ACGTACGT", "ACGTACGT"])
    tm = (mean = 55.0, quantile = (53.0, 57.0), min = 53.0, max = 57.0)

    p_deg = Primer(msa, 1:5, true, DegenOligo("ACGYS", "MyDegen"), 3, tm, -5.0, 0.5, 0.0)
    p_adp = Primer{DegenOligo}(msa, 1:8, true, Oligo("ACGTACGT", "Adp"), 3, tm, -5.0, 0.5, 0.0, Oligo("GGG"))
    p_oligo = Primer{Oligo}(msa, 1:4, true, Oligo("ACGT", "OligoP"), 3, tm, -5.0, 0.5, 0.0)
    p_rev = Primer{Oligo}(msa, 5:8, false, Oligo("TGCA", "Rev"), 3, tm, -5.0, 0.5, 0.0)

    io = IOBuffer()
    @test export_evrogen(io, p_deg) |> isnothing
    @test String(take!(io)) == "MyDegen_F_1; ACGYS; 0.04\n"

    io = IOBuffer()
    @test export_evrogen(io, p_adp) |> isnothing
    @test String(take!(io)) == "Adp_F_1; GGGACGTACGT; 0.04\n"

    io = IOBuffer()
    @test export_evrogen(io, p_oligo) |> isnothing
    @test String(take!(io)) == "OligoP_F_1; ACGT; 0.04\n"

    p_oligo_adp = Primer{Oligo}(
        msa,
        1:4,
        true,
        Oligo("ACGT", "OligoAdp"),
        3,
        tm,
        -5.0,
        0.5,
        0.0,
        Oligo("GG"),
    )
    io = IOBuffer()
    @test export_evrogen(io, p_oligo_adp) |> isnothing
    @test String(take!(io)) == "OligoAdp_F_1; GGACGT; 0.04\n"

    io = IOBuffer()
    @test export_evrogen(io, Primer{DegenOligo}[]) |> isnothing
    @test String(take!(io)) == ""
    io = IOBuffer()
    @test export_evrogen(io, Amplicon[]) |> isnothing
    @test String(take!(io)) == ""

    io = IOBuffer()
    export_evrogen(io, Amplicon(p_oligo, p_rev); scale = 1)
    @test String(take!(io)) == "OligoP_F_1; ACGT; 1\nRev_R_8; TGCA; 1\n"

    p_bad = Primer{Oligo}(msa, 1:4, true, Oligo("ACGT", "A\nB\rC;D"), 3, tm, -5.0, 0.5, 0.0)
    io = IOBuffer()
    export_evrogen(io, p_bad)
    @test String(take!(io)) == "A B C D_F_1; ACGT; 0.04\n"

    # Scale validation
    p_scale = Primer{Oligo}(msa, 1:4, true, Oligo("ACGT", "ScaleTest"), 3, tm, -5.0, 0.5, 0.0)
    for bad_scale in (0, 0.0, -1, -0.1, NaN, Inf, -Inf, "", "abc", "0", "-1", "NaN", "Inf")
        io = IOBuffer()
        @test_throws ArgumentError export_evrogen(io, p_scale; scale = bad_scale)
    end
    for good_scale in (0.04, 1, 1.0, "0.2", " 0.2 ")
        io = IOBuffer()
        export_evrogen(io, p_scale; scale = good_scale)
        @test occursin("ScaleTest_F_1; ACGT;", String(take!(io)))
    end
    bad_file = tempname() * ".txt"
    try
        @test_throws ArgumentError export_evrogen(bad_file, p_scale; scale = -1)
        @test !isfile(bad_file)
    finally
        rm(bad_file, force = true)
    end

    # Name collisions get deterministic suffixes; unique names stay unchanged
    col_p1 = Primer{Oligo}(msa, 1:4, true, Oligo("ACGT", "Dup"), 3, tm, -5.0, 0.5, 0.0)
    col_p2 = Primer{Oligo}(msa, 1:4, true, Oligo("ACGA", "Dup"), 3, tm, -5.0, 0.5, 0.0)
    col_p3 = Primer{Oligo}(msa, 1:4, true, Oligo("ACGG", "Dup"), 3, tm, -5.0, 0.5, 0.0)
    io = IOBuffer()
    @test_logs (:warn, r"Evrogen name collision") (:warn, r"Evrogen name collision") export_evrogen(io, [col_p1, col_p2, col_p3])
    @test String(take!(io)) ==
          "Dup_F_1; ACGT; 0.04\nDup_F_1_2; ACGA; 0.04\nDup_F_1_3; ACGG; 0.04\n"

    pair_dup = Amplicon(col_p1, p_rev)
    io = IOBuffer()
    @test_logs (:warn, r"Skipping duplicate Evrogen reagent") (:warn, r"Skipping duplicate Evrogen reagent") export_evrogen(io, [pair_dup, pair_dup])
    @test String(take!(io)) ==
          "Dup_F_1; ACGT; 0.04\nRev_R_8; TGCA; 0.04\n"
end

@testset "Evrogen Export: Nested and Differential Amplicons" begin
    msa = MSA(["ACGTACGT", "ACGTACGT"])
    tm = (mean = 55.0, quantile = (53.0, 57.0), min = 53.0, max = 57.0)
    mkp(desc, pos, is_fwd, seq) = Primer{Oligo}(
        msa, pos, is_fwd, Oligo(seq, desc), 3, tm, -5.0, 0.5, 0.0,
    )

    outer_f = mkp("OuterF", 1:4, true, "AAAA")
    outer_r = mkp("OuterR", 5:8, false, "TTTT")
    inner_f = mkp("InnerF", 2:5, true, "CCCC")
    inner_r = mkp("InnerR", 4:7, false, "GGGG")
    outer = Amplicon(outer_f, outer_r)
    inner = Amplicon(inner_f, inner_r)
    nested = NestedAmplicon(outer, inner)

    make_diff(prefix) = begin
        sub_f = DifferentialPrimer(mkp(prefix * "SubF", 1:4, true, "ACGT"), [1], [2], 0.9, 0.1, 0.8)
        sub_r = DifferentialPrimer(mkp(prefix * "SubR", 5:8, false, "TGCA"), [1], [2], 0.9, 0.1, 0.8)
        oth_f = DifferentialPrimer(mkp(prefix * "OthF", 1:4, true, "ACGA"), [2], [1], 0.9, 0.1, 0.8)
        oth_r = DifferentialPrimer(mkp(prefix * "OthR", 5:8, false, "TGCT"), [2], [1], 0.9, 0.1, 0.8)
        fsite = DifferentialSite(sub_f, oth_f, 0.8)
        rsite = DifferentialSite(sub_r, oth_r, 0.8)
        return DifferentialAmplicon(
            Amplicon(sub_f, sub_r), Amplicon(oth_f, oth_r),
            fsite, rsite, 0.9, 0.1, 0.9, 0.1, 0.8,
        )
    end

    diff = make_diff("")
    inner_diff = make_diff("In")
    nested_diff = NestedDifferentialAmplicon(diff, inner_diff)

    io = IOBuffer()
    export_evrogen(io, nested)
    @test String(take!(io)) == "OuterF_F_1; AAAA; 0.04\nOuterR_R_8; TTTT; 0.04\nInnerF_F_2; CCCC; 0.04\nInnerR_R_7; GGGG; 0.04\n"

    io = IOBuffer()
    export_evrogen(io, diff)
    @test String(take!(io)) == "SubF_F_1; ACGT; 0.04\nSubR_R_8; TGCA; 0.04\nOthF_F_1; ACGA; 0.04\nOthR_R_8; TGCT; 0.04\n"

    io = IOBuffer()
    export_evrogen(io, nested_diff)
    @test String(take!(io)) == "SubF_F_1; ACGT; 0.04\nSubR_R_8; TGCA; 0.04\nOthF_F_1; ACGA; 0.04\nOthR_R_8; TGCT; 0.04\nInSubF_F_1; ACGT; 0.04\nInSubR_R_8; TGCA; 0.04\nInOthF_F_1; ACGA; 0.04\nInOthR_R_8; TGCT; 0.04\n"

    # Mixed vector of plain/nested/differential amplicons preserves vector + flatten order
    io = IOBuffer()
    export_evrogen(io, AbstractAmplicon[outer, diff])
    @test String(take!(io)) == "OuterF_F_1; AAAA; 0.04\nOuterR_R_8; TTTT; 0.04\nSubF_F_1; ACGT; 0.04\nSubR_R_8; TGCA; 0.04\nOthF_F_1; ACGA; 0.04\nOthR_R_8; TGCT; 0.04\n"

    # Duplicate reagents across flattened reactions are skipped with warnings
    io = IOBuffer()
    @test_logs (:warn, r"Skipping duplicate Evrogen reagent") (:warn, r"Skipping duplicate Evrogen reagent") export_evrogen(io, AbstractAmplicon[outer, nested])
    @test String(take!(io)) == "OuterF_F_1; AAAA; 0.04\nOuterR_R_8; TTTT; 0.04\nInnerF_F_2; CCCC; 0.04\nInnerR_R_7; GGGG; 0.04\n"

    # Name collisions between different reagents get suffix + warnings in Amplicon path
    dup_a = Amplicon(mkp("Same", 1:4, true, "AAAA"), mkp("SameR", 5:8, false, "TTTT"))
    dup_b = Amplicon(mkp("Same", 1:4, true, "CCCC"), mkp("SameR", 5:8, false, "GGGG"))
    io = IOBuffer()
    @test_logs (:warn, r"Evrogen name collision") (:warn, r"Evrogen name collision") export_evrogen(io, [dup_a, dup_b])
    @test String(take!(io)) == "Same_F_1; AAAA; 0.04\nSameR_R_8; TTTT; 0.04\nSame_F_1_2; CCCC; 0.04\nSameR_R_8_2; GGGG; 0.04\n"

    # File overload and scale validation
    tmpfile = tempname() * ".txt"
    try
        ret = export_evrogen(tmpfile, nested; scale = "0.2")
        @test ret == tmpfile
        @test readlines(tmpfile) == [
            "OuterF_F_1; AAAA; 0.2",
            "OuterR_R_8; TTTT; 0.2",
            "InnerF_F_2; CCCC; 0.2",
            "InnerR_R_7; GGGG; 0.2",
        ]
    finally
        rm(tmpfile, force = true)
    end
    @test_throws ArgumentError export_evrogen(IOBuffer(), nested; scale = 0)
    @test_throws MethodError export_evrogen(IOBuffer(), diff.forward_site)
end
