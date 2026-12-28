using Test
using DePPA.Alignments
using DePPA.Oligos
using DePPA.Primers

@testset "Evrogen Export" begin
    msa = MSA(["ACGTACGT", "ACGTACGT"])
    tm = (mean = 55.0, conf = (53.0, 57.0), min = 53.0, max = 57.0)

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

    pair1 = p1 => p2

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

        # Vector of pairs
        io = IOBuffer()
        export_evrogen(io, [pair1, pair1])
        content = String(take!(io))
        @test occursin("MyForward_F_1; ACGT; 0.04", content)
        @test occursin("MyReverse_R_8; TGCA; 0.04", content)
        @test length(split(content, '\n')) == 5 # 4 lines + empty trailing line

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
    tm = (mean = 55.0, conf = (53.0, 57.0), min = 53.0, max = 57.0)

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
    @test export_evrogen(io, Pair{Primer{DegenOligo},Primer{DegenOligo}}[]) |> isnothing
    @test String(take!(io)) == ""

    io = IOBuffer()
    export_evrogen(io, p_oligo => p_rev; scale = 1)
    @test String(take!(io)) == "OligoP_F_1; ACGT; 1\nRev_R_8; TGCA; 1\n"

    p_bad = Primer{Oligo}(msa, 1:4, true, Oligo("ACGT", "A\nB\rC;D"), 3, tm, -5.0, 0.5, 0.0)
    io = IOBuffer()
    export_evrogen(io, p_bad)
    @test String(take!(io)) == "A B C D_F_1; ACGT; 0.04\n"
end
