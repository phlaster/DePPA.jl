import DePPA.Oligos: NON_DEGEN_BASES, DEGEN_BASES, ALL_BASES, IUPAC_COUNTS,
    IUPAC_B2V, IUPAC_V2B, IUPAC_GC_CONTENT, IUPAC_PROBS, DNA_COMP_TABLE_DEG

const NUM_RANDOM_TESTS = 10

rseq(len, bases) = join(rand(bases, len))
rdesc() = join(rand('1':'z', rand(0:150)))
rolg(::Type{Oligo}, len) = Oligo(rseq(len, NON_DEGEN_BASES), rdesc())
rolg(::Type{DegenOligo}, len) = DegenOligo(rseq(len, ALL_BASES), rdesc())
function rolg(::Type{GappedOligo}, len)
    iszero(len) && return GappedOligo("", rdesc())
    seq_chars = collect(ALL_BASES)
    append!(seq_chars, fill('-', 5))
    seq = rseq(len, seq_chars)
    while count(==('-'), seq) == len
        seq = rseq(len, seq_chars)
    end
    return GappedOligo(seq, rdesc())
end

@testset "Types" begin
    @test Oligo <: AbstractOligo <: AbstractString
    @test DegenOligo <: AbstractDegen <: AbstractOligo
    @test GappedOligo <: AbstractGapped <: AbstractDegen <: AbstractOligo

    @test OligoView <: AbstractOligo
    @test OligoView{Union{Oligo, DegenOligo, GappedOligo}} <: AbstractOligo
    @test_throws TypeError OligoView{Int}
    @test_throws TypeError OligoView{OligoView{Oligo}}

    @test NonDegenIterator{Union{Oligo, DegenOligo}} <: NonDegenIterator
    @test fieldtype(NonDegenIterator{Oligo}, :n_variants) === BigInt
    @test_throws TypeError NonDegenIterator{Int}
    @test_throws TypeError NonDegenIterator{GappedOligo}
end

@testset "IUPAC Tables" begin
    @test length(IUPAC_B2V) == 15
    @test all(IUPAC_V2B[v] == k for (k, v) in IUPAC_B2V)
    @test all(IUPAC_COUNTS[k] == length(v) for (k, v) in IUPAC_B2V)
    @test all(sum(IUPAC_PROBS[k]) ≈ 1.0 for k in keys(IUPAC_B2V))
    @test all(0.0 <= p <= 1.0 for probs in values(IUPAC_PROBS) for p in probs)
    @test IUPAC_GC_CONTENT['S'] == 1.0
    @test IUPAC_GC_CONTENT['W'] == 0.0
    for c in ALL_BASES
        comp = Char(DNA_COMP_TABLE_DEG[UInt8(c) + 0x01])
        @test comp in ALL_BASES
        @test Char(DNA_COMP_TABLE_DEG[UInt8(comp) + 0x01]) == c
        @test DNA_COMP_TABLE_DEG[UInt8(lowercase(c)) + 0x01] == UInt8(comp)
    end
    @test DNA_COMP_TABLE_DEG[UInt8('-') + 0x01] == UInt8('-')
end

@testset "Oligo Construction" begin
    @test Oligo() == Oligo("", "") == Oligo("")
    @test Oligo() !== Oligo("", "123")

    for _ in 1:NUM_RANDOM_TESTS
        len = rand(0:50)
        seq = rseq(len, NON_DEGEN_BASES)
        descr = rdesc()
        oligo = Oligo(seq, descr)
        @test oligo isa Oligo
        @test String(oligo) == uppercase(seq)
        @test description(oligo) == descr

        @test Oligo(DegenOligo(seq)) == oligo
        @test Oligo(GappedOligo(seq)) == oligo
    end

    for bad_char in setdiff('A':'Z', NON_DEGEN_BASES)
        @test_throws ErrorException Oligo("ACGT$bad_char")
    end
end

@testset "DegenOligo Construction" begin
    @test DegenOligo() == DegenOligo("")

    for _ in 1:NUM_RANDOM_TESTS
        len = rand(0:50)
        seq = rseq(len, ALL_BASES)
        descr = rdesc()
        deg_oligo = DegenOligo(seq, descr)
        @test deg_oligo isa DegenOligo
        @test String(deg_oligo) == uppercase(seq)
        @test description(deg_oligo) == descr

        if !any(c -> c in DEGEN_BASES, seq)
            nondeg = Oligo(seq, descr)
            @test DegenOligo(nondeg) == deg_oligo
        end
    end

    for bad_char in setdiff('A':'Z', ALL_BASES)
        @test_throws ErrorException DegenOligo("ACGTN$bad_char")
    end

    # Lowercase input is accepted and normalized
    @test String(DegenOligo("acgtn")) == "ACGTN"
end

@testset "GappedOligo Construction" begin
    @test GappedOligo() == GappedOligo("")

    for seq in ["-", "--A--", "A--", "--A", "A---T", "-G-C-", "ACGT", ""]
        go = GappedOligo(seq)
        @test String(go) == seq
        @test String(parent(go)) == filter(!=('-'), seq)
    end

    @test GappedOligo("A---T").gaps == [2 => 3]
    @test GappedOligo("-G-C-").gaps == [1 => 1, 2 => 1, 3 => 1]
    @test GappedOligo("ACGT").gaps == Pair{Int, Int}[]

    for _ in 1:NUM_RANDOM_TESTS
        len = rand(1:50)
        go = rolg(GappedOligo, len)
        seq_str = String(go)

        @test length(go) == len
        @test String(go) == seq_str
        @test String(parent(go)) == filter(!=('-'), seq_str)
        @test hasgaps(go) == any(==('-'), seq_str)
    end

    err = try
        GappedOligo("AC!")
        nothing
    catch e
        e
    end
    @test err isa ErrorException
    @test occursin("GappedOligo", sprint(showerror, err))
end

@testset "Indexing and Views" begin
    for T in (Oligo, DegenOligo, GappedOligo)
        for _ in 1:NUM_RANDOM_TESTS
            len = rand(0:50)
            oligo = rolg(T, len)

            @test_throws BoundsError oligo[0]

            if len > 0
                idx = rand(1:len)
                @test oligo[idx] == String(oligo)[idx]
                @test oligo[idx] isa Char

                full_view = oligo[1:len]
                @test full_view isa OligoView{T}
                @test String(full_view) == String(oligo)
                @test length(full_view) == len
            end

            if len >= 2
                start = rand(1:len - 1)
                stop = rand(start:len)
                view = oligo[start:stop]
                @test view isa OligoView
                @test String(view) == String(oligo)[start:stop]
                @test length(view) == stop - start + 1
                @test oligo_range(view) == start:stop
            end

            if len >= 4
                outer = oligo[2:len - 1]
                inner = outer[1:length(outer) - 1]
                @test String(inner) == String(oligo)[2:len - 2]
            end
        end
    end

    gapped = GappedOligo("A-C-G-T")
    @test gapped[1] == 'A'
    @test gapped[2] == '-'
    @test gapped[3] == 'C'
    @test gapped[4] == '-'
    @test gapped[5] == 'G'
    @test gapped[6] == '-'
    @test gapped[7] == 'T'
    @test [codeunit(gapped, i) for i in 1:length(gapped)] == collect(codeunits("A-C-G-T"))
    @test_throws BoundsError codeunit(gapped, 0)
    @test_throws BoundsError codeunit(gapped, length(gapped) + 1)
    @test isempty(GappedOligo(""))
    @test isempty(Oligo(""))
    @test isempty(DegenOligo(""))

    empty_oligo = Oligo("")
    @test_throws BoundsError empty_oligo[1]
    @test_throws BoundsError empty_oligo[1:1]
    non_empty = Oligo("A")
    @test_throws BoundsError non_empty[2]
    @test_throws BoundsError non_empty[0]
    @test_throws BoundsError non_empty[0:1]
    @test_throws BoundsError non_empty[1:2]
    @test_throws BoundsError non_empty[2:2]

    @test isvalid(Oligo("ACGT"), 1)
    @test isvalid(Oligo("ACGT"), 4)
    @test !isvalid(Oligo("ACGT"), 0)
    @test !isvalid(Oligo("ACGT"), 5)
    @test isvalid(gapped, 2)
    @test !isvalid(gapped, 8)
end

@testset "Degeneracy Properties" begin
    nondeg = Oligo("ACGT")
    @test iszero(n_deg_pos(nondeg))
    @test n_unique_oligos(nondeg) == 1
    @test !hasgaps(nondeg)

    deg = DegenOligo("ACGTNRYS")
    @test n_deg_pos(deg) == count(c -> c in DEGEN_BASES, "NRYS")
    @test n_unique_oligos(deg) == prod(IUPAC_COUNTS[c] for c in "NRYS")

    gapped_deg = GappedOligo("A-N-C-")
    @test n_deg_pos(gapped_deg) == 1
    @test n_unique_oligos(gapped_deg) == 4
    @test hasgaps(gapped_deg)

    view = deg[3:6]
    @test n_deg_pos(view) == count(c -> c in DEGEN_BASES, "GTNR")
    @test n_unique_oligos(view) == prod(IUPAC_COUNTS[c] for c in "NR")

    gapped_view = gapped_deg[1:4]
    @test n_deg_pos(gapped_view) == 1
    @test n_unique_oligos(gapped_view) == 4
    @test n_unique_oligos(GappedOligo("A-C")[2:2]) == 1
end

@testset "Non-Degenerate Iteration" begin
    @test isempty(collect(nondegens(Oligo(""))))

    nondeg = Oligo("ACGT", "test")
    nondeg_iter = collect(nondegens(nondeg))
    @test only(nondeg_iter) == nondeg
    @test description(only(nondeg_iter)) == "test"

    deg = DegenOligo("ACN", "test")
    nondeg_iter = collect(nondegens(deg))
    @test length(nondeg_iter) == 4
    @test Set(String.(nondeg_iter)) == Set(["ACA", "ACC", "ACG", "ACT"])
    @test all(description(o) == "Non-degen sample from: test" for o in nondeg_iter)

    # Empty description must be consistent for the first and later iterator elements
    empty_desc_iter = collect(nondegens(DegenOligo("ACN")))
    @test all(description(o) == "Non-degen sample" for o in empty_desc_iter)

    gapped_nogaps_deg = GappedOligo("AANC", "test")
    nondeg_iter = collect(nondegens(gapped_nogaps_deg))
    @test length(nondeg_iter) == 4
    expected = ["AAAC", "AAGC", "AACC", "AATC"]
    @test Set(String.(nondeg_iter)) == Set(expected)

    for _ in 1:NUM_RANDOM_TESTS
        len = rand(1:8)
        deg = rolg(DegenOligo, len)
        nd_iter = nondegens(deg)
        @test length(nd_iter) == n_unique_oligos(deg)
        @test length(collect(nd_iter)) == n_unique_oligos(deg)
    end
end

@testset "Gapped Non-Degenerate Iteration" begin
    @test isempty(collect(nondegens(GappedOligo(""))))

    gapped_nogaps = GappedOligo("ACN", "test")
    nondeg_iter = collect(nondegens(gapped_nogaps))
    @test length(nondeg_iter) == 4
    @test Set(String.(nondeg_iter)) == Set(["ACA", "ACC", "ACG", "ACT"])
    @test all(o isa GappedOligo for o in nondeg_iter)

    gapped_deg = GappedOligo("A-N-", "test")
    gapped_iter = collect(nondegens(gapped_deg))
    @test length(gapped_iter) == 4
    expected = ["A-A-", "A-C-", "A-G-", "A-T-"]
    @test Set(String.(gapped_iter)) == Set(expected)
    @test all(o isa GappedOligo for o in gapped_iter)
    @test all(hasgaps(o) for o in gapped_iter)

    for o in gapped_iter
        @test o.gaps == gapped_deg.gaps
        @test length(o) == length(gapped_deg)
    end

    complex_gapped = GappedOligo("-R-S-", "test")
    # R -> A, G
    # S -> C, G
    # Expected: -A-C-, -A-G-, -G-C-, -G-G-
    complex_iter = collect(nondegens(complex_gapped))
    @test length(complex_iter) == 4
    expected_complex = ["-A-C-", "-A-G-", "-G-C-", "-G-G-"]
    @test Set(String.(complex_iter)) == Set(expected_complex)
    @test all(o.gaps == complex_gapped.gaps for o in complex_iter)
end

@testset "Sampling Functions" begin
    for T in (Oligo, DegenOligo, GappedOligo)
        for _ in 1:NUM_RANDOM_TESTS
            len = rand(1:50)
            oligo = rolg(T, len)
            sampled = sampleChar(oligo)
            @test sampled isa Char
            @test sampled in String(oligo)
        end
        @test_throws ArgumentError sampleChar(rolg(T, 0))
    end

    for T in (Oligo, DegenOligo, GappedOligo)
        for _ in 1:NUM_RANDOM_TESTS
            len = rand(5:50)
            oligo = rolg(T, len)
            view_len = rand(1:len)
            view = sampleView(oligo, view_len)
            @test view isa OligoView
            @test length(view) == view_len
            @test occursin(String(view), String(oligo))
        end
        empty_oligo = rolg(T, 0)
        @test_throws ArgumentError sampleView(empty_oligo, 1)
        non_empty = rolg(T, 3)
        @test_throws ArgumentError sampleView(non_empty, 4)
    end

    # max/min GC sampling: deterministic for codes with a unique extreme
    @test String(sample_max_gc(DegenOligo("RKY"))) == "GGC"
    @test String(sample_min_gc(DegenOligo("RKY"))) == "ATT"
    @test occursin("Max GC", description(sample_max_gc(DegenOligo("RK"))))
    @test occursin("Min GC", description(sample_min_gc(DegenOligo("RK"))))
    o = Oligo("ACGT")
    @test sample_max_gc(o) === o
    @test sample_min_gc(o) === o
    @test isempty(sample_max_gc(DegenOligo("")))
    @test sample_max_gc(Oligo("ACG")[1:2]) isa Oligo
    @test sample_min_gc(DegenOligo("ARN")[1:2]) isa DegenOligo
    @test sample_max_gc(GappedOligo("A-N-C-")[1:4]) isa GappedOligo
    @test iszero(n_deg_pos(sample_max_gc(DegenOligo("ARN")[1:2])))

    # Explicit RNG makes public sampling helpers reproducible without global state
    deg_rng = DegenOligo("NNNNNNNN")
    @test String(sampleNondeg(deg_rng; rng=MersenneTwister(1234))) ==
          String(sampleNondeg(deg_rng; rng=MersenneTwister(1234)))
    @test sampleChar(deg_rng; rng=MersenneTwister(7)) ==
          sampleChar(deg_rng; rng=MersenneTwister(7))
    @test String(sampleView(deg_rng, 4; rng=MersenneTwister(8))) ==
          String(sampleView(deg_rng, 4; rng=MersenneTwister(8)))
    @test String(sample_max_gc(deg_rng; rng=MersenneTwister(9))) ==
          String(sample_max_gc(deg_rng; rng=MersenneTwister(9)))
    @test String(sample_min_gc(deg_rng; rng=MersenneTwister(10))) ==
          String(sample_min_gc(deg_rng; rng=MersenneTwister(10)))

    for _ in 1:NUM_RANDOM_TESTS
        nondeg = rolg(Oligo, rand(0:50))
        @test sampleNondeg(nondeg) == nondeg

        deg = rolg(DegenOligo, rand(1:50))
        sampled = sampleNondeg(deg)
        @test sampled isa DegenOligo
        @test length(sampled) == length(deg)
        @test all(c in NON_DEGEN_BASES for c in String(sampled))

        gapped_deg = rolg(GappedOligo, rand(1:50))
        sampled = sampleNondeg(gapped_deg)
        @test sampled isa GappedOligo
        @test length(sampled) == length(gapped_deg)
        @test all(c in NON_DEGEN_BASES || c == '-' for c in String(sampled))
        @test iszero(n_deg_pos(sampled))
    end
end

@testset "Conversion and Promotion" begin
    @test convert(Oligo, DegenOligo("ACGT")) == Oligo("ACGT")
    @test convert(DegenOligo, Oligo("ACGT")) == DegenOligo("ACGT")
    @test convert(GappedOligo, Oligo("ACGT")) == GappedOligo("ACGT")

    @test promote_type(Oligo, DegenOligo) == DegenOligo
    @test promote_type(Oligo, GappedOligo) == GappedOligo
    @test promote_type(DegenOligo, GappedOligo) == GappedOligo
    @test promote_type(Oligo, String) == Oligo
    @test promote_type(DegenOligo, SubString) == DegenOligo

    @test Oligo("A") == "A"
    @test "A" == Oligo("A")
    @test DegenOligo("N") != Oligo("A")
    gapped = GappedOligo("A-C")
    @test gapped == GappedOligo("A-C")
    @test gapped != GappedOligo("AC-")
end

@testset "Iteration and Base Functions" begin
    for T in (Oligo, DegenOligo, GappedOligo)
        for _ in 1:NUM_RANDOM_TESTS
            len = rand(0:50)
            oligo = rolg(T, len)
            iterated = collect(oligo)
            @test length(iterated) == len
            @test String(oligo) == join(iterated)
        end
    end

    @test_throws ArgumentError sampleView(Oligo("AC"), 0)
    @test_throws ArgumentError sampleView(Oligo("AC"), -1)

    # Concatenation preserves the promoted type and joins descriptions
    @test String(Oligo("AC", "a") * DegenOligo("GN", "b")) == "ACGN"
    @test Oligo("AC", "a") * DegenOligo("GN", "b") isa DegenOligo
    @test description(Oligo("AC", "a") * DegenOligo("GN", "b")) == "a+b"
    @test description(Oligo("AC") * Oligo("GC", "b")) == "b"
    @test Oligo("AC") * GappedOligo("G-N") isa GappedOligo
    @test_throws ErrorException convert(Oligo, DegenOligo("ACGN"))

    gapped = GappedOligo("--A--")
    @test collect(gapped) == ['-', '-', 'A', '-', '-']

    for T in (Oligo, DegenOligo, GappedOligo)
        for _ in 1:NUM_RANDOM_TESTS
            len = rand(0:50)
            oligo = rolg(T, len)
            @test length(oligo) == len
            @test lastindex(oligo) == len
            @test ncodeunits(oligo) == len
        end
    end
end

@testset "Show Methods for Oligos" begin
    # Oligo
    o = Oligo("ACGT", "desc1")
    @test occursin("Oligo(\"ACGT\", len=4, desc=\"desc1\")", sprint(show, o))
    @test occursin("Oligo", sprint((io, x) -> show(io, MIME"text/plain"(), x), o))
    @test occursin("Sequence: ACGT", sprint((io, x) -> show(io, MIME"text/plain"(), x), o))

    # Truncated Oligo
    long_o = Oligo("ACGTACGTACGTACGTACGTACGT", "long")
    @test occursin("ACGTACGTACGTACGTA...", sprint(show, long_o))

    # DegenOligo
    d = DegenOligo("ACGTN", "desc2")
    @test occursin(
        "DegenOligo(\"ACGTN\", len=5, n_deg=1, vars=4, desc=\"desc2\")",
        sprint(show, d),
    )
    @test occursin(
        "Degenerate positions: 1",
        sprint((io, x) -> show(io, MIME"text/plain"(), x), d),
    )
    @test occursin(
        "Unique variants: 4",
        sprint((io, x) -> show(io, MIME"text/plain"(), x), d),
    )

    # GappedOligo
    g = GappedOligo("A-C-G", "desc3")
    @test occursin("GappedOligo(\"A-C-G\", len=5, gaps=2, desc=\"desc3\")", sprint(show, g))
    @test occursin(
        "Gapped sequence: A-C-G",
        sprint((io, x) -> show(io, MIME"text/plain"(), x), g),
    )
    @test occursin(
        "Length (with gaps): 5",
        sprint((io, x) -> show(io, MIME"text/plain"(), x), g),
    )
    @test occursin("Gaps: 2", sprint((io, x) -> show(io, MIME"text/plain"(), x), g))

    # OligoView
    v = o[2:4]
    @test occursin("OligoView(\"CGT\", len=3, range=2:4, desc=\"desc1\")", sprint(show, v))
    @test occursin(
        "Viewed sequence: CGT",
        sprint((io, x) -> show(io, MIME"text/plain"(), x), v),
    )
    @test occursin("Range: 2:4", sprint((io, x) -> show(io, MIME"text/plain"(), x), v))
end
