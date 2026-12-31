using Test
using Aqua
using JET
using Random

using DePPA
using DePPA.Oligos
using DePPA.Alignments
using DePPA.Primers

Random.seed!(42)

@testset verbose = true failfast = true "DePPA.jl" begin
    @testset "Code quality (Aqua.jl)" Aqua.test_all(DePPA)
    @testset "Code linting (JET.jl)" JET.test_package(DePPA; target_modules = (DePPA,))
    @testset "FastaIO extension fallback" begin
        @test_throws ErrorException DePPA.Utils._read_fasta_file("dummy.fasta")
        @test_throws ErrorException DePPA.Utils._read_fasta_string(">s\nACGT\n")
        @test_throws ErrorException DePPA.Utils._write_fasta_records([("s", "ACGT")])
    end

    @testset "Oligos" include("test_oligos.jl")
    @testset "Alignments" include("test_alignments.jl")

    @testset "Extension Hooks Fallback" begin
        @test_throws ErrorException Primers._ext_revcomp("A")
        @test_throws ErrorException Primers._ext_tm(Oligo("A"); max_samples=1, quantile_level=0.8, conditions=:pcr)
        @test_throws ErrorException Primers._ext_dg(Oligo("A"); max_samples=1, temp=37.0)
        @test_throws ErrorException Primers._ext_gc_content(Oligo("A"))
        @test_throws ErrorException Oligos.unfolded_proportion(Oligo("ACGT"); temp=37.0, max_samples=10)
        @test isnothing(DePPA.Utils._progress_bar(2))
        @test DePPA.Utils._progress_next!(nothing) === nothing
    end

    @testset "Primers" include("test_primers.jl")
    @testset "Real pipeline" include("test_pipeline.jl")
    @testset "Show methods" include("test_show.jl")
    @testset "SeqFold methods" include("test_seqfold.jl")
    @testset "Export Primers" include("test_export.jl")
end
