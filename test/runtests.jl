using ProtReader
using Test
using Aqua

@testset "ProtReader.jl" begin
    @testset "Code quality (Aqua.jl)" begin
        Aqua.test_all(ProtReader)
    end
    # Write your tests here.
end
