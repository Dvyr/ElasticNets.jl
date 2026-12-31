using ElasticNets
using Test
using Aqua
using LinearAlgebra
using PDBTools

const TEST_STRUCTURE = joinpath(@__DIR__, "..", "data", "1CRN.cif")

@testset "ElasticNets.jl" begin
    include("aqua.jl")
    include("pdbtools.jl")
    include("gnm.jl")
    include("anm.jl")
end
