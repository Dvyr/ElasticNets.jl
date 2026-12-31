@testset "PDBTools structure loading" begin
    @test !isdefined(ElasticNets, :get_pdb_mm)

    mktempdir() do dir
        atoms = read_pdb(TEST_STRUCTURE)
        write_mmcif(joinpath(dir, "1ABC.cif"), atoms)
        loaded = read_pdb(joinpath(dir, "1ABC.cif"))
        selected = select(loaded, "name CA")
        model = GNM("1ABC", selected)
        @test length(loaded) == length(atoms)
        @test model.name == "1ABC"
    end

    @test_throws ArgumentError GNM("empty", String[])
end
