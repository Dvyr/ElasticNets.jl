@testset "ANM" begin
    atoms = read_pdb(TEST_STRUCTURE, "name CA")
    model = ANM("1CRN", atoms; cutoff=15.0)
    H = compute_hessian(atoms; cutoff=15.0)
    n = length(atoms)

    @test model.name == "1CRN"
    @test size(model.hessian) == (3n, 3n)
    @test model.hessian == H
    @test size(model.coordinates) == (n, 3)
    @test issymmetric(H)
    @test all(isapprox.(sum(H, dims=1), 0.0; atol=1e-10))
    @test ANM("custom", H, model.coordinates).hessian == H
    @test_throws ArgumentError ANM("wrong size", zeros(2n, 2n), model.coordinates)
    @test_throws ArgumentError ANM(
        "asymmetric",
        ones(6, 6) + [0 1 zeros(Int, 1, 4); zeros(5, 6)],
        zeros(2, 3),
    )

    eigenvalues, eigenvectors = compute_anm_modes(model)
    @test length(eigenvalues) == 3n
    @test size(eigenvectors) == (3n, 3n)
    @test count(abs.(eigenvalues) .< 1e-8) >= 6
    @test all(eigenvalues .>= -1e-9)

    covariance = compute_covariance(model; m=2)
    @test size(covariance) == (3n, 3n)
    @test issymmetric(covariance)

    fluctuation = square_fluctuation(model, 1)
    @test length(fluctuation) == n
    @test all(fluctuation .>= 0.0)

    correlation = compute_anm_cross_correlation(model; m=2)
    @test size(correlation) == (n, n)
    @test issymmetric(correlation)
    @test all(isapprox.(diag(correlation), 1.0; atol=1e-10))
    @test all(-1.0 .<= correlation .<= 1.0)

    directions, deformed, figure = plot_anm_mode(model, 1)
    @test size(directions) == (n, 3)
    @test size(deformed) == (n, 3)

    @test_throws ArgumentError compute_hessian(Float64[])
    @test_throws ArgumentError compute_hessian(atoms; cutoff=0.0)
    @test_throws ArgumentError compute_anm_modes(ones(4, 4))
    @test_throws ArgumentError compute_anm_modes([1.0 0.0; 1.0 1.0])
    @test_throws ArgumentError square_fluctuation(model, 0)
    @test_throws ArgumentError compute_covariance(model; m=0)
end
