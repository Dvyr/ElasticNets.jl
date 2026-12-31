using ElasticNets
using Test
using Aqua
using LinearAlgebra
using PDBTools

@testset "ElasticNets.jl" begin
    @testset "Code quality (Aqua.jl)" begin
        Aqua.test_all(ElasticNets)
    end

    @testset "PDBTools structure loading" begin
        @test !isdefined(ElasticNets, :get_pdb_mm)

        mktempdir() do dir
            atoms = read_pdb(joinpath(@__DIR__, "..", "data", "1CRN.cif"))
            write_mmcif(joinpath(dir, "1ABC.cif"), atoms)
            loaded = read_pdb(joinpath(dir, "1ABC.cif"))
            selected = select(loaded, "name CA")
            model = GNM("1ABC", selected)
            @test length(loaded) == length(atoms)
            @test model.name == "1ABC"
        end

        @test_throws ArgumentError GNM("empty", String[])
    end

    @testset "GNM" begin
        atoms = read_pdb(joinpath(@__DIR__, "..", "data", "1CRN.cif"), "name CA")
        model = GNM("1CRN", atoms; cutoff=7.0, gamma=1.0)

        K = compute_kirchhoff(atoms; cutoff=7.0)
        n = length(atoms)

        @test model.name == "1CRN"
        @test size(model.kirchhoff) == (n, n)
        @test model.kirchhoff == K
        @test size(model.coordinates) == (n, 3)
        @test GNM("custom", K, model.coordinates).kirchhoff == K
        @test_throws ArgumentError GNM("asymmetric", [0.0 1.0; 0.0 0.0], zeros(2, 3))
        @test_throws ArgumentError GNM("wrong size", K, zeros(1, 3))
        @test_throws ArgumentError GNM("wrong columns", K, zeros(n, 2))
        @test size(K) == (n, n)
        @test issymmetric(K)
        @test all(isapprox.(sum(K, dims=2), 0.0; atol=1e-10))
        @test all(diag(K) .>= 0.0)

        offdiag = [K[i, j] for i in 1:n for j in 1:n if i != j]
        @test all(x -> x == 0.0 || x == -1.0, offdiag)

        evals, evecs = compute_gnm_modes(K)
        @test length(evals) == n
        @test size(evecs) == (n, n)
        @test all(evals .>= -1e-10)

        K_gamma = compute_kirchhoff(atoms; cutoff=7.0, gamma=2.5)
        @test isapprox(K_gamma, 2.5 .* K)
        gamma_evals, = compute_gnm_modes(K_gamma)
        @test isapprox(gamma_evals, 2.5 .* evals; rtol=1e-10)

        covariance = compute_covariance(K)
        covariance_model = compute_covariance(model)
        covariance_one = compute_covariance(K; m=1)
        evals, evecs = compute_gnm_modes(K)
        scale = max(1.0, maximum(abs, evals))
        nonzero = findall(evals .> 10 * eps(Float64) * scale)

        @test size(covariance) == (n, n)
        @test issymmetric(covariance)
        @test isapprox(covariance, covariance_model)
        @test eigen(Matrix(covariance)).values[end] >= 0.0
        @test covariance_one ≈
              (evecs[:, nonzero[1]] / sqrt(evals[nonzero[1]])) *
              transpose(evecs[:, nonzero[1]] / sqrt(evals[nonzero[1]]))
        @test_throws ArgumentError compute_covariance(K; m=0)
        @test_throws ArgumentError compute_covariance(K; m=length(nonzero) + 1)

        chain = [2.0 -1.0 0.0 0.0;
                 -1.0 2.0 -1.0 0.0;
                 0.0 -1.0 2.0 -1.0;
                 0.0 0.0 -1.0 1.0]
        hinges = compute_hinge_sites(chain; modes=1, threshold=0.5)
        @test hinges isa Vector{Int}
        @test all(1 <= i <= 4 for i in hinges)
        @test !isempty(compute_hinge_sites(model; modes=1, threshold=0.0))
        @test_throws ArgumentError compute_hinge_sites(chain; modes=0)
        @test_throws ArgumentError compute_hinge_sites(chain; modes=[0])
        @test_throws ArgumentError compute_hinge_sites(chain; threshold=-0.1)

        correlation = compute_cross_correlation(model; m=2)
        @test size(correlation) == (n, n)
        @test issymmetric(correlation)
        @test all(isapprox.(diag(correlation), 1.0; atol=1e-10))
        @test all(-1.0 .<= correlation .<= 1.0)
        @test_throws ArgumentError compute_cross_correlation(K; m=0)

        mktempdir() do dir
            plotted_correlation, figure =
                plot_cross_correlation(model; m=2, savepath=joinpath(dir, "cross-correlation.png"))
            @test size(plotted_correlation) == (n, n)
            @test isfile(joinpath(dir, "cross-correlation.png"))
        end

        generated_correlation, generated_figure, generated_model =
            generate_cross_correlation("1CRN", atoms; m=2)
        @test size(generated_correlation) == (n, n)
        @test generated_model.name == "1CRN"

        mode_shape, mode_figure = plot_mode_shape(
            model,
            1;
            show_hinges=true,
            hinge_threshold=0.5,
            show_zero=true,
        )
        @test length(mode_shape) == n
        @test isfinite(maximum(mode_shape))

        mktempdir() do dir
            saved_shape, saved_figure = plot_mode_shape(
                K,
                1;
                show_hinges=false,
                show_zero=false,
                savepath=joinpath(dir, "mode-shape.png"),
            )
            @test length(saved_shape) == n
            @test isfile(joinpath(dir, "mode-shape.png"))
        end
        @test_throws ArgumentError plot_mode_shape(K, 0)

        fluctuation = square_fluctuation(model, 1)
        @test length(fluctuation) == n
        @test all(fluctuation .>= 0.0)
        @test isapprox(fluctuation, square_fluctuation(K, 1))

        mktempdir() do dir
            plotted_fluctuation, fluctuation_figure = plot_square_fluctuation(
                model,
                1;
                show_hinges=true,
                hinge_threshold=0.5,
                savepath=joinpath(dir, "square-fluctuation.png"),
            )
            @test length(plotted_fluctuation) == n
            @test all(plotted_fluctuation .>= 0.0)
            @test isfile(joinpath(dir, "square-fluctuation.png"))
        end
        @test_throws ArgumentError square_fluctuation(K, 0)

        mode_shape_3d, deformed_coordinates, protein_figure =
            plot_protein_mode(model, 1; displacement=3.0)
        @test length(mode_shape_3d) == n
        @test size(deformed_coordinates) == (n, 3)

        mktempdir() do dir
            saved_3d_shape, saved_3d_coordinates, saved_3d_figure =
                plot_protein_mode(
                    model,
                    1;
                    displacement=2.0,
                    show_original=true,
                    savepath=joinpath(dir, "protein-mode.png"),
                )
            @test size(saved_3d_coordinates) == (n, 3)
            @test isfile(joinpath(dir, "protein-mode.png"))
        end
        @test_throws ArgumentError plot_protein_mode(model, 0)
        @test_throws ArgumentError plot_protein_mode(model, 1; displacement=-1.0)

        @test_throws ArgumentError plot_mode_shape(K, n + 1)

        @test_throws ArgumentError compute_kirchhoff(Float64[]; cutoff=7.0)
        @test_throws ArgumentError compute_kirchhoff(atoms; cutoff=0.0)
        @test_throws ArgumentError compute_kirchhoff(atoms; cutoff=7.0, gamma=0.0)
        @test_throws ArgumentError compute_gnm_modes(ones(2, 3))
        @test_throws ArgumentError compute_gnm_modes([1.0 0.0; 1.0 1.0])
    end

    @testset "ANM" begin
        atoms = read_pdb(joinpath(@__DIR__, "..", "data", "1CRN.cif"), "name CA")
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
        @test_throws ArgumentError ANM("asymmetric", ones(6, 6) + [0 1 zeros(Int, 1, 4); zeros(5, 6)], zeros(2, 3))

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
end
