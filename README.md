# ElasticNets [![Aqua](https://raw.githubusercontent.com/JuliaTesting/Aqua.jl/master/badge.svg)](https://github.com/JuliaTesting/Aqua.jl)

An implementation of Elastic Network Models in pure Julia
- Gaussian Network model (GNM)
- Anisotropic Network Model (ANM)

## Load structure data

Use PDBTools directly:

```julia
using PDBTools

atoms = read_pdb("data/1CRN.cif")
atoms = wget("1CRN")
```

`GNM` receives already-loaded and selected atoms. Use PDBTools to perform file
or network IO and atom selection:

```julia
atoms = read_pdb("data/1CRN.cif", "name CA")
model = GNM("crambin C-alpha network", atoms)
```

## GNM utilities
   1. `GNM(name, atoms; cutoff=7.0, gamma=1.0)`
      - Builds a model from already-loaded PDBTools atoms and stores its `name`, Kirchhoff matrix, and coordinates.
      - A precomputed matrix can be used directly with `GNM(name, kirchhoff, coordinates)`.
   2. `compute_kirchhoff(atoms; cutoff=7.0, gamma=1.0)`
      - Builds the GNM Kirchhoff matrix from atom positions. `cutoff` is the contact distance in Ångströms, and `gamma` is the positive spring constant used for contacts.
   3. `compute_gnm_modes(K)`
      - Returns `(eigenvalues, eigenvectors)` from the Kirchhoff matrix.
   4. `compute_covariance(K; m=nothing)`
      - Returns the covariance from the `m` slowest nonzero GNM modes. With `m=nothing`, uses every available nonzero mode.
   5. `compute_hinge_sites(K; modes=nothing, threshold=0.5)`
      - Returns hinge node indices based on eigenvector sign changes across network neighbors in the selected slow modes.
   6. `compute_cross_correlation(K; m=nothing)`
      - Normalizes the GNM covariance matrix so entries are in `[-1, 1]`.
   7. `plot_cross_correlation(input; m=nothing, labels=nothing, savepath=nothing)`
      - Plots the cross-correlation matrix with CairoMakie and returns `(correlation, figure)`.
   8. `generate_cross_correlation(name, atoms; ...)`
      - Builds and plots the GNM cross-correlation for already-loaded atoms and returns its matrix, figure, and model.
   9. `plot_mode_shape(input, mode=1; show_hinges=false, hinge_threshold=0.5, show_zero=true, labels=nothing, label_step=1, savepath=nothing)`
      - Plots one slow GNM mode shape, optionally marking hinge nodes with red stars and drawing the zero reference line. `label_step` controls x-axis label density.
  10. `square_fluctuation(input, mode=1)`
      - Returns mean-square fluctuations for one slow mode: `eigenvector[i]^2 / eigenvalue`.
  11. `plot_square_fluctuation(input, mode=1; show_hinges=false, hinge_threshold=0.5, labels=nothing, label_step=1, savepath=nothing)`
      - Plots per-node square fluctuations and optionally marks hinges with red circles. `label_step` controls x-axis label density.
  12. `plot_protein_mode(model, mode=1; displacement=5.0, positive_color=:tomato, negative_color=:royalblue, show_original=true, savepath=nothing)`
      - Generates a 3D protein-chain plot with bold segments partitioned by eigenvector sign and moved apart along the structure's principal axis.
  13. `predicted_bfactors(input; m=nothing, scale=8π^2 / 3)`
     - Converts the diagonal of the GNM covariance into per-node B-factor predictions. `scale` can be fitted to experimental values.

## ANM utilities

ANM models use the same immutable, validated value-model architecture:

```julia
atoms = read_pdb("data/1CRN.cif", "name CA")
model = ANM("1CRN anisotropic network", atoms; cutoff=15.0)
```

Kirchhoff-style custom construction is replaced by precomputed Hessians:

```julia
H = custom_hessian_builder(atoms)
model = ANM("custom ANM", H, coordinates)
```

The primary ANM operations are:

- `ANM(name, hessian, coordinates)` for a validated precomputed model.
- `ANM(name, atoms; cutoff=15.0, gamma=1.0)` for the standard threshold model.
- `compute_hessian(atoms; cutoff=15.0, gamma=1.0)` for an independent `3n × 3n` Hessian.
- `compute_anm_modes(model)` for anisotropic eigenvalues and eigenvectors.
- `compute_covariance(model; m=nothing)` for the Cartesian covariance matrix.
- `compute_anm_covariance(hessian; m=nothing)` for matrix-level covariance.
- `square_fluctuation(model, mode)` for per-node Cartesian fluctuations.
- `compute_anm_cross_correlation(model; m=nothing)` for node-level correlations.
- `plot_anm_mode(model, mode; displacement=1.0)` for directional deformations.