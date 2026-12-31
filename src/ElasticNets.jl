module ElasticNets

using LinearAlgebra
using PDBTools
using CairoMakie

export GNM, ANM, compute_kirchhoff, compute_hessian, compute_gnm_modes,
       compute_anm_modes, compute_anm_covariance, compute_anm_cross_correlation,
       compute_covariance, predicted_bfactors,
       compute_hinge_sites, compute_cross_correlation,
       plot_cross_correlation, generate_cross_correlation, plot_mode_shape,
       square_fluctuation, plot_square_fluctuation, plot_protein_mode, plot_anm_mode

include("enms/gnm.jl")
include("enms/anm.jl")

end
