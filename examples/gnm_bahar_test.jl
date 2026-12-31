#=
Recreate for test purposes the tutorial example from Bahar et al.
    https://www.bahargroup.org/prody/tutorials/enm_analysis/gnm.html
=#
using ElasticNets
using PDBTools
using CairoMakie

## Load the 1AAR structure of ubiquitin
ubi = wget("1aar")
calphas = select(ubi, "name CA and chain A")

# Remove the C terminal residues
calphas = select(calphas, "resnum < 71")

## Build the Kirchhoff matrix
ubiq = ElasticNets.GNM("1AAR", calphas; cutoff=10.0, gamma=1.0)

## get eigenvalues and eigenvectors
ubiq_values, ubiq_vectors = ElasticNets.compute_gnm_modes(ubiq.kirchhoff)

# Delete the zero eigenvalue corresponding to rigid translation
nonzero_indices = findall(ubiq_values .> 10 * eps(Float64) * maximum(abs, ubiq_values))
ubiq_values = ubiq_values[nonzero_indices]
ubiq_vectors = ubiq_vectors[:, nonzero_indices]
# Keep 20 slowest nonzero modes
ubiq_values = ubiq_values[1:20]
ubiq_vectors = ubiq_vectors[:, 1:20]

# print the eigenvalues as an array with precision 2 digits
println(round.(ubiq_values, digits=3))
println(round.(ubiq_vectors, digits=3))

## compute covariance matrix for 20 non-zero modes
ubiq_cov = ElasticNets.compute_covariance(ubiq.kirchhoff; m=20)
println(round.(ubiq_cov, digits=3))

## Print the slowest mode value and vector
println("Slowest mode value: ", round(ubiq_values[1], digits=3))
println("Slowest mode vector: ", round.(ubiq_vectors[:, 1], digits=3))

## calculate hinge residues based on the slowest mode
# Here we define hinge residues as those with minimal displacement in the slowest mode
slowest_mode_vector = ubiq_vectors[:, 1]
hinge_threshold = 0.1 * maximum(abs, slowest_mode_vector)
hinge_residues = findall(abs.(slowest_mode_vector) .< hinge_threshold)
println("Hinge residues: ", hinge_residues)

## plot cross-correlation matrix
ubiq_cross_corr = ElasticNets.compute_cross_correlation(ubiq.kirchhoff; m=20)
println(round.(ubiq_cross_corr, digits=3))
heatmap(ubiq_cross_corr, colormap=Reverse(:RdBu), 
    axis=(title="Cross-Correlation Matrix", xlabel="Residue", ylabel="Residue"))

## Plot the slow mode shape using ElasticNets
mode_shape, mode_figure = ElasticNets.plot_mode_shape(ubiq, ; title="Slowest Mode Shape")
display(mode_figure)

## Plot squared fluctuations for each residue using ElasticNets
squared_fluctuations, fluctuation_figure = ElasticNets.plot_square_fluctuation(ubiq, ; title="Squared Fluctuations")
display(fluctuation_figure)

## Plot protein mode for the slowest mode
protein_mode, protein_deformed, protein_mode_figure = ElasticNets.plot_protein_mode(ubiq, 1; title="Protein Mode - Slowest")
display(protein_mode_figure)