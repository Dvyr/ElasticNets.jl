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
ubiq_cov = ElasticNets.compute_covariance(ubiq.kirchhoff; m=10)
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
figure = Figure(size=(800, 800))
axis = Axis(
    figure[1, 1];
    title="Cross-Correlation Matrix",
    xlabel="Residue",
    ylabel="Residue",
    aspect=DataAspect(),
)
heatmap!(axis, ubiq_cross_corr; colormap=Reverse(:RdBu))
display(figure)

## Plot the slow mode shape using ElasticNets
mode_shape, mode_figure = ElasticNets.plot_mode_shape(
    ubiq;
    labels=resnum.(calphas),
    label_step=5,
    title="Slowest Mode Shape",
)
display(mode_figure)

## Plot squared fluctuations for each residue using ElasticNets
squared_fluctuations, fluctuation_figure = ElasticNets.plot_square_fluctuation(
    ubiq;
    labels=resnum.(calphas),
    label_step=5,
    title="Squared Fluctuations",
)
display(fluctuation_figure)

## Plot protein mode for the slowest mode
protein_mode, protein_deformed, protein_mode_figure = ElasticNets.plot_protein_mode(ubiq, 1; title="Protein Mode - Slowest")
display(protein_mode_figure)

## B-factor emulation
using Statistics
using LinearAlgebra

experimental_b = [atom.beta for atom in calphas]
predicted_b = predicted_bfactors(ubiq; m=10)

bmean = mean(experimental_b)
bpred_mean = mean(predicted_b)
slope = sum((experimental_b .- bmean) .* (predicted_b .- bpred_mean)) / sum((predicted_b .- bpred_mean).^2)
intercept = bmean - slope * bpred_mean
println("Linear fit: B_exp = ", round(slope, digits=3), " * B_pred + ", round(intercept, digits=3))

predicted_b = predicted_b* slope .+ intercept
println("Experimental B-factors: ", round.(experimental_b, digits=3))
println("Predicted B-factors: ", round.(predicted_b, digits=3))

r = cor(experimental_b, predicted_b)
println("Correlation coefficient: ", round(r, digits=3))

## Plot the experimental and predicted B-factors
using CairoMakie
figure_b = Figure(size=(800, 600))
axis_b = Axis(
    figure_b[1, 1];
    title="Experimental vs Predicted B-factors",
    xlabel="Residue",
    ylabel="B-factor",
)
lines!(axis_b, 1:length(experimental_b), experimental_b, label="Experimental")
lines!(axis_b, 1:length(predicted_b), predicted_b, label="Predicted")
axislegend(axis_b; position=:rt)
display(figure_b)
