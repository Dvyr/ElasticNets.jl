using ElasticNets, PDBTools
using CairoMakie


## A simple example of reading a PDB/mmCIF structure file using PDBTools
atoms = read_pdb(joinpath(@__DIR__, "..", "data", "1CRN.cif"))

## Select C\alpha atoms
ca_atoms = select(atoms, "name CA")

## Plot distance maps
distance_map = contact_map(ca_atoms; gap=4, discrete=false, dmax=8.0)
distance_map = contact_map(ca_atoms, gap=0, discrete=false, dmax=100.0)
heatmap(distance_map; colormap=:davos)

discrete_map = contact_map(ca_atoms; gap=1, discrete=true, dmax=8.0) # chain A only
heatmap(discrete_map)

## Difference or sum of maps
pdb = wget("2cpb", "model 1 2")
models = collect(eachmodel(pdb))
c1 = contact_map(models[1])
c2 = contact_map(models[2])
heatmap(c2 - c1)

# Blue dots indicate contacts present in the first set, but not in the second, and red dots the contacts present in the second but not in the first.

## Alternate visualization
c1 = contact_map(models[1]; discrete=false, dmax=12.0)
c2 = contact_map(models[2]; discrete=false, dmax=12.0)
c_diff = c2 - c1
heatmap(c_diff)

## Plot customization
#= Common customization options of heatmap are (see heatmap(::ContactMap) for all of them):

xstep, ystep: the stride of the residue labels on the axes;
colormap: the color map (default: :grayC for distances, black for binary maps);
clims: the range of the color scale;
colorbar, colorbar_title: the color bar and its title (default: "distance (Å)" for distances, no color bar for binary maps);
size: the size of the figure.

Above, we illustrated this by changing the color map of the distance map. The figure can be saved with CairoMakie.save("map.png", fig). =#

# REPL visualization: c1.matrix

## Slicing etc.
c1[1:5, 1:5] # Example of slicing the contact map matrix
c1[1:5, :]   # Example of slicing the first 5 rows
c1[:, 1:5]   # Example of slicing the first 5 columns
c1[1:5, 1:5] .= 0  # Example of modifying a slice of the contact map matrix
c1[1:5, :] .= 0    # Example of modifying the first 5 rows
c1[:, 1:5] .= 0    # Example of modifying the first 5 columns

row = c1[20,:]
plot(row)

