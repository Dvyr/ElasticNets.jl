## Coordinate manipulations
using ElasticNets, PDBTools
using CairoMakie

## Read structure file
crn_example = joinpath(@__DIR__, "..", "data", "1CRN.cif")
atoms = read_pdb(crn_example)

## Extract coordinates
coords = positions(atoms[1:3])
println("Coordinates: ", coords)

## Extract coordinates for C\alpha atoms
ca_atoms = select(atoms, "name CA")
ca_coords = positions(ca_atoms)
println("C\alpha coordinates: ", ca_coords)

## Alternative way to extract coordinates for C\alpha atoms
ca_coords2 = positions(select(atoms, "name CA"))
println("C\alpha coordinates (alternative way): ", ca_coords2)

## Center of mass
println("Center of mass: ", center_of_mass(atoms))

## Translate coordinates to center of mass
#translated_coords = moveto!(atoms, -center_of_mass(atoms))
#println("Coordinates after translation to center of mass: ", positions(atoms[1:3]))

## distance
println("Distance between first two atoms: ", distance(atoms[1], atoms[10]))
println("Distance between first two atoms: ", distance(atoms[1:5], atoms[10:15]))

## Another example
model = wget("1BSX");
protein = select(model, "protein")
ligand = select(model, "resname T3")
println("Protein to lignad distance: ", distance(protein, ligand))

residues = collect(eachresidue(protein))
println("Residue to residue distance: ", residue_residue_distance(residues[1], residues[10]))

## Closest atoms
println("Closest atoms between protein and ligand: ", closest(protein, ligand))
println("Closest atoms between first two residues: ", closest(residues[1], residues[2]))
println(distance(residues[1][3], residues[2][1]))

## Maxi/min coordinates
maxmin(atoms, "residue > 1")
#=
It is computed component-wise over all selected atoms:

xmax = [max(xᵢ), max(yᵢ), max(zᵢ)]
xmin = [min(xᵢ), min(yᵢ), min(zᵢ)]
xlength = xmax - xmin
So xmax is the corner of the axis-aligned bounding box, and each component can come from a different atom.
Same for xmin.
=#

read_unitcell(crn_example)

#=
PDBTools.align
PDBTools.align!
PDBTools.rmsd
PDBTools.alignment_movements
PDBTools.apply_alignment_transformation!
=#

