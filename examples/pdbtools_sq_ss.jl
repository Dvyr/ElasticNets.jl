using ElasticNets, PDBTools
using CairoMakie
using OpenBabel

## Auxilary functions
## A simple example of reading a PDB/mmCIF structure file using PDBTools
atoms = read_pdb(joinpath(@__DIR__, "..", "data", "1CRN.cif"))

## Select C\alpha atoms
ca_atoms = select(atoms, "name CA")


## Sequence utils
seq = getseq(atoms)
println("Sequence: ", seq)

seq_2 = getseq(atoms, code=2)
println("Sequence for chain 2: ", seq_2)

## Non-standard residues
new_atoms = deepcopy(atoms)
for atom in new_atoms
    if resname(atom) == "THR"
        atom.resname = "UNK"
    end
end

new_seq = getseq(new_atoms, "protein or resname UNK"; code=2)
println("Sequence for chain 2 with non-standard residues: ", new_seq)

start_sq = getseq(atoms, "residue < 10")
println("Sequence for residues with number less than 10: ", start_sq)

#= define residue ticks
residue_ticks(
    atoms (or) residues (or) residue iterator; 
    first=nothing, last=nothing, stride=1, oneletter=true, serial=false,
) =#

## Example of using residue_ticks
residues = collect(eachresidue(atoms))
fig = Figure(size = (600, 350))
ax = Axis(fig[1, 1];
    xlabel = "Residue",
    ylabel = "b-factor",
    xticks = residue_ticks(atoms; stride=10), # here we define the x-tick labels
    xticklabelrotation = π / 3,
)
lines!(ax, resnum.(residues), [sum(beta, r) / length(r) for r in residues]) # average b-factor per residue
fig


## Add hydrogens with openbabel
atoms_h = add_hydrogens!(atoms)

## secondary structure
ss = secondary_structure(atoms)
println("Secondary structure: ", ss_composition(ss))

# using STRIDE
ss_stride = secondary_structure(atoms; method=:stride)
println("Secondary structure (STRIDE): ", ss_composition(ss_stride))

