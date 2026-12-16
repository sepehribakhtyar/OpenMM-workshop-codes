from pdbfixer import PDBFixer
from openmm.app import PDBFile, ForceField, Modeller
from openmm import unit

pdb_path = "brevicanin.pdb"
prepared_pdb_path = "brevicanin_solvated.pdb"
forcefield_files = ["amber14-all.xml", "amber14/tip3p.xml"]

disulfide_pairs = [
    ("A", 56, "A", 136),
    ("A", 178, "A", 249),
    ("A", 202, "A", 223),
    ("A", 276, "A", 351),
    ("A", 300, "A", 321),
    ("A", 626, "A", 637),
    ("A", 631, "A", 646),
    ("A", 648, "A", 657),
    ("A", 692, "A", 784),
    ("A", 760, "A", 776),
    ("A", 791, "A", 834),
    ("A", 820, "A", 847),
]

fixer = PDBFixer(filename=pdb_path)
fixer.findMissingResidues()
fixer.findMissingAtoms()
fixer.addMissingAtoms()
fixer.addMissingHydrogens(pH=7.4)


topology = fixer.topology
residue_map = {(chain.id, res.id): res for chain in topology.chains() for res in chain.residues()}

for (chain1, res1, chain2, res2) in disulfide_pairs:
    try:
        resA = residue_map[(chain1, str(res1))]
        resB = residue_map[(chain2, str(res2))]
    except KeyError:
        print(f"Residue {res1} or {res2} not found in chain {chain1}")
        continue

    atomA = next((atom for atom in resA.atoms() if atom.name == "SG"), None)
    atomB = next((atom for atom in resB.atoms() if atom.name == "SG"), None)
    if atomA and atomB:
        topology.addBond(atomA, atomB)
        print(f"Added disulfide bond between {chain1}{res1} and {chain2}{res2}")
    else:
        print(f"Could not find SG atom for {chain1}{res1} or {chain2}{res2}")


ff = ForceField(*forcefield_files)
modeller = Modeller(fixer.topology, fixer.positions)

modeller.addSolvent(ff,
                    model="tip3p",
                    padding=1.0*unit.nanometer,
                    ionicStrength=0.15*unit.molar,
                    neutralize=True)

with open(prepared_pdb_path, "w") as f:
    PDBFile.writeFile(modeller.topology, modeller.positions, f)

print(f"Prepared solvated PDB written to {prepared_pdb_path}")
