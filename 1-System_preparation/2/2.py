from pdbfixer import PDBFixer
from openmm.app import PDBFile, ForceField, Modeller
from openmm import unit

pdb_path = "brevicanin.pdb"
prepared_pdb_path = "brevicanin_solvated.pdb"

forcefield_files = [
    "amber14-all.xml",
    "amber14/tip3p.xml"
]

fixer = PDBFixer(filename=pdb_path)
fixer.findMissingResidues()
fixer.findMissingAtoms()
fixer.addMissingAtoms()
fixer.addMissingHydrogens(pH=7.4)
fixer.topology.createDisulfideBonds(fixer.positions)
ff = ForceField(*forcefield_files)
modeller = Modeller(fixer.topology, fixer.positions)

modeller.addSolvent(
    ff,
    model="tip3p",
    padding=1.0 * unit.nanometer,
    ionicStrength=0.15 * unit.molar,
    neutralize=True
)

with open(prepared_pdb_path, "w") as f:
    PDBFile.writeFile(modeller.topology, modeller.positions, f)

print(f"Prepared solvated PDB written to {prepared_pdb_path}")
