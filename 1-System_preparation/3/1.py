from pdbfixer import PDBFixer
from openmm.app import *
from openmm import *
from openmm.unit import *

fixer = PDBFixer(filename='5U09.pdb')
fixer.findMissingResidues()
fixer.findMissingAtoms()
fixer.addMissingAtoms()
fixer.addMissingHydrogens(pH=7.0)

topology = fixer.topology
positions = fixer.positions

ff = ForceField(
    "amber14-all.xml",
    "amber14/tip3pfb.xml")

modeller = Modeller(topology, positions)

modeller.addMembrane(
    ff,
    lipidType='POPC',
    membraneCenterZ=0.0 * nanometer,
    minimumPadding=1.0 * nanometer,
    positiveIon='Na+',
    negativeIon='Cl-',
    ionicStrength=0.15 * molar,
    neutralize=True
)

with open("system_built.pdb", "w") as f:
    PDBFile.writeFile(modeller.topology, modeller.positions, f, keepIds=True)

