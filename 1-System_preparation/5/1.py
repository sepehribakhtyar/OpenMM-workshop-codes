from openff.toolkit.topology import Molecule
from openmmforcefields.generators import GAFFTemplateGenerator
from openmm.app import (
    ForceField, Modeller, Simulation, DCDReporter, PDBReporter,
    StateDataReporter, PDBFile, HBonds, PME
)
from openmm import LangevinIntegrator, Platform, MonteCarloBarostat
from openmm.unit import *
from pdbfixer import PDBFixer

fixer = PDBFixer(filename="7K9U.pdb")
fixer.findMissingResidues()
fixer.findMissingAtoms()
fixer.addMissingAtoms()
fixer.addMissingHydrogens(pH=7.4)

with open("7K9U_fixed.pdb", "w") as f:
    PDBFile.writeFile(fixer.topology, fixer.positions, f)

ligand_smiles = "c1(c(C(=O)N2Cc3c(cccn3)C2)c(cc(c1)O)Nc1cc(c2ccccc2)nn1C)O"
ligand = Molecule.from_smiles(ligand_smiles)

gaff = GAFFTemplateGenerator(molecules=ligand, forcefield='gaff-2.11')

forcefield = ForceField(
    "amber/protein.ff14SB.xml",
    "amber/tip3p_standard.xml"
)
forcefield.registerTemplateGenerator(gaff.generator)

modeller = Modeller(fixer.topology, fixer.positions)

modeller.addSolvent(
    forcefield,
    model="tip3p",
    padding=1.0*nanometer,
    ionicStrength=0.15*molar
)
with open("7K9U_solvated.pdb","w") as f:
    PDBFile.writeFile(modeller.topology, modeller.positions, f)
