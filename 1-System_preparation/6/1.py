from openmm.app import *
from openmm import *
from openmm.unit import *
from sys import stdout
import numpy as np

pdb = PDBFile("1AKI.pdb")
forcefield = ForceField('amber14-all.xml', 'amber14/tip3pfb.xml')
modeller = Modeller(pdb.topology, pdb.positions)
modeller.deleteWater()
modeller.addHydrogens(forcefield, pH=7.4)
modeller.addSolvent(
    forcefield,
    padding=1.0*nanometer,
    positiveIon='Na+',
    negativeIon='Cl-',
    ionicStrength=0.15*molar,
    neutralize=True
)
modeller.topology.createDisulfideBonds(modeller.positions)
with open("solvated_system.pdb", "w") as f:
    PDBFile.writeFile(modeller.topology, modeller.positions, f)
