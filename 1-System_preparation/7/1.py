from pdbfixer import PDBFixer
from openmm.app import *
from openmm import *
from openmm.unit import *

input_pdb = "Protein.pdb"
fixer = PDBFixer(filename=input_pdb)
fixer.findMissingResidues()
fixer.findMissingAtoms()
fixer.addMissingAtoms()
fixer.addMissingHydrogens(pH=7.4)

PDBFile.writeFile(fixer.topology, fixer.positions, open("fixed_protein.pdb", "w"))
pdb = PDBFile("fixed_protein.pdb")

forcefield = ForceField(
    "charmm36_2024.xml",
    "charmm36_2024/water.xml"
)

system = forcefield.createSystem(
    pdb.topology,
    nonbondedMethod=NoCutoff,
    constraints=HBonds
)

integrator = LangevinIntegrator(
    300*kelvin,
    1/picosecond,
    0.002*picoseconds
)

platform = Platform.getPlatformByName("CPU")

simulation = Simulation(pdb.topology, system, integrator, platform)
simulation.context.setPositions(pdb.positions)

print("Minimizing energy in gas phase...")
simulation.minimizeEnergy(maxIterations=200)

state = simulation.context.getState(getPositions=True)
positions = state.getPositions()

with open("minimized.pdb", "w") as f:
    PDBFile.writeFile(simulation.topology, positions, f)

print("Output was written to minimized.pdb")

