from openff.toolkit.topology import Molecule
from openmmforcefields.generators import GAFFTemplateGenerator
from openmm.app import ForceField, Modeller, PDBFile, Simulation
from openmm import LangevinIntegrator, Platform, unit


ligand = Molecule.from_file("7K9U_LIG.sdf", file_format="sdf")
ligand.assign_partial_charges(partial_charge_method="am1bcc")
gaff = GAFFTemplateGenerator(molecules=[ligand])

forcefield = ForceField(
    "amber14/protein.ff14SB.xml",
    "amber14/tip3p.xml"
)
forcefield.registerTemplateGenerator(gaff.generator)

ligand.to_file("ligand.pdb", file_format="pdb")
pdb = PDBFile("ligand.pdb")

modeller = Modeller(pdb.topology, pdb.positions)

modeller.addSolvent(forcefield, model="tip3p", padding=1.0*unit.nanometer)

system = forcefield.createSystem(modeller.topology)

integrator = LangevinIntegrator(
    300*unit.kelvin,
    1.0/unit.picosecond,
    0.002*unit.picoseconds
)
platform = Platform.getPlatformByName("CPU")
simulation = Simulation(modeller.topology, system, integrator, platform)
simulation.context.setPositions(modeller.positions)

print("Running energy minimization...")
simulation.minimizeEnergy()

positions = simulation.context.getState(getPositions=True).getPositions()
with open("minimized.pdb", "w") as f:
    PDBFile.writeFile(modeller.topology, positions, f)

print("System minimized. Output written to minimized.pdb")

