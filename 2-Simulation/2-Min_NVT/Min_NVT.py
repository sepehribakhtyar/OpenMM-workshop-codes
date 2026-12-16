from openmm.app import *
from openmm import *
from openmm.unit import *
from sys import stdout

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

system = forcefield.createSystem(modeller.topology,
                                 nonbondedMethod=PME,
                                 nonbondedCutoff=1.0*nanometer,
                                 constraints=HBonds)
integrator = LangevinMiddleIntegrator(300*kelvin, 1/picosecond, 0.002*picoseconds)
simulation = Simulation(modeller.topology, system, integrator)
simulation.context.setPositions(modeller.positions)

simulation.minimizeEnergy(maxIterations=2000)

min_positions = simulation.context.getState(getPositions=True).getPositions()
with open("minimized_structure.pdb", "w") as f:
    PDBFile.writeFile(simulation.topology, min_positions, f)


nvt_steps = int((3 * nanoseconds) / (0.002 * picoseconds))
n_frames = 50
dcd_interval = nvt_steps // n_frames

simulation.reporters.append(DCDReporter('nvt_trajectory.dcd', dcd_interval))
simulation.reporters.append(StateDataReporter(stdout, 1000, step=True,
                                              potentialEnergy=True, temperature=True, volume=True))
simulation.reporters.append(StateDataReporter("nvt_log.txt", 1000, step=True,
                                              potentialEnergy=True, temperature=True, volume=True))

simulation.step(nvt_steps)

final_positions = simulation.context.getState(getPositions=True).getPositions()
with open("nvt_last_frame.pdb", "w") as f:
    PDBFile.writeFile(simulation.topology, final_positions, f)

