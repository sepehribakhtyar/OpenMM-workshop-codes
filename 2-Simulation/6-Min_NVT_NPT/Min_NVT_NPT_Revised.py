from openmm.app import *
from openmm import *
from openmm.unit import *
from sys import stdout

pdb = PDBFile("1AKI.pdb")
forcefield = ForceField("amber14-all.xml", "amber14/tip3pfb.xml")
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

with open("solvated.pdb", "w") as f:
    PDBFile.writeFile(modeller.topology, modeller.positions, f)

system = forcefield.createSystem(modeller.topology,
                                 nonbondedMethod=PME,
                                 nonbondedCutoff=1.0*nanometer,
                                 constraints=HBonds)
integrator = LangevinMiddleIntegrator(300*kelvin, 1/picosecond, 0.002*picoseconds)
simulation = Simulation(modeller.topology, system, integrator)
simulation.context.setPositions(modeller.positions)
simulation.minimizeEnergy(maxIterations=1000)
state = simulation.context.getState(getPositions=True)
with open("minimized.pdb", "w") as f:
    PDBFile.writeFile(modeller.topology, state.getPositions(), f)

simulation.context.setPositions(state.getPositions())
simulation.context.setVelocitiesToTemperature(300*kelvin)

simulation.reporters.append(DCDReporter("nvt.dcd", 100))
simulation.reporters.append(StateDataReporter(stdout, 100, step=True,
    potentialEnergy=True, temperature=True))
simulation.reporters.append(StateDataReporter("nvt_log.txt", 100, step=True,
    potentialEnergy=True, temperature=True))

simulation.step(2000)
nvt_state = simulation.context.getState(getPositions=True)
with open("nvt_last.pdb", "w") as f:
    PDBFile.writeFile(modeller.topology, nvt_state.getPositions(), f)

system.addForce(MonteCarloBarostat(1.01325*bar, 300*kelvin, 25))
simulation.context.reinitialize(preserveState=False)
simulation.context.setPositions(nvt_state.getPositions())
simulation.context.setVelocitiesToTemperature(300*kelvin)

simulation.reporters.clear()
nsteps_npt = int(3*nanoseconds/(0.002*picoseconds))
interval_npt = nsteps_npt // 50
simulation.reporters.append(DCDReporter("npt.dcd", interval_npt))
simulation.reporters.append(StateDataReporter(stdout, interval_npt, step=True,
    potentialEnergy=True, temperature=True, volume=True))
simulation.reporters.append(StateDataReporter("npt_log.txt", interval_npt, step=True,
    potentialEnergy=True, temperature=True, volume=True))
simulation.step(nsteps_npt)

