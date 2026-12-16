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
with open("solvated.pdb", "w") as f:
    PDBFile.writeFile(modeller.topology, modeller.positions, f)

system = forcefield.createSystem(modeller.topology,
                                 nonbondedMethod=PME,
                                 nonbondedCutoff=1.0*nanometer,
                                 constraints=HBonds)

integrator = LangevinMiddleIntegrator(100*kelvin, 1/picosecond, 0.002*picoseconds)
simulation = Simulation(modeller.topology, system, integrator)
simulation.context.setPositions(modeller.positions)

simulation.minimizeEnergy(maxIterations=1000)
minimized_positions = simulation.context.getState(getPositions=True).getPositions()
with open("minimized.pdb", "w") as f:
    PDBFile.writeFile(simulation.topology, minimized_positions, f)

simulation.reporters.append(DCDReporter('heating.dcd', 30000))
simulation.reporters.append(PDBReporter('heating_last.pdb', 3000000))
simulation.reporters.append(StateDataReporter(stdout, 10000, step=True,
                                              potentialEnergy=True, temperature=True))
simulation.reporters.append(StateDataReporter("heating_log.txt", 10000, step=True,
                                              potentialEnergy=True, temperature=True))
nsteps = 3000000
temp_initial = 100.0
temp_final = 310.15

for step in range(nsteps):
    T = temp_initial + (temp_final - temp_initial) * (step / nsteps)
    integrator.setTemperature(T * kelvin)
    simulation.step(1)

