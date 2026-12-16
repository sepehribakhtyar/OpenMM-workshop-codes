from openmm.app import *
from openmm import *
from openmm.unit import *
from sys import stdout
import os

pdb = PDBFile("solvated_structure.pdb")
forcefield = ForceField('amber14-all.xml', 'amber14/tip3pfb.xml')

system = forcefield.createSystem(pdb.topology,
                                 nonbondedMethod=PME,
                                 nonbondedCutoff=1.0*nanometer,
                                 constraints=HBonds)
system.addForce(MonteCarloBarostat(1*bar, 300*kelvin))
integrator = LangevinMiddleIntegrator(300*kelvin, 1/picosecond, 0.002*picoseconds)
simulation = Simulation(pdb.topology, system, integrator)

with open("checkpoint.chk", "rb") as f:
    simulation.context.loadCheckpoint(f.read())

simulation.reporters.append(DCDReporter('trajectory.dcd', 30000))
simulation.reporters.append(StateDataReporter(stdout, 1000, step=True,
                                              potentialEnergy=True, temperature=True, volume=True))
simulation.reporters.append(StateDataReporter("md_log.txt", 1000, step=True,
                                              potentialEnergy=True, temperature=True, volume=True))
simulation.reporters.append(CheckpointReporter("checkpoint.chk", 30000))

nsteps = 1500000
simulation.step(nsteps)

