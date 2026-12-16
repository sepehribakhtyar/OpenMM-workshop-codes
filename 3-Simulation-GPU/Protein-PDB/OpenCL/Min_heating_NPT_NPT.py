from pdbfixer import PDBFixer
from openmm.app import *
from openmm import *
from openmm.unit import *
import sys
import math

input_pdb = "1PGA.pdb"
forcefields = ['amber14-all.xml', 'amber14/tip3pfb.xml']

timestep = 2.0 * femtosecond
friction = 1.0 / picosecond
pressure = 1.01325 * bar
temp_start = 100.0 * kelvin
temp_end = 310.15 * kelvin

heating_time = 500 * picosecond
npt_relax_time = 500 * picosecond
npt_production_time = 500 * nanosecond

heating_steps = int(heating_time / timestep)
npt_relax_steps = int(npt_relax_time / timestep)
npt_prod_steps = int(npt_production_time / timestep)

heating_frames = 5
npt_relax_frames = 5
npt_prod_frames = 500

def report_interval_for(total_steps, frames):
    if frames <= 1:
        return max(1, total_steps)
    interval = total_steps // (frames - 1)
    return max(1, int(interval))

heating_report_interval = report_interval_for(heating_steps, heating_frames)
npt_relax_report_interval = report_interval_for(npt_relax_steps, npt_relax_frames)
npt_prod_report_interval = report_interval_for(npt_prod_steps, npt_prod_frames)

minimization_steps = 2000

fixer = PDBFixer(filename=input_pdb)
fixer.findMissingResidues()
fixer.findMissingAtoms()
fixer.addMissingAtoms()
forcefield = ForceField(*forcefields)
modeller = Modeller(fixer.topology, fixer.positions)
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
solvated_pdb_file = f"solvated_system.pdb"
with open(solvated_pdb_file, "w") as f:
    PDBFile.writeFile(modeller.topology, modeller.positions, f)


system = forcefield.createSystem(modeller.topology,
                                 nonbondedMethod=PME,
                                 nonbondedCutoff=1.0*nanometer,
                                 constraints=HBonds)

integrator = LangevinIntegrator(temp_start, friction, timestep)

platform = Platform.getPlatform('OpenCL')  # OpenCL, CUDA, CPU,
properties = {'DeviceIndex': '0', 'Precision': 'mixed'} # “single”, “mixed”, and “double”
simulation = Simulation(modeller.topology, system, integrator, platform, properties)

simulation.context.setPositions(modeller.positions)
simulation.minimizeEnergy(maxIterations=minimization_steps)
state_min = simulation.context.getState(getPositions=True)
positions = state_min.getPositions()
with open('minimized.pdb', 'w') as f:
    PDBFile.writeFile(modeller.topology, positions, f)

restraint_force= CustomExternalForce('k * periodicdistance(x, y, z, x0, y0, z0)^2')
restraint_force.addGlobalParameter('k', 800.0*kilojoules_per_mole/nanometer)
restraint_force.addPerParticleParameter('x0')
restraint_force.addPerParticleParameter('y0')
restraint_force.addPerParticleParameter('z0')

for atom in modeller.topology.atoms():
    if atom.residue.name not in ['HOH', 'WAT', 'NA', 'CL']:
        idx = atom.index
        pos = positions[idx]
        x0, y0, z0 = pos.value_in_unit(nanometer)
        restraint_force.addParticle(idx, [x0, y0, z0])

restraint_index = system.addForce(restraint_force)
simulation.context.reinitialize(preserveState=True)
integrator.setTemperature(temp_start)
simulation.reporters.clear()
simulation.reporters.append(StateDataReporter(sys.stdout, heating_report_interval,
    step=True, time=True, potentialEnergy=True, temperature=True))
simulation.reporters.append(DCDReporter('heating.dcd', heating_report_interval))

n_intervals = heating_frames
steps_per_interval = heating_steps // n_intervals
for i in range(n_intervals):
    temp = temp_start + (temp_end - temp_start) * (i / (max(1, n_intervals - 1)))
    integrator.setTemperature(temp)
    simulation.step(steps_per_interval)

state = simulation.context.getState(getPositions=True)
with open('heating_last_frame.pdb', 'w') as f:
    PDBFile.writeFile(modeller.topology, state.getPositions(), f)

system.addForce(MonteCarloBarostat(pressure, temp_end))
simulation.context.reinitialize(preserveState=True)
integrator.setTemperature(temp_end)

simulation.reporters.clear()
simulation.reporters.append(StateDataReporter(sys.stdout, npt_relax_report_interval,
    step=True, time=True, potentialEnergy=True, temperature=True, volume=True))
simulation.reporters.append(DCDReporter('npt_relaxation.dcd', npt_relax_report_interval))

simulation.step(npt_relax_steps)

state = simulation.context.getState(getPositions=True)
with open('npt_relaxation_last_frame.pdb', 'w') as f:
    PDBFile.writeFile(modeller.topology, state.getPositions(), f)

system.removeForce(restraint_index)
simulation.context.reinitialize(preserveState=True)
simulation.context.setVelocitiesToTemperature(temp_end)

simulation.reporters.clear()
simulation.reporters.append(StateDataReporter(sys.stdout, npt_prod_report_interval,
    step=True, time=True, potentialEnergy=True, temperature=True, volume=True))
simulation.reporters.append(DCDReporter('production.dcd', npt_prod_report_interval))

simulation.step(npt_prod_steps)

state = simulation.context.getState(getPositions=True, getVelocities=True)
with open('final_state.xml', 'w') as f:
    f.write(XmlSerializer.serialize(state))
with open('final_positions.pdb', 'w') as f:
    PDBFile.writeFile(modeller.topology, state.getPositions(), f)

