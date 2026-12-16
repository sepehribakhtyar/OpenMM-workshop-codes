from pdbfixer import PDBFixer
from openmm.app import *
from openmm import *
from openmm.unit import *
import sys

input_pdb = "5u09_opm.pdb"

forcefield = ForceField('amber19/protein.ff19SB.xml', 'amber19/lipid21.xml', 'amber14/tip3pfb.xml')

timestep = 2.0 * femtosecond
friction = 1.0 / picosecond
pressure = 1.01325 * bar

temp_start = 100.0 * kelvin
temp_end = 310.15 * kelvin

heating_time = 1 * nanosecond
npt_relax_time = 1 * nanosecond
npt_production_time = 100 * nanosecond

heating_steps = int(heating_time / timestep)
npt_relax_steps = int(npt_relax_time / timestep)
npt_prod_steps = int(npt_production_time / timestep)

minimization_steps = 20000

heating_frames = 5
npt_relax_frames = 10
npt_prod_frames = 100

def report_interval_for(total_steps, frames):
    if frames <= 1:
        return max(1, total_steps)
    interval = total_steps // (frames - 1)
    return max(1, int(interval))

heating_report_interval = report_interval_for(heating_steps, heating_frames)
npt_relax_report_interval = report_interval_for(npt_relax_steps, npt_relax_frames)
npt_prod_report_interval = report_interval_for(npt_prod_steps, npt_prod_frames)

fixer = PDBFixer(filename=input_pdb)

fixer.findMissingResidues()
fixer.findMissingAtoms()
fixer.addMissingAtoms()
fixer.addMissingHydrogens(pH=7.4)

modeller = Modeller(fixer.topology, fixer.positions)

modeller.addMembrane(forcefield, lipidType='POPC', membraneCenterZ=0.0 * nanometer, minimumPadding=1.0 * nanometer, positiveIon='Na+', negativeIon='Cl-', ionicStrength=0.15 * molar, neutralize=True)

modeller.topology.createDisulfideBonds(modeller.positions)

with open("system_built.pdb", "w") as f:
    PDBFile.writeFile(modeller.topology, modeller.positions, f, keepIds=True)

system = forcefield.createSystem(modeller.topology, nonbondedMethod=PME, nonbondedCutoff=1.0 * nanometer, constraints=HBonds)

integrator = LangevinMiddleIntegrator(temp_start, friction, timestep)

platform = Platform.getPlatformByName('OpenCL')

properties = {'DeviceIndex': '0', 'Precision': 'mixed'}

simulation = Simulation(modeller.topology, system, integrator, platform, properties)

simulation.context.setPositions(modeller.positions)

simulation.minimizeEnergy(maxIterations=minimization_steps)

state = simulation.context.getState(getPositions=True)

with open("minimized.pdb", "w") as f:
    PDBFile.writeFile(modeller.topology, state.getPositions(), f)

restraint = CustomExternalForce('k*periodicdistance(x,y,z,x0,y0,z0)^2')

restraint.addGlobalParameter('k', 1000.0 * kilojoules_per_mole / nanometer**2)

restraint.addPerParticleParameter('x0')
restraint.addPerParticleParameter('y0')
restraint.addPerParticleParameter('z0')

positions = state.getPositions()

for atom in modeller.topology.atoms():

    res_name = atom.residue.name
    is_water_and_ion = res_name in ['HOH', 'NA', 'CL']
    if (not is_water_and_ion) and atom.element.symbol != 'H':

        pos = positions[atom.index]

        restraint.addParticle(atom.index, [pos.x, pos.y, pos.z])

restraint_index = system.addForce(restraint)

simulation.context.reinitialize(preserveState=True)

integrator.setTemperature(temp_start)

simulation.context.setVelocitiesToTemperature(temp_start)

simulation.reporters.clear()

simulation.reporters.append(StateDataReporter(sys.stdout, heating_report_interval, step=True, time=True, temperature=True, potentialEnergy=True, density=True, volume=True))

simulation.reporters.append(DCDReporter("heating.dcd", heating_report_interval))

n_intervals = heating_frames

steps_per_interval = heating_steps // n_intervals

for i in range(n_intervals):

    temp = temp_start + ((temp_end - temp_start) * i / (max(1, n_intervals - 1)))

    integrator.setTemperature(temp)

    simulation.step(steps_per_interval)

state = simulation.context.getState(getPositions=True)

with open("heating_last_frame.pdb", "w") as f:
    PDBFile.writeFile(modeller.topology, state.getPositions(), f)

barostat = MonteCarloMembraneBarostat(pressure, 0.0 * bar * nanometer, temp_end, MonteCarloMembraneBarostat.XYIsotropic, MonteCarloMembraneBarostat.ZFree, 25)

system.addForce(barostat)

simulation.context.reinitialize(preserveState=True)

integrator.setTemperature(temp_end)

simulation.reporters.clear()

simulation.reporters.append(StateDataReporter(sys.stdout, npt_relax_report_interval, step=True, time=True, temperature=True, potentialEnergy=True, density=True, volume=True))

simulation.reporters.append(DCDReporter("npt_equilibration.dcd", npt_relax_report_interval))

simulation.step(npt_relax_steps)

state = simulation.context.getState(getPositions=True)

with open("npt_equilibration_last_frame.pdb", "w") as f:
    PDBFile.writeFile(modeller.topology, state.getPositions(), f)

system.removeForce(restraint_index)

simulation.context.reinitialize(preserveState=True)

simulation.context.setVelocitiesToTemperature(temp_end)

simulation.reporters.clear()

simulation.reporters.append(StateDataReporter(sys.stdout, npt_prod_report_interval, step=True, time=True, temperature=True, potentialEnergy=True, density=True, volume=True, speed=True))

simulation.reporters.append(DCDReporter("production.dcd", npt_prod_report_interval))

simulation.step(npt_prod_steps)

state = simulation.context.getState(getPositions=True, getVelocities=True)

with open("final_state.xml", "w") as f:
    f.write(XmlSerializer.serialize(state))

with open("final_positions.pdb", "w") as f:
    PDBFile.writeFile(modeller.topology, state.getPositions(), f)

print("Simulation complete.")
