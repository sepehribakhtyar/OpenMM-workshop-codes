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

with open('solvated_structure.pdb', 'w') as f:
    PDBFile.writeFile(modeller.topology, modeller.positions, f)

system = forcefield.createSystem(
    modeller.topology,
    nonbondedMethod=PME,
    nonbondedCutoff=1.0*nanometer,
    constraints=HBonds
)
integrator = LangevinMiddleIntegrator(300*kelvin, 1/picosecond, 0.002*picoseconds)
simulation = Simulation(modeller.topology, system, integrator)
simulation.context.setPositions(modeller.positions)

simulation.minimizeEnergy(maxIterations=1000)

state = simulation.context.getState(getPositions=True)
with open('minimized_structure.pdb', 'w') as f:
    PDBFile.writeFile(simulation.topology, state.getPositions(), f)

restraint= CustomExternalForce('k * periodicdistance(x, y, z, x0, y0, z0)^2')
restraint.addGlobalParameter('k', 800.0*kilojoules_per_mole/nanometer)
restraint.addPerParticleParameter('x0')
restraint.addPerParticleParameter('y0')
restraint.addPerParticleParameter('z0')

protein_residues = {
    'ALA','ARG','ASN','ASP','CYS','GLN','GLU','GLY','HIS',
    'ILE','LEU','LYS','MET','PHE','PRO','SER','THR','TRP',
    'TYR','VAL'
}

min_positions = state.getPositions()
for atom, pos in zip(modeller.topology.atoms(), min_positions):
    if atom.residue.name in protein_residues:
        restraint.addParticle(atom.index, [pos.x, pos.y, pos.z])

system.addForce(restraint)
system.addForce(MonteCarloBarostat(1*bar, 300*kelvin))
simulation.context.reinitialize(preserveState=True)
simulation.reporters.append(DCDReporter('trajectory.dcd', 30000))
simulation.reporters.append(StateDataReporter(stdout, 1000, step=True,
                                              potentialEnergy=True, temperature=True, volume=True))
simulation.reporters.append(StateDataReporter("md_log.txt", 1000, step=True,
                                              potentialEnergy=True, temperature=True, volume=True))

nsteps = 1500000
simulation.step(nsteps)
