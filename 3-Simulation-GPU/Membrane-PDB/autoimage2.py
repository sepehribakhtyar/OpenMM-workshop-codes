import mdtraj as md

traj = md.load("npt_equilibration.dcd", top="minimized.pdb")

traj.image_molecules(inplace=True)

traj.save("npt_equilibration_autoimaged.dcd")

print("Done")
