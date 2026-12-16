import mdtraj as md

traj = md.load("production.dcd", top="minimized.pdb")

traj.image_molecules(inplace=True)

traj.save("production_autoimaged.dcd")

print("Done")
