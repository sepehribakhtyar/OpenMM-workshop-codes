import mdtraj as md

traj = md.load("heating.dcd", top="minimized.pdb")

traj.image_molecules(inplace=True)

traj.save("heating_autoimaged.dcd")

print("Done")
