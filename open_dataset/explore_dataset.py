import numpy as np

data = np.load('sn2_reactions.npz')
z = data['Z']
n = data['N']
e = data['E']

print(f"Total entries: {len(n)}")
print("Distribution of number of atoms:")
counts = np.unique(n, return_counts=True)
for num, count in zip(*counts):
    print(f"  {num} atoms: {count} molecules")

z_6 = z[n == 6]
# Sort each row to get combinations of atoms
z_6_sorted = np.sort(z_6, axis=1)
# Find unique combinations
unique_comps, comp_counts = np.unique(z_6_sorted, axis=0, return_counts=True)

print("\nAtom combinations for N=6 molecules (Atomic numbers [1=H, 6=C, 9=F, 17=Cl, 35=Br, 53=I]):")
for comp, count in zip(unique_comps, comp_counts):
    comp_str = "-".join([str(x) for x in comp if x > 0])
    print(f"  {comp_str}: {count} molecules")
