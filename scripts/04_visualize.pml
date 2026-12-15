# 04_visualize.pml
# PyMOL script to visualize receptor, cofactors, and docked poses.

# Load receptor and crystal ligand
load data/receptor.pdbqt, receptor
load data/ligand.pdb, crystal_ligand

# Load docked poses (first pose is the best)
load results/docked_poses.pdbqt, docked, state=1

# Remove hydrogens for clarity
remove hydro

# Color scheme
color gray80, receptor
color cyan, crystal_ligand
color yellow, docked

# Show receptor as cartoon, ligand as sticks
hide everything
show cartoon, receptor
show sticks, crystal_ligand
show sticks, docked

# Style
set cartoon_transparency, 0.7
set stick_radius, 0.15
set bg_rgb, [1, 1, 1]
set ray_opaque_background, 1
set antialias, 2

# Zoom on binding site
select binding_site, byres (receptor within 6 of crystal_ligand)
zoom binding_site, 5

# Overall view
orient receptor
zoom receptor, 3
ray 1200, 900
png figures/overall_pose.png, dpi=300

# Binding site close-up
orient binding_site
zoom binding_site, 4
ray 1200, 900
png figures/binding_site.png, dpi=300

quit
