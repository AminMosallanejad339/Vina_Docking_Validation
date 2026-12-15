# Vina Docking Validation - Project Report

## 1. Objective

Validate a reproducible molecular docking pipeline by re-docking the native
ligand of PDB 1S63 into its crystallographic binding site and measuring the
RMSD between the predicted pose and the crystal pose.

## 2. System

| Attribute | Value |
|-----------|-------|
| PDB ID | 1S63 |
| Protein | Farnesyltransferase (FTase) |
| Native ligand | 778 (L-778,123) |
| Cofactors retained | FPP, ZN |
| Crystal ligand heavy atoms | 29 |

## 3. Methods

### 3.1 Preparation (01_prepare.py)

- Downloaded 1S63 from RCSB
- Removed water molecules and the native ligand 778
- Retained cofactors FPP and ZN (critical for binding site geometry)
- Converted receptor to PDBQT with Meeko
- Converted ligand PDB to SDF with OpenBabel (added hydrogens)
- Converted ligand SDF to PDBQT with Meeko
- Computed docking box center from crystal ligand coordinates:
  (17.702, 133.730, -1.461)

### 3.2 Docking (02_dock.py)

- Engine: AutoDock Vina 1.2.5
- Box size: 20 x 20 x 20 Angstrom
- Exhaustiveness: 32
- Number of poses: 20
- Random seed: 42

### 3.3 Analysis (03_analyze.py)

- RMSD computed with Hungarian distance-based atom assignment followed by
  Kabsch superposition
- Status thresholds:
  - Excellent: RMSD < 1.5 Angstrom
  - Acceptable: 1.5 <= RMSD < 2.0 Angstrom
  - Poor: RMSD >= 2.0 Angstrom


The RMSD is defined as:

$
\text{RMSD} = \sqrt{\frac{1}{N} \sum_{i=1}^{N} \left\| \mathbf{r}_i^{\text{docked}} - \mathbf{r}_i^{\text{crystal}} \right\|^2}
$
## 4. Results

### 4.1 Top poses

| Pose | Binding Energy (kcal/mol) | RMSD (Angstrom) | Status |
|------|---------------------------|-----------------|--------|
| 1 | -9.442 | 0.194 | Excellent |
| 2 | -8.446 | 1.055 | Excellent |
| 4 | -8.249 | 1.885 | Acceptable |
| 10 | -7.851 | 1.817 | Acceptable |

### 4.2 Key finding

Pose 1 has both the strongest predicted binding energy (-9.442 kcal/mol) and the lowest reported RMSD (0.194 Angstrom). This agreement is encouraging but preliminary, because the RMSD was computed with Hungarian distance-based atom assignment followed by Kabsch superposition, which does not enforce chemical connectivity. A symmetry-aware RMSD method should be used to confirm pose recovery.

## 5. Discussion

### 5.1 Effect of cofactor retention

An initial attempt that removed all heteroatoms (including FPP and ZN)
produced RMSD values above 3.4 Angstrom for all 20 poses, indicating
complete failure to reproduce the crystal pose. Retaining FPP and ZN in the receptor reduced the Pose 1 RMSD to 0.194 Angstrom. This experiment shows that removing these cofactors in this specific protocol degraded redocking performance; it does not by itself prove that cofactors are universally essential.

### 5.2 RMSD matching method

An initial sequential atom-by-atom RMSD calculation gave ~3.6 Angstrom
because the atom order in the PDBQT file differs from the crystal PDB.
Using Hungarian distance-based atom assignment followed by Kabsch superposition
produced a correct RMSD of 0.194 Angstrom for Pose 1.

However, this method has an important limitation. The Hungarian algorithm
matches atoms based solely on element type and spatial distance without
enforcing chemical connectivity. For ligands containing symmetric groups
(e.g., benzene rings, methyl groups), this can produce chemically invalid
atom correspondences and artificially lower RMSD values. Symmetry-corrected
RMSD methods that respect molecular topology (e.g., DockRMSD, spyRMSD)
may yield different values. The RMSD = 0.194 Angstrom for Pose 1 should
therefore be interpreted with this caveat.

## 6. Limitations

- Molecular docking is an approximate method; results are hypotheses,
  not experimental evidence
- Vina treats the receptor as rigid
- Validation on a single complex does not guarantee generalizability
- Energy scores are estimates, not measured binding affinities
- RMSD matching limitation: Hungarian matching does not enforce chemical
  connectivity; symmetry-corrected RMSD tools (DockRMSD, spyRMSD) may
  yield different values for Pose 1.

## 7. Conclusion

Initial docking analysis produced a pose with a reported RMSD of 0.194 Angstrom using Hungarian distance-based atom assignment followed by Kabsch superposition. Because this approach does not enforce chemical connectivity and independently aligns the ligand coordinates, the result should be considered preliminary rather than a definitive validation of pose recovery. The pipeline is ready for further validation with symmetry-aware RMSD methods before being used as a basis for virtual screening.

## 8. Files

| File | Description |
|------|-------------|
| results/docked_poses.pdbqt | 20 predicted poses |
| results/docking_log.txt | Binding energies |
| results/rmsd_summary.txt | RMSD per pose |
| figures/energy_vs_rmsd.png | Energy vs RMSD plot |



