# Vina Docking Validation
![Poster](figures/Vina_Docking_Validation_Poster.png).

## Reproducible Molecular Docking Pipeline with AutoDock Vina

[![Python](https://img.shields.io/badge/Python-3.11-blue.svg)](https://www.python.org/)
[![AutoDock Vina](https://img.shields.io/badge/AutoDock%20Vina-1.2.5-green.svg)](https://vina.scripps.edu/)
[![License](https://img.shields.io/badge/License-MIT-yellow.svg)](LICENSE)
[![PDB](https://img.shields.io/badge/PDB-1S63-orange.svg)](https://www.rcsb.org/structure/1S63)

---

## Project Summary

This project implements a reproducible molecular docking pipeline that starts
from protein and ligand structure preparation and concludes with validation of
results through RMSD (Root Mean Square Deviation) against a known crystal
structure.

The primary objective is to demonstrate pipeline reliability: if re-docking a
known ligand into its binding site produces a pose with RMSD below 2 Angstrom,
the pipeline is considered trustworthy.

> Scientific note: Molecular docking results are hypotheses only and cannot be
> used as experimental evidence of binding or biological activity. A more
> negative binding energy score indicates stronger predicted binding, but a low
> score does not imply confirmed ligand activity.

---

## Key Result

Initial docking analysis produced a pose with a reported RMSD of 0.194 Angstrom using Hungarian distance-based atom assignment followed by Kabsch superposition. Because this approach does not enforce chemical connectivity and independently aligns the ligand coordinates, the result should be considered preliminary rather than a definitive validation of pose recovery. Binding energy for this pose is -9.442 kcal/mol.

---

## Project Objectives

1. Implement a complete docking pipeline from PDB to result analysis
2. Validate the method by comparing predicted docking poses with the crystal pose
3. Compute RMSD as a quantitative accuracy metric
4. Visualize results for presentation and documentation
5. Organize code modularly for reuse and extension

---

## Dataset

| Attribute            | Value                                        |
| -------------------- | -------------------------------------------- |
| PDB ID               | 1S63                                         |
| Protein              | Farnesyltransferase (FTase)       |
| Native ligand        | 778 (L-778,123)                              |
| Cofactors retained   | FPP, ZN                                      |
| Structure resolution | 1.90 Angstrom                                |
| Crystal ligand atoms | 29 heavy atoms                               |
| Source               | https://www.rcsb.org/structure/1S63          |

---

## Tools and Dependencies

| Tool           | Version     | Purpose                     |
| -------------- | ----------- | --------------------------- |
| Python         | 3.11        | Primary language            |
| AutoDock Vina  | 1.2.5       | Docking engine              |
| Meeko          | 0.7+        | Ligand to PDBQT conversion  |
| OpenBabel      | 3.x         | Format conversion           |
| RDKit          | latest      | Structure analysis and RMSD |
| PyMOL          | 3.1.0       | Visualization               |
| NumPy / Pandas | latest      | Data analysis               |
| Matplotlib     | latest      | Plotting                    |
| Gemmi          | latest      | PDB parsing                 |

### Environment Setup

    conda env create -f environment.yml
    conda activate docking

Note: Python 3.11 is required. Python 3.13 is not compatible with the
current Meeko/ProDy dependency chain on Linux.

---

## Project Structure

    vina-docking-validation/
    |-- README.md
    |-- LICENSE
    |-- environment.yml
    |-- .gitignore
    |-- data/
    |   |-- 1S63.pdb              (raw PDB download)
    |   |-- receptor.pdb          (protein + cofactors FPP, ZN)
    |   |-- receptor.pdbqt        (receptor for Vina)
    |   |-- ligand.pdb            (crystal ligand 778)
    |   |-- ligand.sdf            (ligand with hydrogens)
    |   |-- ligand.pdbqt          (ligand for Vina)
    |   +-- box_center.txt        (docking box center coordinates)
    |-- scripts/
    |   |-- 01_prepare.py         (download, clean, convert to PDBQT)
    |   |-- 02_dock.py            (run Vina, generate 20 poses)
    |   |-- 03_analyze.py         (RMSD with Hungarian matching + plot)
    |   +-- 04_visualize.pml      (PyMOL visualization)
    |-- results/
    |   |-- docked_poses.pdbqt    (20 predicted poses)
    |   |-- docking_log.txt       (binding energies)
    |   +-- rmsd_summary.txt      (RMSD per pose)
    |-- figures/
    |   |-- energy_vs_rmsd.png    (energy vs RMSD scatter)
    |   |-- overall_pose.png      (overview of the complex)
    |   +-- binding_site.png      (binding site close-up)
    +-- docs/
        +-- report.md             (detailed project report)

---

## Pipeline

    PDB Download (1S63)
        |
        v
    01_prepare.py   -> remove water and ligand 778, keep FPP and ZN,
                       convert to PDBQT, compute box center
        |
        v
    02_dock.py      -> run Vina (exhaustiveness 32, 20 poses, seed 42)
        |
        v
    03_analyze.py   -> RMSD with Hungarian atom matching + Kabsch,
                       energy vs RMSD plot
        |
        v
    04_visualize.pml -> PyMOL render: overall pose + binding site
        |
        v
    Final Results   -> reported RMSD = 0.194 Angstrom (preliminary and method-dependent)

---

## Evaluation Metrics

### RMSD

Primary validation metric:

$$
\text{RMSD} = \sqrt{\frac{1}{N} \sum_{i=1}^{N} \left\| \mathbf{r}_i^{\text{docked}} - \mathbf{r}_i^{\text{crystal}} \right\|^2}
$$

Interpretation:

- RMSD < 1.5 Angstrom: excellent agreement
- 1.5 <= RMSD < 2.0 Angstrom: acceptable agreement
- RMSD >= 2.0 Angstrom: poor agreement, review parameters

### Binding Energy

- Unit: kcal/mol
- More negative values indicate stronger predicted binding

---

## How to Run

    conda activate docking
    python scripts/01_prepare.py
    python scripts/02_dock.py
    python scripts/03_analyze.py
    pymol -cq scripts/04_visualize.pml

### Notes

- `01_prepare.py` keeps cofactors FPP and ZN. Removing them causes
  complete docking failure (RMSD > 3.4 Angstrom for all poses).
- `03_analyze.py` uses Hungarian distance-based atom assignment because atom order
  in PDBQT differs from the crystal PDB. Sequential matching gives
  incorrect RMSD (~3.6 Angstrom for the correct pose).
- `02_dock.py` takes 2-10 minutes depending on CPU.

---

## Results

### Top poses

| Pose | Binding Energy (kcal/mol) | RMSD (Angstrom) | Status     |
| ---- | ------------------------- | --------------- | ---------- |
| 1    | -9.442                    | 0.194           | Excellent  |
| 2    | -8.446                    | 1.055           | Excellent  |
| 4    | -8.249                    | 1.885           | Acceptable |
| 10   | -7.851                    | 1.817           | Acceptable |

### Key finding

Pose 1 has both the strongest predicted binding energy (-9.442 kcal/mol) and
the lowest RMSD to the crystal pose (0.194 Angstrom). This agreement between
scoring function and geometric accuracy indicates that the pipeline is
reliable for this system.

### Figures
![Energy vs RMSD](figures/energy_vs_rmsd.png)

![Overall pose](figures/overall_pose.png)

![Binding site](figures/binding_site.png)

---

## Validation and Limitations

### Strengths

- Known crystal structure as reference
- Quantitative RMSD instead of visual inspection
- Modular and reproducible pipeline
- Complete documentation
- Cofactor-aware receptor preparation

### Limitations

- Molecular docking is an approximate method
- Vina neglects full protein flexibility (rigid receptor)
- Energy score is an estimate, not an experimental measurement
- Results are sensitive to box parameters and exhaustiveness
- Single-complex validation does not guarantee generalizability
- RMSD matching limitation: RMSD values were computed using Hungarian
  optimal atom matching followed by Kabsch superposition. This approach
  resolves atom-ordering differences between PDBQT and crystal PDB files
  but matches atoms based solely on element type and spatial distance
  without enforcing chemical connectivity. For ligands containing
  symmetric groups (e.g., benzene rings, methyl groups), this can produce
  chemically invalid atom correspondences and artificially lower RMSD
  values. Symmetry-corrected RMSD methods that respect molecular topology
  (e.g., DockRMSD, spyRMSD) may yield different values. The RMSD = 0.194
  Angstrom for Pose 1 should therefore be interpreted with this caveat.

---

## Lessons Learned

1. **Cofactor retention is critical**: removing FPP and ZN caused RMSD to
   jump from 0.194 to above 3.4 Angstrom for all poses.
2. **RMSD matching method matters**: sequential atom matching gave ~3.6
   Angstrom because atom order in PDBQT differs from crystal PDB. Hungarian
   distance-based atom assignment gave 0.194 Angstrom, but this value is
   preliminary because the method does not enforce chemical connectivity
   (see Limitations).
3. **Python version compatibility**: Meeko 0.7+ depends on ProDy which does
   not support Python 3.13. Python 3.11 is the stable choice.
4. **Unsupported sugar cofactors**: GLC and FRU are linked fragments that
   Meeko cannot parameterize. They were removed; FPP and ZN were kept.

---

## Future Work

- [ ] Flexible receptor docking
- [ ] Compare with GLIDE and AutoDock4
- [ ] Binding site interaction analysis (H-bond, hydrophobic)
- [ ] Virtual screening for ligand libraries
- [ ] Automated tests with pytest
- [ ] Additional PDB systems for cross-validation

---

## Author

Amin Mosallanejad

- Data Scientist (M.Sc.) | Senior Utility Engineer | Water/Wastewater Treatment
- LinkedIn: https://linkedin.com/in/amin-mosallanejad
- Portfolio: https://aminmosallanejad339.github.io
- Blog: https://aminmosallanejad339.github.io
- Email: mosallanejadamin1400@gmail.com

---

## References

1. Trott, O. and Olson, A. J. (2010). AutoDock Vina. Journal of
   Computational Chemistry, 31(2), 455-461.
2. Eberhardt, J. et al. (2021). AutoDock Vina 1.2.0. Journal of Chemical
   Information and Modeling, 61(8), 3891-3898.
3. Berman, H. M. et al. (2000). The Protein Data Bank. Nucleic Acids
   Research, 28(1), 235-242.

---

## License

This project is released under the MIT License. See the LICENSE file for
details.




