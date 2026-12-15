"""
05_compare_pose1.py
Plot Pose 1 docked coordinates overlaid on crystal ligand coordinates.
"""
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import gemmi

ROOT = Path("/mnt/e/Projection/vina-docking-validation")
DATA = ROOT / "data"
RESULTS = ROOT / "results"
FIGURES = ROOT / "figures"

LIGAND_PDB = DATA / "ligand.pdb"
DOCKED_POSES = RESULTS / "docked_poses.pdbqt"
OUT_PLOT = FIGURES / "pose1_vs_crystal.png"


def read_crystal():
    st = gemmi.read_structure(str(LIGAND_PDB))
    coords = []
    for model in st:
        for chain in model:
            for res in chain:
                for atom in res:
                    coords.append([atom.pos.x, atom.pos.y, atom.pos.z])
    return np.array(coords)


def read_pose1():
    coords = []
    with open(DOCKED_POSES) as f:
        for line in f:
            if line.startswith("ENDMDL"):
                break
            if line.startswith(("ATOM", "HETATM")):
                atype = line[77:79].strip() if len(line) >= 79 else ""
                if atype.startswith("H"):
                    continue
                coords.append([
                    float(line[30:38]),
                    float(line[38:46]),
                    float(line[46:54]),
                ])
    return np.array(coords)


def main():
    crystal = read_crystal()
    pose1 = read_pose1()

    if crystal.shape[0] != pose1.shape[0]:
        raise RuntimeError(f"Atom count mismatch: {crystal.shape[0]} vs {pose1.shape[0]}")

    # Align pose1 to crystal using Kabsch
    Pc = pose1 - pose1.mean(axis=0)
    Qc = crystal - crystal.mean(axis=0)
    H = Pc.T @ Qc
    U, S, Vt = np.linalg.svd(H)
    d = np.sign(np.linalg.det(Vt.T @ U.T))
    D = np.diag([1.0, 1.0, d])
    R = Vt.T @ D @ U.T
    pose1_aligned = Pc @ R.T + crystal.mean(axis=0)

    rmsd = np.sqrt(((pose1_aligned - crystal) ** 2).sum() / len(crystal))
    print(f"[info] RMSD after Kabsch: {rmsd:.3f} Angstrom")

    fig, axes = plt.subplots(1, 3, figsize=(15, 5))
    labels = ["X", "Y", "Z"]
    for i, ax in enumerate(axes):
        ax.scatter(crystal[:, i], crystal[:, (i + 1) % 3], c="cyan", s=60,
                   edgecolors="black", label="Crystal")
        ax.scatter(pose1_aligned[:, i], pose1_aligned[:, (i + 1) % 3],
                   c="yellow", s=60, edgecolors="black", marker="^",
                   label="Docked pose 1")
        ax.set_xlabel(labels[i] + " (Angstrom)")
        ax.set_ylabel(labels[(i + 1) % 3] + " (Angstrom)")
        ax.set_title(f"{labels[i]}-{labels[(i + 1) % 3]} projection")
        ax.legend()
        ax.grid(True, alpha=0.3)

    fig.suptitle(f"Pose 1 vs crystal ligand (RMSD = {rmsd:.3f} Angstrom)")
    plt.tight_layout()
    plt.savefig(OUT_PLOT, dpi=150)
    print(f"[ok] saved to {OUT_PLOT}")


if __name__ == "__main__":
    main()
