"""
03_analyze.py
Compute RMSD between docked poses and crystal ligand pose using
greedy nearest-atom matching (order-independent).
Generate summary table and energy-vs-RMSD plot.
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
FIGURES.mkdir(parents=True, exist_ok=True)

LIGAND_PDB = DATA / "ligand.pdb"
DOCKED_POSES = RESULTS / "docked_poses.pdbqt"
DOCKING_LOG = RESULTS / "docking_log.txt"
OUT_SUMMARY = RESULTS / "rmsd_summary.txt"
OUT_PLOT = FIGURES / "energy_vs_rmsd.png"


def read_energies():
    energies = {}
    with open(DOCKING_LOG, "r") as f:
        lines = f.read().strip().splitlines()
    for line in lines[1:]:
        parts = line.split()
        if len(parts) >= 2:
            energies[int(parts[0])] = float(parts[1])
    return energies


def read_crystal_ligand_coords():
    st = gemmi.read_structure(str(LIGAND_PDB))
    coords = []
    for model in st:
        for chain in model:
            for res in chain:
                for atom in res:
                    coords.append([atom.pos.x, atom.pos.y, atom.pos.z])
    return np.array(coords)


def split_poses_from_pdbqt(pdbqt_path):
    models = []
    current = []
    with open(pdbqt_path, "r") as f:
        for line in f:
            if line.startswith("MODEL"):
                current = []
            elif line.startswith("ENDMDL"):
                if current:
                    models.append(np.array(current))
                current = []
            elif line.startswith(("ATOM", "HETATM")):
                atype = line[77:79].strip() if len(line) >= 79 else ""
                if atype.startswith("H"):
                    continue
                current.append([
                    float(line[30:38]),
                    float(line[38:46]),
                    float(line[46:54]),
                ])
        if current:
            models.append(np.array(current))
    return models


def kabsch_rmsd(P, Q):
    """Optimal RMSD after Kabsch superposition. Requires equal N."""
    P = np.asarray(P, dtype=float)
    Q = np.asarray(Q, dtype=float)
    Pc = P - P.mean(axis=0)
    Qc = Q - Q.mean(axis=0)
    H = Pc.T @ Qc
    U, S, Vt = np.linalg.svd(H)
    d = np.sign(np.linalg.det(Vt.T @ U.T))
    D = np.diag([1.0, 1.0, d])
    R = Vt.T @ D @ U.T
    P_rot = Pc @ R.T
    diff = P_rot - Qc
    return float(np.sqrt((diff ** 2).sum() / len(P)))


def greedy_match_rmsd(docked, crystal):
    """Match docked atoms to crystal atoms by nearest neighbor, then Kabsch RMSD."""
    # Optimal assignment via Hungarian would be better, but greedy is fine for
    # small molecules with similar geometry. To be robust, we use the Hungarian
    # algorithm from scipy if available.
    try:
        from scipy.optimize import linear_sum_assignment
        # distance matrix between docked and crystal atoms
        d = np.linalg.norm(docked[:, None, :] - crystal[None, :, :], axis=2)
        _, col = linear_sum_assignment(d)
        docked_matched = docked[col.argsort()]
    except Exception:
        # Fallback to greedy nearest neighbor
        remaining = list(range(len(crystal)))
        matched = []
        for i in range(len(docked)):
            dists = [(j, np.linalg.norm(docked[i] - crystal[j])) for j in remaining]
            j, _ = min(dists, key=lambda x: x[1])
            matched.append(j)
            remaining.remove(j)
        docked_matched = docked[np.argsort(matched)]
    return kabsch_rmsd(docked_matched, crystal)


def main():
    print("=" * 60)
    print("03_analyze.py - RMSD analysis (Hungarian matching)")
    print("=" * 60)

    energies = read_energies()
    crystal = read_crystal_ligand_coords()
    poses = split_poses_from_pdbqt(DOCKED_POSES)

    print(f"[info] crystal ligand atoms: {len(crystal)}")
    print(f"[info] docked poses found:   {len(poses)}")

    rmsds, pose_ids = [], []
    for i, coords in enumerate(poses, start=1):
        if coords.shape[0] != crystal.shape[0]:
            print(f"[warn] pose {i}: atom count {coords.shape[0]} != crystal {crystal.shape[0]}, skipping")
            continue
        r = greedy_match_rmsd(coords, crystal)
        rmsds.append(r)
        pose_ids.append(i)

    lines = ["Pose\tEnergy_kcal_per_mol\tRMSD_Angstrom\tStatus"]
    for pid, r in zip(pose_ids, rmsds):
        e = energies.get(pid, float("nan"))
        s = "Excellent" if r < 1.5 else ("Acceptable" if r < 2.0 else "Poor")
        lines.append(f"{pid}\t{e:.3f}\t{r:.3f}\t{s}")
    OUT_SUMMARY.write_text("\n".join(lines) + "\n")
    print(f"[ok] summary saved to {OUT_SUMMARY}")

    print("")
    print("Pose\tEnergy\t\tRMSD\t\tStatus")
    for pid, r in zip(pose_ids, rmsds):
        e = energies.get(pid, float("nan"))
        s = "Excellent" if r < 1.5 else ("Acceptable" if r < 2.0 else "Poor")
        print(f"{pid}\t{e:.3f}\t\t{r:.3f}\t\t{s}")

    e_list = [energies.get(pid, float("nan")) for pid in pose_ids]
    plt.figure(figsize=(8, 5))
    plt.scatter(rmsds, e_list, s=60, c="steelblue", edgecolors="black")
    for pid, r, e in zip(pose_ids, rmsds, e_list):
        plt.annotate(str(pid), (r, e), fontsize=9)
    plt.axvline(2.0, color="red", linestyle="--", label="RMSD = 2.0 A")
    plt.axvline(1.5, color="orange", linestyle="--", label="RMSD = 1.5 A")
    plt.xlabel("RMSD to crystal pose (Angstrom)")
    plt.ylabel("Binding energy (kcal/mol)")
    plt.title("Docking pose quality: energy vs RMSD")
    plt.legend()
    plt.grid(True, alpha=0.3)
    plt.tight_layout()
    plt.savefig(OUT_PLOT, dpi=150)
    print(f"[ok] plot saved to {OUT_PLOT}")

    print("=" * 60)
    print("Done.")
    print("=" * 60)


if __name__ == "__main__":
    main()
