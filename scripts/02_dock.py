"""
02_dock.py
Run AutoDock Vina docking with the prepared receptor and ligand.
"""

from pathlib import Path

from vina import Vina

ROOT = Path("/mnt/e/Projection/vina-docking-validation")
DATA = ROOT / "data"
RESULTS = ROOT / "results"
RESULTS.mkdir(parents=True, exist_ok=True)

RECEPTOR_PDBQT = DATA / "receptor.pdbqt"
LIGAND_PDBQT = DATA / "ligand.pdbqt"
BOX_CENTER_FILE = DATA / "box_center.txt"
OUT_POSES = RESULTS / "docked_poses.pdbqt"
OUT_LOG = RESULTS / "docking_log.txt"

BOX_SIZE = (20.0, 20.0, 20.0)
EXHAUSTIVENESS = 32
N_POSES = 20
SEED = 42


def read_box_center():
    with open(BOX_CENTER_FILE, "r") as f:
        parts = f.read().strip().split()
    cx, cy, cz = map(float, parts[:3])
    return [cx, cy, cz]


def main():
    print("=" * 60)
    print("02_dock.py - AutoDock Vina docking")
    print("=" * 60)

    center = read_box_center()
    print(f"[box] center = {center}")
    print(f"[box] size   = {BOX_SIZE}")

    v = Vina(sf_name="vina", seed=SEED, verbosity=1)
    v.set_receptor(str(RECEPTOR_PDBQT))
    v.set_ligand_from_file(str(LIGAND_PDBQT))

    v.compute_vina_maps(center=center, box_size=list(BOX_SIZE))

    print(f"[dock] exhaustiveness = {EXHAUSTIVENESS}")
    print(f"[dock] n_poses        = {N_POSES}")
    print("[dock] running... (this may take several minutes)")

    v.dock(exhaustiveness=EXHAUSTIVENESS, n_poses=N_POSES)

    v.write_poses(str(OUT_POSES), n_poses=N_POSES, overwrite=True)
    print(f"[ok] poses saved to {OUT_POSES}")

    energies = v.energies(n_poses=N_POSES)
    lines = []
    lines.append("Pose\tBindingEnergy_kcal_per_mol")
    for i, e in enumerate(energies, start=1):
        lines.append(f"{i}\t{e[0]:.3f}")

    OUT_LOG.write_text("\n".join(lines) + "\n")
    print(f"[ok] energies saved to {OUT_LOG}")

    print("")
    print("Top 5 poses:")
    print("Pose\tEnergy (kcal/mol)")
    for i in range(min(5, len(energies))):
        print(f"{i+1}\t{energies[i][0]:.3f}")

    print("=" * 60)
    print("Done. Next: run 03_analyze.py")
    print("=" * 60)


if __name__ == "__main__":
    main()
