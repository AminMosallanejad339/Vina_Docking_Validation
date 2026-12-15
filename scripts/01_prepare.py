"""
01_prepare.py
Download PDB 1S63, clean receptor (keep cofactors), extract native ligand,
convert to PDBQT.
"""

import urllib.request
from pathlib import Path

import gemmi

ROOT = Path("/mnt/e/Projection/vina-docking-validation")
DATA = ROOT / "data"
DATA.mkdir(parents=True, exist_ok=True)

PDB_ID = "1S63"
LIGAND_RESNAME = "778"
# Cofactors to keep in the receptor (critical for binding site geometry)
KEEP_HET = {"FPP", "ZN"}

PDB_URL = f"https://files.rcsb.org/download/{PDB_ID}.pdb"
PDB_FILE = DATA / f"{PDB_ID}.pdb"
RECEPTOR_PDB = DATA / "receptor.pdb"
LIGAND_PDB = DATA / "ligand.pdb"
RECEPTOR_PDBQT = DATA / "receptor.pdbqt"
LIGAND_PDBQT = DATA / "ligand.pdbqt"


def download_pdb():
    if PDB_FILE.exists():
        print(f"[skip] {PDB_FILE} already exists")
        return
    print(f"[download] {PDB_URL}")
    urllib.request.urlretrieve(PDB_URL, PDB_FILE)
    print(f"[ok] saved to {PDB_FILE}")


def clean_receptor():
    """Remove water and target ligand only. Keep protein and cofactors."""
    st = gemmi.read_structure(str(PDB_FILE))
    st.remove_waters()
    st.remove_alternative_conformations()

    model = st[0]
    for chain in model:
        for i in range(len(chain) - 1, -1, -1):
            res = chain[i]
            if res.name == LIGAND_RESNAME:
                del chain[i]
            elif res.entity_type != gemmi.EntityType.Polymer and res.name not in KEEP_HET:
                del chain[i]

    st.remove_empty_chains()
    st.write_pdb(str(RECEPTOR_PDB))
    print(f"[ok] receptor saved to {RECEPTOR_PDB}")


def extract_ligand():
    st = gemmi.read_structure(str(PDB_FILE))
    st.remove_waters()

    ligand_st = gemmi.Structure()
    ligand_model = gemmi.Model("1")
    found = False

    for chain in st[0]:
        for res in chain:
            if res.name == LIGAND_RESNAME:
                new_chain = gemmi.Chain(chain.name)
                new_chain.add_residue(res)
                ligand_model.add_chain(new_chain)
                found = True
                break

    if not found:
        raise RuntimeError(f"Ligand {LIGAND_RESNAME} not found")

    ligand_st.add_model(ligand_model)
    ligand_st.write_pdb(str(LIGAND_PDB))
    print(f"[ok] ligand saved to {LIGAND_PDB}")


def convert_with_meeko():
    import subprocess

    cmd_rec = [
        "mk_prepare_receptor.py",
        "-i", str(RECEPTOR_PDB),
        "-o", str(RECEPTOR_PDBQT).replace(".pdbqt", ""),
        "-p",
    ]
    print(f"[run] {' '.join(cmd_rec)}")
    subprocess.run(cmd_rec, check=True)
    print(f"[ok] {RECEPTOR_PDBQT}")

    ligand_sdf = DATA / "ligand.sdf"
    cmd_ob = ["obabel", str(LIGAND_PDB), "-O", str(ligand_sdf), "-h"]
    print(f"[run] {' '.join(cmd_ob)}")
    subprocess.run(cmd_ob, check=True)

    cmd_lig = [
        "mk_prepare_ligand.py",
        "-i", str(ligand_sdf),
        "-o", str(LIGAND_PDBQT),
    ]
    print(f"[run] {' '.join(cmd_lig)}")
    subprocess.run(cmd_lig, check=True)
    print(f"[ok] {LIGAND_PDBQT}")


def compute_box_center():
    st = gemmi.read_structure(str(LIGAND_PDB))
    xs, ys, zs = [], [], []
    for model in st:
        for chain in model:
            for res in chain:
                for atom in res:
                    pos = atom.pos
                    xs.append(pos.x); ys.append(pos.y); zs.append(pos.z)

    cx = sum(xs) / len(xs)
    cy = sum(ys) / len(ys)
    cz = sum(zs) / len(zs)

    print(f"[box] center = ({cx:.3f}, {cy:.3f}, {cz:.3f})")
    box_file = DATA / "box_center.txt"
    box_file.write_text(f"{cx:.3f} {cy:.3f} {cz:.3f}\n")
    print(f"[ok] saved to {box_file}")


if __name__ == "__main__":
    print("=" * 60)
    print("01_prepare.py - Prepare receptor and ligand for Vina docking")
    print("=" * 60)
    download_pdb()
    clean_receptor()
    extract_ligand()
    convert_with_meeko()
    compute_box_center()
    print("=" * 60)
    print("Done. Next: run 02_dock.py")
    print("=" * 60)

