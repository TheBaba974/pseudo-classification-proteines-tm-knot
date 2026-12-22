"""Extrait les cellules de code des notebooks (.ipynb) vers docs_src/*.py pour Doxygen."""
import json
import shutil
from pathlib import Path

NOTEBOOKS = [
    (
        "Traitement_PDB.ipynb",
        "traitement_pdb.py",
        "Pipeline 3D -> 2D : chargement CCTOP/AlphaKnot, squelette 3D aligné sur Z, troncature pLDDT avec garde-fou, lissage KMT, projection 2D et export JSON.",
    ),
    (
        "Exploitation_JSON.ipynb",
        "exploitation_json.py",
        "Exploitation topologique : nœud global libre (Alexander), doublet canonique 3D, polynômes de Kauffman (O/M/I) avec recollement, comparaison Chemin 1 vs Chemin 2, Top 10 et robustesse multi-angles.",
    ),
    (
        "fonctions_facultatives.ipynb",
        "fonctions_facultatives.py",
        "Outils complémentaires : téléchargement AlphaFold, vue 3D py3Dmol, diagrammes 2D/ports, doublets exhaustifs et export PD/DT.",
    ),
]

dir_src = Path("docs_src")
if dir_src.exists():
    shutil.rmtree(dir_src)
dir_src.mkdir(exist_ok=True)

for nb_name, py_name, desc in NOTEBOOKS:
    nb_path = Path(nb_name)
    if not nb_path.exists():
        print(f"Ignoré (absent) : {nb_name}")
        continue

    with open(nb_path, "r", encoding="utf-8") as f:
        nb = json.load(f)

    lignes_py = ['"""', f"@file {py_name}", f"@brief {desc}", '"""', ""]
    for idx, cell in enumerate(nb.get("cells", [])):
        if cell.get("cell_type") != "code":
            continue
        code = "".join(cell.get("source", []))
        if not code.strip():
            continue
        code_propre = "\n".join(
            l for l in code.splitlines() if not l.lstrip().startswith(("!", "%"))
        )
        lignes_py.append(f"# --- Cellule {idx} ---")
        lignes_py.append(code_propre)
        lignes_py.append("")

    out_py = dir_src / py_name
    out_py.write_text("\n".join(lignes_py), encoding="utf-8")
    print(f"Extrait : {nb_name} -> {out_py}")
