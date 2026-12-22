# Analyse Topologique de Protéines Transmembranaires

## Présentation du projet
Cette documentation Doxygen répertorie le code développé au cours de mon stage de 4e année d'ingénieur à Polytech Lyon, effectué auprès du professeur Roman Sarrazin-Gendron à l'UQAM.
Le projet porte sur la **caractérisation topologique des nœuds dans les protéines transmembranaires** par doublets 3D et polynômes de Kauffman / Temperley-Lieb contraints par la membrane.

## Architecture des notebooks
* **`Traitement_PDB.ipynb`** : charge les catalogues CCTOP et AlphaKnot (`cache_bases_reference.pkl`), construit le squelette 3D aligné sur l'axe Z membranaire, tronque les queues désordonnées (`pLDDT < 50`) sous garde-fou topologique, applique le lissage KMT, identifie le nœud global libre 3D, recherche la meilleure projection 2D (profil strict `inclinaison_max_tm_deg = 0.0°` pour les protéines TM) et exporte `Projeté_2D/<UNIPROT>_projection2D.json`.
* **`Exploitation_JSON.ipynb`** : exploite les fichiers JSON 2D pour produire les analyses principales :
  1. **Nœud global libre** (3D probabiliste + vérification 2D par polynôme d'Alexander + référence AlphaKnot).
  2. **Doublet canonique 3D** `(K_I, K_O)` pour les protéines transmembranaires.
  3. **Triplet de Kauffman / Temperley-Lieb** `(P_O, P_M, P_I)`, recollement exact `P_O ∘ P_M ∘ P_I` et identification via le polynôme de Jones.
  4. **Synthèse par lot** (`bilan_synthese_noeuds.tsv`) et fiches détaillées par protéine.
  5. **Comparaison Chemin 1 vs Chemin 2, Top 10 et robustesse multi-angles** : évalue le filtre heuristique doublet face au triplet de Kauffman (seuil calibré `b_M >= 256` bases TL dans la zone `M`), extrait une sélection diversifiée Top 10 (`top10_tm_contraintes.tsv`, `comparaison_chemins_1_2.tsv`) et vérifie la stabilité du signal Kauffman sous plusieurs azimuts autour de Z (`robustesse_multi_angles.tsv`).
* **`fonctions_facultatives.ipynb`** : outils complémentaires (téléchargement AlphaFold DB, vue 3D interactive `py3Dmol`, diagrammes 2D et schéma des ports, doublets 3D exhaustifs/échantillonnés et export PD-code / DT-code).

## Exécution (Google Colab et Local)
* **Sur Google Colab** : vérifier le chemin `DOSSIER_COLAB` dans le Bloc 0 de chaque notebook.
* **En local** : ouvrir les notebooks depuis la racine du projet (ou renseigner `DOSSIER_LOCAL`), puis installer les dépendances via `pip install -r requirements.txt` (`numpy` uniquement pour les deux notebooks cœurs ; `matplotlib` et `py3Dmol` pour `fonctions_facultatives.ipynb`).

## Notes techniques pour la reprise
* **Bases de référence** : `cache_bases_reference.pkl` est téléchargeable à ce lien-ci : https://github.com/TheBaba974/pseudo-classification-proteines-tm-knot/releases/tag/v1.0.0
* **Garde-fou pLDDT** : si la coupe des extrémités désordonnées (`pLDDT < 50`) modifie le nœud global 3D, elle est automatiquement annulée (`annuler_troncature_si_noeud_modifie = True`) et tracée dans le JSON.
* **Profil strict TM** : conserver `inclinaison_max_tm_deg = 0.0` dans `Traitement_PDB.ipynb` afin de préserver l'alignement sur Z requis par le découpage `O / M / I`, la reconstruction 3D du doublet et les rotations multi-angles.
* **Tables d'identification** : les tables Alexander et Jones reconnaissent les nœuds premiers jusqu'à 6 croisements ainsi que le nœud composé `3_1#3_1` (au-delà, le déterminant `det=k` est renvoyé).
* **Documentation** : les fichiers `docs_src/*.py` sont extraits automatiquement depuis les `.ipynb` uniquement pour Doxygen ; toute modification doit être effectuée dans les notebooks.
