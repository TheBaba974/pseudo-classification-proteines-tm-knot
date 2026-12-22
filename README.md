# Analyse Topologique de Protéines Transmembranaires

> **Documentation technique (Doxygen) :** [Accéder au site en ligne](https://thebaba974.github.io/pseudo-classification-proteines-tm-knot/)  
> **Bases de référence pré-indexées :** [Télécharger `cache_bases_reference.pkl` (Release)](https://github.com/TheBaba974/pseudo-classification-proteines-tm-knot/releases/latest)

## 1. Le projet en 30 secondes

Ce dépôt regroupe le code développé lors de mon stage de 4e année d'ingénieur (Polytech Lyon), réalisé auprès du professeur Roman Sarrazin-Gendron à l'UQAM.

Une **protéine** est un long fil microscopique replié en 3D. Il arrive que ce fil forme un véritable **nœud**, comme un lacet emmêlé. Certaines protéines, dites **transmembranaires**, traversent la paroi de la cellule (la membrane) : plusieurs morceaux du fil sont alors **ancrés dans cette membrane** et ne peuvent plus se déplacer librement.

**La question scientifique du projet :**  
Comment détecter et classer automatiquement les protéines dont la topologie est réellement **contrainte par la membrane** ?  
* Une protéine qui paraît *non nouée* lorsqu'on la regarde librement dans l'espace peut en réalité être *piégée* par ses ancrages membranaires.
* À l'inverse, une protéine *nouée* peut perdre son nœud (ou changer de type de nœud) dès qu'on retire l'un des deux côtés de la membrane.

---

## 2. Glossaire : comprendre tous les mots-clés sans prérequis

### A. Biologie structurale & bases de données

* **Protéine & squelette Cα (Carbone alpha) :** une protéine est une suite d'acides aminés (appelés *résidus*), numérotés de l'extrémité de départ (**N-ter**) à l'extrémité finale (**C-ter**). Chaque résidu possède un atome central, le **carbone alpha (`Cα`)**. Relier tous les `Cα` dans l'ordre suffit à résumer la protéine par une ligne brisée 3D (son *squelette*).
* **Identifiant UniProt :** immatriculation internationale unique d'une protéine (ex. `Q57556`, `P70553`).
* **Fichier `.pdb` (Protein Data Bank) :** fichier texte standard listant les coordonnées `(x, y, z)` de tous les atomes d'une protéine en 3D (en Angströms, `1 Å = 10⁻¹⁰ m`).
* **AlphaFold & score pLDDT :** intelligence artificielle de DeepMind qui prédit la forme 3D des protéines. Pour chaque résidu, AlphaFold fournit un score de confiance appelé **pLDDT** (de 0 à 100). En dessous de `50`, la portion est généralement une « queue » flexible et désordonnée.
* **Protéine transmembranaire (TM) & régions `O / M / I` :** protéine qui traverse la bicouche lipidique (la membrane cellulaire) une ou plusieurs fois (ex. `TM 10H` = 10 hélices traversant la membrane). On découpe l'espace en trois zones :
  * **`O` (*Outside*) :** zone extracellulaire (au-dessus de la membrane, `z > 0`).
  * **`M` (*Membrane*) :** zone membranaire (les hélices ancrées dans la bicouche).
  * **`I` (*Inside*) :** zone intracellulaire (en dessous de la membrane, `z < 0`).
* **CCTOP (`swissprot.tgz`) :** base de référence indiquant, pour chaque protéine transmembranaire, quels résidus appartiennent à `O`, `M` ou `I` (ainsi que des codes spéciaux normalisés par le pipeline : `S` peptide signal → `O`, `L` boucle ré-entrante → `M`, `T` peptide de transit → voisin `I/O`).
* **AlphaKnot (`AlphaKnot.tsv`) :** base de référence recensant les nœuds connus dans les structures prédites par AlphaFold, ainsi que le **knotcore** (la portion minimale de la chaîne qui contient le cœur du nœud).

### B. Notions de théorie des nœuds

* **Nœud mathématique & notation d'Alexander-Briggs :** en mathématiques, un nœud n'existe que sur une **boucle fermée** (sans extrémités libres). On classe les nœuds par leur nombre minimal de croisements :
  * `0_1` : nœud trivial (non noué, équivalent à un simple cercle).
  * `3_1` : nœud de trèfle (le plus simple des vrais nœuds, 3 croisements).
  * `4_1` : nœud en huit (4 croisements).
  * `5_1`, `5_2`, `6_1`, `6_2`, `6_3` : nœuds premiers à 5 ou 6 croisements.
  * `3_1#3_1` : nœud composé (deux trèfles mis bout à bout sur la même boucle).
* **Fermeture probabiliste (stochastique) 3D :** comme une protéine est une *chaîne ouverte* (bouts `N-ter` et `C-ter` libres), on ne peut pas calculer son nœud directement. Selon le protocole standard d'AlphaKnot, on relie les deux extrémités vers une grande sphère englobante via 200 paires de directions aléatoires : le type de nœud qui apparaît le plus souvent est appelé le **nœud global libre 3D**.
* **Simplification des hélices & lissage KMT (Koniaris-Muthukumar-Taylor) :** une protéine brute compte des centaines d'atomes et des spires hélicoïdales qui créeraient des dizaines de croisements inutiles en 2D. On remplace chaque hélice alpha par son axe central, puis on applique le **lissage KMT** : on retire un sommet `B` si et seulement si le triangle 3D `(A, B, C)` formé avec ses voisins n'est traversé par aucun autre segment de la protéine. La topologie du nœud est garantie **strictement identique**.
* **Projection 2D, croisements Over/Under & signe chiral :** aplatir la courbe 3D sur un plan 2D crée des croisements. À chaque croisement, on note quel brin passe **au-dessus (`OVER`)** et lequel passe **en dessous (`UNDER`)**, ainsi que son **signe chiral** (`+1` droitier ou `-1` gaucher). La somme de tous les signes s'appelle le **writhe (`w`)**.
* **Code de Gauss (et PD-code / DT-code) :** écriture compacte qui décrit un diagramme 2D en listant dans l'ordre tous les croisements rencontrés en parcourant le fil de `N-ter` à `C-ter` (ex. `O1+ U2- ...`). Les formats **PD-code** (*Planar Diagram*) et **DT-code** (*Dowker-Thistlethwaite*) sont des variantes standard lisibles par des logiciels comme Mathematica (`KnotTheory`) ou SnapPy.
* **Mouvements de Reidemeister (R1, R2) :** petites déformations locales qui suppriment les boucles vrillées (`R1`) ou les croisements aller-retour superflus (`R2`) sans changer le nœud. **Règle essentielle du projet :** ils sont utilisés uniquement sur la chaîne libre fermée, **jamais** avant le découpage membranaire (car la membrane interdit de faire passer un brin à travers les feuillets).
* **Polynôme d'Alexander & Déterminant (`det=k`) :** outil algébrique rapide calculé sur un diagramme fermé pour identifier un nœud. Nos tables reconnaissent tous les nœuds premiers jusqu'à 6 croisements ainsi que `3_1#3_1` ; au-delà, le code renvoie le **déterminant du nœud** (`det=k`), un entier invariant.
* **Knotoïde (en 2D) :** sur un diagramme 2D *ouvert* (sans fermer `N-ter` et `C-ter`), si une extrémité tombe au milieu d'une boucle, elle forme un objet topologique plus général qu'un nœud classique, appelé *knotoïde* (qui peut produire un polynôme de Jones absent de la table des nœuds fermés).

### C. Méthodes spécifiques aux contraintes membranaires

* **Profil strict (`inclinaison = 0.0°`) :** pour une protéine TM, on aligne d'abord ses hélices sur l'axe vertical `Z` (`O` en haut, `I` en bas). La recherche de la meilleure projection 2D se fait uniquement par rotation horizontale autour de `Z` : ainsi, la membrane reste strictement une bande horizontale `[y_bas, y_haut]` en 2D.
* **Indicateur `I/O∈M` :** nombre de sommets étiquetés `I` ou `O` par CCTOP qui tombent géométriquement entre les deux plans de la membrane. Plus ce nombre est proche de `0`, plus la séparation géométrique entre la membrane et les boucles externes est propre.
* **Doublet canonique 3D `(K_I, K_O)` :** méthode rapide travaillant directement en 3D pour tester si le nœud dépend de la membrane :
  * Pour calculer **`K_I`** (côté intracellulaire), on efface toute la région `O` et on reconnecte les coupures dans l'ordre naturel de la séquence par des arcs situés au-dessus de la membrane.
  * Pour calculer **`K_O`** (côté extracellulaire), on fait l'opération symétrique en effaçant `I`.
  * Si `(K_I, K_O)` diffère du nœud global libre (ex. un trèfle `3_1` qui se défait en `(0_1, 0_1)`, ou un `5_2` qui devient `(5_1, 0_1)`), la membrane contraint fortement la topologie.
* **Triplet de Kauffman / Temperley-Lieb `(P_O, P_M, P_I)` & Recollement :** méthode algébrique plus fine qui travaille sur le diagramme 2D découpé par les deux frontières horizontales de la membrane :
  * Chaque traversée des frontières crée un **port** (`H1..Hp` en haut, `B1..Bq` en bas).
  * Dans chaque zone (`O`, `M`, `I`), on calcule le **polynôme de Kauffman** (en variable `q`, avec poids `δ = -q² - q⁻²` par boucle fermée) via l'algorithme de **Bar-Natan** (contraction progressive évitant l'explosion en `2^N`).
  * Le résultat d'une zone est une somme pondérée de **bases de Temperley-Lieb** (façons planaires de relier les ports deux à deux sans croisement). Le **nombre de bases actives dans la membrane (`b_M`)** mesure la complexité de l'enchevêtrement à l'intérieur de la zone `M`. Si `M` dépasse le plafond de calcul (12 000 états), la zone est marquée **`SAT`** (saturée, complexité très élevée).
  * Le **recollement exact (`P_O ∘ P_M ∘ P_I`)** rebranche tous les ports `H_k` et `B_k` entre eux pour retrouver le **polynôme de Jones** global et vérifier l'identité du nœud.
* **Protocole Chemin 1 vs Chemin 2 :** deux stratégies de criblage comparées dans le Bloc 5 d'`Exploitation_JSON.ipynb` :
  * **Chemin 1 (filtre heuristique) :** calcule d'abord le Doublet 3D (très rapide). S'il reste cohérent avec le nœud libre, la protéine est écartée (`BORING`) ; sinon, elle passe au Triplet de Kauffman pour confirmation (`COOL`).
  * **Chemin 2 (direct) :** applique directement le Triplet de Kauffman à toutes les protéines TM. Une protéine est classée `COOL` si `b_M >= 256` (couplé à au moins 2 bases dans `O` ou `I`) ou si la zone `M` sature (`SAT`).
* **Contrôle de robustesse multi-angles (`0°`, `60°`, `120°`) :** comme le triplet de Kauffman dépend de l'angle de vue 2D, on fait pivoter le squelette 3D autour de l'axe `Z` selon 3 azimuts pour vérifier qu'une forte contrainte membranaire n'est pas l'artéfact d'un seul angle de projection.

---

## 3. Vue d'ensemble du pipeline

```text
  PDB_files/*.pdb  +  cache_bases_reference.pkl (CCTOP + AlphaKnot)
         │
         ▼   [Traitement_PDB.ipynb]
  1. Extraction Cα → Alignement Z (O haut / M milieu / I bas)
  2. Troncature pLDDT < 50 (avec garde-fou topologique)
  3. Axes d'hélices + Lissage KMT 3D exact
  4. Fermeture stochastique 3D (200 tirages → nœud libre 3D)
  5. Meilleure projection 2D (profil strict 0° pour les TM)
         │
         ▼
  Projeté_2D/<UNIPROT>_projection2D.json  +  bilan_projections.tsv
         │
         ▼   [Exploitation_JSON.ipynb]
  ┌─────────────────────────┬──────────────────────────┬────────────────────────────┐
  │ 1. Nœud global libre    │ 2. Doublet canonique 3D  │ 3. Triplet de Kauffman     │
  │ (3D + 2D Alexander + AK)│    (K_I, K_O)            │ (P_O, P_M, P_I) & Jones    │
  └─────────────────────────┴──────────────────────────┴────────────────────────────┘
         │
         ▼   [Bloc 5 : Criblage & Validation]
  Comparaison Chemin 1 vs Chemin 2  →  Top 10 curaté  →  Robustesse multi-angles (0°/60°/120°)
  
