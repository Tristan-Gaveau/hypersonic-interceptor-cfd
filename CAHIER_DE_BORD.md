# Cahier de bord : simulation hypersonique 3D d'un missile ASTER (SU2)

> **Fichier de référence du projet.** C'est lui qu'il faut donner à Claude (ou à toute autre personne)
> pour reprendre le travail. Il est mis à jour à chaque étape importante.
>
> Emplacement : `C:\Users\trist\OneDrive\Desktop\my-projects\hypersonic-flow-simulation\CAHIER_DE_BORD.md`
> (depuis WSL : `/mnt/c/Users/trist/OneDrive/Desktop/my-projects/hypersonic-flow-simulation/CAHIER_DE_BORD.md`)

Dernière mise à jour : **2026-12-18, vers 18 h 00**.

---

## Sommaire

0. [Reprendre le travail (à lire en premier)](#0-reprendre-le-travail-à-lire-en-premier)
1. [Le projet en bref](#1-le-projet-en-bref)
2. [Synthèse pour portfolio / LinkedIn](#2-synthèse-pour-portfolio--linkedin)
3. [Environnement et outils](#3-environnement-et-outils)
4. [Journal détaillé](#4-journal-détaillé)
5. [Bilan des essais : réussis, ratés et pourquoi](#5-bilan-des-essais--réussis-ratés-et-pourquoi)
6. [Leçons apprises](#6-leçons-apprises)
7. [Résultats chiffrés](#7-résultats-chiffrés)
8. [Inventaire des fichiers](#8-inventaire-des-fichiers)
9. [Prochaines étapes](#9-prochaines-étapes)
10. [Aide-mémoire des commandes](#10-aide-mémoire-des-commandes)

---

## 0. Reprendre le travail (à lire en premier)

**Où on en est (18/12, vers 17 h 45)**
- Le bug principal du 3D est trouvé et corrigé (maillage **v4**), puis les tétraèdres dégénérés supprimés (maillage **v5**).
- **Euler 3D sur v5 : terminé** (4 000 itérations de passe 2, « Exit Success »). **CD = 0,1245**, figé à ±0,00002
  sur les 1 000 dernières itérations. Le résidu plafonne vers -4,2 / -5,1 (non convergé à -7).
- **Avant-corps (nez + corps + ailettes) fiable** : CD_avant = 0,141, stable entre v4 et v5 (1,5 % d'écart).
- **Culot pas fiable en Euler** : sur-pressions numériques (jusqu'à 118 kPa, T jusqu'à 1 445 K) collées aux **arêtes vives**
  (bord du culot, bords de fuite des ailettes). Ce n'est plus un problème de maillage, c'est une limite d'Euler (§ 4, 8 h 30).
- **Décision (« make it work first, improve after »)** : d'abord livrer la version Euler (fait : 8 figures, résultats
  copiés sur C:), **ensuite** améliorer avec un RANS à couches de prismes pour avoir un vrai culot.
- **README GitHub en anglais : fait** (`README.md`). L'ancien guide en français est dans `docs/guide-fr.md`.
- **Vidéos faites** : particules, coupes qui défilent, vue 3D ParaView en orbite (`results/figures/3d/`, GIF + MP4).
- **Simulation instationnaire terminée** (départ impulsif, 250 pas de 10 µs, 25 min) : le CD final (0,12446) est **identique**
  au calcul stationnaire. Vidéo faite : `results/figures/3d/3d-flow-startup.mp4` / `.gif` (strioscopie + pression + CD(t)).
- Ordre convenu : vue 3D ✅ → écoulement qui se met en place ✅ → **RANS** pour corriger le culot ✅ (18/12, 17 h 10).
- **RANS SA sur v6 (prismes, y+ < 1) : CD = 0,294** (pression 0,230 + frottement 0,063, culot 0,065 simulé). Livré sur C:
  (figures `3d-rans-*.png`, README section RANS). Réserves : pression de culot sans doute trop basse, points chauds > T0
  au nez et aux bords d'attaque, passe 2 calée (CFL au minimum).
- **SU2 compilé avec MPI dans `~/SU2-mpi`** : à utiliser pour tous les nouveaux calculs (l'ancien binaire `~/SU2` est série).
- Prochaine étape possible (option B) : raffiner le sillage proche pour vérifier la pression de culot ; schéma pour les points d'arrêt.

**Pour reprendre avec Claude** : donner ce fichier, puis dire où on en est (calcul fini ou non).
Claude Code garde aussi l'historique : `claude --continue` (dernière conversation) ou `claude --resume`
(liste des conversations), lancés depuis le même dossier qu'avant (`C:\WINDOWS\system32` côté WSL :
`/mnt/c/WINDOWS/system32`).

**Règles de travail convenues**
- Tout le calcul se fait dans **WSL** (`~/hypersonic-flow-simulation`). Le dossier C: reçoit les résultats à la fin.
- **C'est l'utilisateur qui lance et arrête les calculs.** Claude prépare les fichiers, vérifie et suit l'avancement.
- Toujours lancer dans **tmux**, et **un seul calcul à la fois** par dossier de résultats.
- Les captures ParaView de travail vont dans `C:\Users\trist\hypersonic-preview\`.

---

## 1. Le projet en bref

Simuler l'écoulement autour d'un corps élancé à **Mach 4,5**, à 15 km d'altitude (atmosphère standard ISA) :

| Grandeur | Valeur |
|---|---|
| Mach | 4,5 |
| T∞ | 216,65 K |
| p∞ | 12 112 Pa |
| V∞ | 1 328 m/s |
| ρ∞ | 0,195 kg/m³ |
| Température d'arrêt T0 = T∞ (1 + 0,2 M²) | **1 094 K** (la limite physique, utile pour détecter les erreurs) |
| Référence des coefficients | longueur 0,18 m, surface 0,02545 m² (section π × 0,09²) |

Deux cas :
- **2D axisymétrique** : corps ogive-cylindre (L = 2 m, D = 180 mm). Terminé.
- **3D** : missile de type ASTER (CAO `cad/aster.step`, longueur 2 m, rayon max avec ailettes 0,17 m). En cours.

---

## 2. Synthèse pour portfolio / LinkedIn

**Le pitch en une phrase**
Simulation CFD 3D d'un missile à Mach 4,5 avec SU2. Un coefficient de traînée négatif, physiquement impossible,
résistait à tous les réglages numériques. La cause était un bug d'une ligne dans le script de maillage Gmsh,
qui posait une condition de champ lointain sur 88 % de la surface du missile.

**L'histoire (structure possible pour un post)**
1. *Le problème* : un calcul 3D qui « converge » mais donne CD = -1,12, comme si l'air poussait le missile vers l'avant.
2. *L'enquête* : six hypothèses testées méthodiquement, chacune écartée par un essai ciblé
   (CFL, limiteur, signe de la force, orientation de la paroi, démarrage, sillage, modèle de turbulence).
3. *Les indices* : une pression de culot 20 fois trop forte, et des températures au-dessus de la température d'arrêt.
   Les deux sont impossibles en physique.
4. *La découverte* : en décomposant les marqueurs du maillage, 26 082 triangles marqués « champ lointain »
   se trouvaient sur le missile lui-même.
5. *La correction* : `Abs()` autour de `Boundary{}` dans Gmsh. Le CD passe de -1,12 à +0,077, et l'écoulement devient physique.
6. *La leçon* : quand un résultat reste faux quels que soient les réglages du solveur, vérifier les données d'entrée.

**Compétences démontrées**
- Chaîne CFD complète : CAO → maillage (Gmsh) → solveur (SU2, MPI) → post-traitement (ParaView, Python).
- Physique des écoulements hypersoniques : choc détaché, température d'arrêt, base drag, Euler contre RANS.
- Démarche de diagnostic : hypothèses falsifiables, un changement à la fois, contrôles physiques (T ≤ T0, p de culot, p∞).
- Vérification indépendante : recalcul de la force de pression en Python à partir des fichiers VTU, en lisant le binaire directement.
- Contraintes matérielles : budget RAM (15,7 Go), choix de taille de maillage, parallélisme MPI.
- Organisation : scripts de reprise sur restart, calculs en deux passes, suivi en temps réel.

**Figures à produire pour le portfolio** (voir § 9)
- Mach et température 2D (déjà faites).
- Mach, pression et température 3D sur le maillage v4/v5 (coupe à z = 0, zoom nez et culot).
- Comparaison avant / après correction du bug (CD -1,12 → +0,077, culot 250 kPa → environ 26 kPa).
- Schéma du bug Gmsh (numéros de surfaces négatifs).
- Courbe de convergence (`rms[Rho]` et CD en fonction des itérations).

---

## 3. Environnement et outils

| Élément | Détail |
|---|---|
| PC | i7-12700H (10 cœurs physiques, 20 threads), **15,7 Go de RAM** |
| WSL2 | Ubuntu 24.04, `memory=13GB`, `swap=8GB` (fichier `C:\Users\trist\.wslconfig`), 933 Go libres |
| Disque C: | 79 Go libres sur 453 Go (83 % occupé), dossier projet sous OneDrive |
| Gmsh | 4.12.1 (WSL, `/usr/bin/gmsh`) |
| SU2 | 8.6.0 « Harrier » (WSL, `~/SU2/bin/SU2_CFD`). **Binaire précompilé série, sans MPI** : `mpirun -np 4` lançait 4 copies identiques (découvert le 18/12, voir § 4) |
| ParaView | 6.2.0 (**Windows**) : ne voit pas WSL, il faut copier les `.vtu` sur C: |
| Python | Miniconda (WSL), numpy, utilisé pour les vérifications |

**Pourquoi rester dans WSL et pas sur C:**
SU2 tourne dans WSL de toute façon, avec la même RAM. Les écritures sur `/mnt/c` sont plus lentes, OneDrive synchronise
les gros fichiers pendant le calcul, et C: a moins de place. Déplacer les fichiers n'aurait rien changé à la limite de RAM.

---

## 4. Journal détaillé

### 16/12 : avant la session (reconstitué d'après les fichiers)
- Le 2D axisymétrique est calculé dans WSL : `results/run.log` se termine par « Exit Success ».
- Figures 2D Mach et température faites dans ParaView (`results/figures/mach-contour.png`, `temperature-contour.png`).
- Maillage 3D « fin » généré (`aster-3d.geo` → `mesh_3d.su2`, 1 888 073 tétraèdres, 95 Mo).
- Un premier calcul 3D a été lancé, puis s'est arrêté vers l'itération 15.
- Le projet existe en double : **WSL** (`~/hypersonic-flow-simulation`, le plus complet) et **C:/OneDrive**
  (README d'instructions, PDF de cotes, figures).

### 17/12, environ 21 h 15 : reprise
- Inventaire des deux dossiers. Il manquait sur C: les maillages `.su2`, les configs 3D et `run_3d.sh`.
- **Décision** : tout faire dans WSL, puis copier sur C: à la fin.
- Lancement du calcul 3D sur le maillage fin. Claude l'avait lancé lui-même par erreur : il a été arrêté,
  puis relancé par l'utilisateur. → **Règle posée : l'utilisateur lance, Claude surveille.**

### 21 h 20 – 21 h 50 : le maillage fin est trop lourd
- **Constat** : 11,7 Go de RAM utilisés sur 13, 92 Mo disponibles, swap à 4 Go.
  Environ **47 s par itération**, soit plus de 3 jours pour 6 000 itérations.
- **Question : passer à `-np 8` ?** Non. Chaque processus prend environ 3 Go, et 8 processus auraient demandé 14 à 16 Go.
  Le calcul aurait swappé ou se serait fait tuer par le système (OOM). Le gain attendu était de toute façon faible
  (×1,5 à ×1,8, limité par la bande passante mémoire).
- **Question : faire le calcul sur C: ?** Non, la limite est la RAM, pas le disque.
- **Question : augmenter la RAM de WSL ?** Impossible : 15,7 Go au total, il faut en laisser à Windows.
- **Solution** : un **maillage grossier**, `aster-3d-coarse.geo` (paroi 12 mm au lieu de 7, max 220 mm au lieu de 140,
  nez 2,5 mm au lieu de 1).
  → **254 825 tétraèdres**, 49 204 nœuds, 13 Mo. Gmsh signale « 2 ill-shaped tets » (on y reviendra).
  → Environ **1 s par itération**, 3 Go de RAM.

### 21 h 55 – 22 h 03 : galères d'exploitation
1. **Arrêt inexpliqué à l'itération 83** (signal 15, SIGTERM, ni Ctrl+C ni manque de RAM).
   Cause non identifiée. → Lancement dans **tmux** à partir de là.
2. **La reprise échoue tout de suite** : `Unable to open SU2 restart file solution.dat`.
   Cause : SU2 **lit** le restart dans `SOLUTION_FILENAME` (par défaut `solution.dat`) mais **l'écrit** dans `RESTART_FILENAME`.
   Les configs 3D n'avaient pas `SOLUTION_FILENAME`.
   → Ajouté. Le **maillage fin n'aurait jamais pu reprendre** non plus. Effet de bord : la tentative ratée a écrasé l'historique CSV.

### 22 h 03 – 22 h 20 : premier plateau, et deux calculs en même temps
- Le calcul reprend correctement, mais **`rms[Rho]` plafonne vers -4,05** pendant plus de 1 000 itérations.
- **Hypothèse 1** : la config 3D était plus restrictive que la 2D, qui avait convergé
  (facteur de baisse du CFL 0,1 au lieu de 0,5, limiteur Venkatakrishnan 0,01 au lieu de 0,05).
  → Corrigé, et ajout de `HISTORY_OUTPUT= ( ITER, RMS_RES, AERO_COEFF, CFL_NUMBER )` pour voir le CFL et le CD.
- **Galère** : Ctrl+C n'avait pas arrêté l'ancien calcul, et le nouveau a été lancé en parallèle.
  **Deux calculs écrivaient dans les mêmes fichiers** (historique mélangé, restart écrasé tour à tour).
  → Ancien calcul tué par PID, résultats sauvegardés dans `results_3d_coarse_backup_20261217_2217/`, relance depuis zéro.

### 22 h 20 – 23 h 00 : le CD négatif
- Avec les nouvelles colonnes, on voit que **CD = -1,12** (alors qu'il est positif au départ, +0,005)
  et que le CFL monte jusqu'à 15. Une traînée négative est **physiquement impossible**.
- **Vérification 1 : la géométrie.** Somme des vecteurs aire de la paroi = 0, donc la paroi est fermée et ses normales cohérentes. ✅
- **Vérification 2 : le calcul de la force.** Recalcul en Python depuis `surface_flow.vtu` :
  -4 922 N, contre -4 911 N pour SU2. **SU2 calcule juste, c'est le champ de pression qui est faux.**
- **Décomposition de la force par tranche de x** :
  - nez (x < 0,2 m) : +1 094 N ;
  - corps : environ 0 ;
  - **culot (x ≥ 1,9 m) : -6 370 N**. 481 faces du culot sont à plus de 100 kPa, environ 250 kPa en moyenne.
    Un culot devrait être en **dépression**.
- **ParaView (première utilisation guidée)** :
  - ParaView sous Windows ne voit pas WSL. → Copie des `.vtu` dans `C:\Users\trist\hypersonic-preview\`.
  - Erreur `vtkADIOS2CoreImageReader` : mauvais lecteur choisi. → Choisir **XML Unstructured Grid Reader**.
  - « C'est un simple cylindre ? » : c'est le domaine de calcul. Le missile est un trou dedans, il faut une coupe (Slice, normale z).
  - Première capture colorée par Mach alors que la légende affichait « Pressure ». Il faut bien choisir le champ dans le menu.
  - **Capture du culot** : une bande à plus de 50 kPa collée au culot, et un **arc de choc derrière le corps**.
    Le haut et le bas ne sont pas symétriques à incidence nulle, ce qui montre une solution bruitée.
- **Constat** : à l'itération 4 682, le CD est figé à -1,1244 (variations de 10⁻⁵) et le **CFL est retombé à 0,1**.
  Le calcul s'est verrouillé dans un état stable mais faux.

### 23 h 03 – 23 h 10 : hypothèse « démarrage trop brutal » (v2)
- **Hypothèse 4** : le CFL monte à 15 en quelques dizaines d'itérations sur un maillage grossier, et le transitoire de démarrage
  « fige » un choc parasite.
  → Stratégie classique en deux passes : **passe 1 à l'ordre 1** (`MUSCL_FLOW= NO`, CFL max 5),
  puis **passe 2 à l'ordre 2** à partir du résultat de la passe 1. Script `run_3d_v2.sh`.
- **Résultat** : la passe 1 converge très bien (`rms[Rho]` = -6 en 124 itérations)… **avec CD = -0,756**.
  La passe 2 revient à -1,12. → **Ce n'est pas un problème de démarrage.**
- Écoulement libre vérifié dans la solution (1 328 m/s en +x, Mach 4,50, 12 112 Pa). L'orientation est bonne.
  Derrière le culot : 61 kPa, Mach 0,86.

### 23 h 10 – 23 h 16 : hypothèse « sillage » (v3)
- **Hypothèse 5** : sillage trop grossier (cellules de 220 mm pour un culot de 180 mm) et domaine coupé à 1 m derrière le corps.
- **Maillage v3** : domaine prolongé jusqu'à **x = 6 m**, boîte raffinée derrière le culot
  (`Field Box`, x de 1,95 à 3,5 m, ±0,3 m, 20 mm visés).
  → **617 704 tétraèdres**, cellules de sillage de **26 mm** en médiane. Généré en 29 s.
- **Résultat** : CD = -0,76 dès l'itération 25, **exactement comme avant**. → **Ce n'est pas le sillage.**
- **Nouvel indice** : dans la solution, **1 297 K au culot et 1 490 K le long du corps**, alors que **T0 = 1 094 K**.
  L'énergie est « fabriquée » près de la paroi.

### 23 h 16 – 23 h 20 : hypothèse « couche limite » (Euler sur v3)
- **Hypothèse 6** : le RANS (Spalart-Allmaras) sur une première maille de 12 mm (environ 100 fois trop épaisse) fausse la paroi.
- **Test décisif** : un calcul **Euler** (non visqueux, `MARKER_EULER`) sur le même maillage.
- **Résultat** : CD = -1,11. → **Ce n'est pas la viscosité.** À ce stade, plus aucune piste numérique ne restait.

### 23 h 20 : la découverte
- Indice : en Euler, **CD = -0,36 dès la première itération**. Un écoulement uniforme sur un corps fermé
  devrait donner un CD presque nul. Le problème venait donc des **conditions aux limites**.
- **Décomposition du marqueur `farfield` par zone** :

| Partie du marqueur `farfield` | Triangles |
|---|---|
| Disque amont (x = -0,5 m) | 361 |
| Disque aval (x = 6 m) | 361 |
| Cylindre latéral (r = 1,5 m) | 2 940 |
| **Sur le missile (x de 0 à 2 m, r ≤ 0,17 m)** | **26 082** |

- **Cause** : dans le script Gmsh (déjà présent dans l'`aster-3d.geo` d'origine) :
  ```gmsh
  all_surfs()  = Boundary{ Volume{v_fluid()}; };   // renvoie certains numéros NÉGATIFS (orientation)
  wall_surfs() = Surface In BoundingBox {-0.05, -0.30, -0.30, 2.05, 0.30, 0.30};
  farfield_surfs() = all_surfs();
  farfield_surfs() -= wall_surfs();                 // n'enlève pas les numéros négatifs
  ```
  88 % de la surface du missile se retrouvait **à la fois `wall` et `farfield`**. SU2 y appliquait une condition
  de champ lointain, donc **imposait l'écoulement libre à Mach 4,5 sur le corps**. Ça explique tout :
  le culot en surpression, T > T0, le CD négatif et figé, et l'insensibilité à tous les réglages.
- **Les trois maillages 3D (fin, grossier, v3) avaient ce bug.** Tous les calculs 3D d'avant sont invalides.
  Le cas 2D utilise un autre script et n'est pas concerné.
- **Correction (maillage v4)**, une seule ligne :
  ```gmsh
  all_surfs()  = Abs(Boundary{ Volume{v_fluid()}; });
  ```
  → `farfield` : **3 662 triangles**, tous sur le bord extérieur. `wall` : 29 704 triangles, inchangé.

### 23 h 22 – 23 h 44 : Euler sur le maillage v4
- Test de 40 itérations : **CD positif dès l'itération 20.**
- **Passe 1** (ordre 1) : convergée à -6 en **176 itérations**, **CD = +0,022**.
- **Passe 2** (ordre 2) : **CD = 0,0771**, figé au 5e chiffre depuis l'itération 200. Environ 1,1 s par itération.
  Mais `rms[Rho]` **oscille entre -4,2 et -5,1** au lieu de descendre vers -7, et le CFL retombe parfois à 0,1.
  → Arrêtée à l'itération 940 : le CD ne bougeait plus, et il restait environ 55 minutes pour rien.
- Contrôles sur la passe 2 : nez 30 kPa et 341 K, milieu du corps 11 kPa, 240 K, Mach 4,22, choc collé au nez
  (surpression sur l'axe à 3 mm devant la pointe). Culot à **21,6 kPa** (1,8 × p∞) et **point chaud à 1 718 K**,
  toujours au même endroit.
- **Contrôles physiques sur la passe 1** : le corps, le nez et l'écoulement libre sont corrects (voir § 7).
  **Reste un défaut au culot** : 26 kPa (2,2 × p∞) et un point à **1 790 K**, situé
  **exactement sur les 2 tétraèdres dégénérés** du maillage (qualité 0,0014, en x = 2,000 m, r = 0,090 m),
  plus 16 tétraèdres de qualité inférieure à 0,1 autour du culot.

### 23 h 45 – 0 h 00 : maillage v5, suppression des tétraèdres dégénérés
- **Diagnostic** : les 2 pires tétraèdres ont **leurs 4 nœuds sur la paroi**, en x = 1,9996 à 1,9998 m, r = 0,090 m.
  Leurs arêtes font 0,2 à 3 mm. La CAO a donc **de toutes petites faces (environ 0,2 à 0,4 mm, un micro-congé ou un
  chanfrein) sur l'arête du culot**. Le maillage doit les respecter, alors que les mailles voisines font 12 mm :
  le saut de taille produit des tétraèdres plats (« slivers »). Même chose, en moins grave, au bord de fuite
  des ailettes (x = 1,985 m, r = 0,155 m).
- **Essais :**
  - `Mesh.OptimizeNetgen = 1` → ❌ « Netgen optimizer is not compiled in this version of Gmsh ».
  - Algorithme 3D HXT (`Mesh.Algorithm3D = 10`) → ❌ mêmes tétraèdres dégénérés (qualité 0,0014). Ils viennent du maillage de surface.
  - Réparation automatique de la CAO (`HealShapes`, `OCCFixSmallEdges` / `OCCFixSmallFaces`, tolérance 0,5 et 1 mm)
    → ❌ casse la géométrie (« Impossible to mesh periodic surface », « Could not fix wire »), volume non maillable.
  - **Raffinement progressif autour des courbes du culot** (champ `Distance` sur les courbes
    x ∈ [1,98 ; 2,01] m, taille 2 mm près de l'arête jusqu'à 220 mm à 4 cm) → ✅ **« No ill-shaped tets in the mesh »**.
  - Variante à 1 mm → plus lourde (667 227 tétraèdres) et pas meilleure (qualité min 0,0084). Écartée.
- **Maillage v5** (`aster-3d-v5.geo` → `mesh_3d_v5.su2`) : **626 541 tétraèdres** (+1,4 % par rapport à v4),
  qualité min **0,012** au lieu de 0,0014, aucun tétraèdre sous 0,01. `wall` = 33 510 triangles (fermé),
  `farfield` = 3 662 (bord extérieur uniquement). Configs `mach45_3d_euler_v5_p*.cfg` et `run_3d_euler_v5.sh` testées sur 2 itérations.

### 18/12, 0 h 02 – 1 h 12 : Euler sur v5 (lancé par l'utilisateur) et vérification à 8 h 30
- **Passe 1** (ordre 1) : résidu -6 en 183 itérations, CD = 0,094.
- **Passe 2** (ordre 2) : 4 000 itérations en 70 min (environ **1,05 s par itération**). CD = **0,12446** dès l'itération 250,
  puis figé (min 0,12444, max 0,12447 sur les 1 000 dernières). Le résidu oscille entre -4,2 et -5,1 et le CFL
  saute entre 0,1 et 5 : cycle limite, le calcul ne descendra pas à -7 tel quel.
- **Ce qui s'est amélioré par rapport à v4** :
  - le pic de 1 718 K (tétraèdres dégénérés) a disparu, maximum 1 445 K ;
  - l'écoulement juste derrière le culot est enfin **en dépression** : 7,0 kPa collé au culot (0,57 × p∞),
    10 kPa dans la zone x = 2,0 à 2,3 m (contre 17 et 13 kPa en v4) ;
  - nez (30 kPa, 342 K), corps (11 kPa, 239 K, Mach 4,23) et écoulement libre identiques à v4 → solution robuste.
- **Ce qui reste faux** : 423 nœuds de paroi au-dessus de T0 = 1 094 K et des pressions de 100 à 118 kPa,
  **tous sur des arêtes vives** tournées vers l'arrière : le bord du culot (x = 2,000 m, r = 0,090 m) et les bords de fuite
  des 4 ailettes (x = 1,98 à 2,00 m, r = 0,09 à 0,17 m). Physiquement, un coin convexe en supersonique est une **détente**,
  donc une pression basse : ces valeurs sont des artefacts.
- **Diagnostic** : SU2 est un schéma « vertex-based » (inconnues aux nœuds). Sur une arête vive, le nœud du coin appartient
  à la fois à la paroi latérale et à la face du culot ; la condition de glissement Euler y utilise une normale moyenne
  à environ 45°, si bien que l'écoulement qui longe le corps « tape » dans cette normale et s'arrête partiellement.
  Preuves : (1) l'artefact existe déjà en **ordre 1** (passe 1 : 1 656 K, 494 nœuds chauds), donc ce n'est pas le limiteur ;
  (2) raffiner le coin (v5) a **réduit le pic mais augmenté le nombre de nœuds touchés** (95 → 423), signe que ce n'est
  pas un défaut de maillage.
- **Conséquence sur le CD** : ces faces en sur-pression poussent le culot vers l'avant (-162 N sur 0,003 m²).
  La force du culot passe de -270 N (v4) à -71 N (v5), mais elle reste sous-estimée. Le CD Euler de 0,1245 est donc
  une **borne basse**. L'avant-corps, lui, est fiable : 615 N, soit **CD_avant = 0,141** (v4 : 0,139).
- **Estimation du CD total** : avec la corrélation classique de pression de culot en supersonique Cp_culot ≈ -1/M² = -0,049,
  et une surface de référence égale à la surface du culot (π × 0,09² = 0,0254 m²), la traînée de culot vaut environ 0,05.
  **CD de pression ≈ 0,141 + 0,05 ≈ 0,19** (estimation, sans frottement : le frottement ajouterait environ 0,02 à 0,04).

### 18/12, 9 h 00 – 9 h 30 : livrable Euler (figures et copie sur C:)
- **Figures générées en Python, sans ParaView** : `post/make_figures.py` lit directement les VTU binaires de SU2.
  La coupe est calculée en découpant chaque tétraèdre par le plan qui contient l'axe, à 45° (entre les ailettes) :
  environ 32 000 polygones, 5 s pour les 8 figures. Avantage : figures **reproductibles** en une commande.
- Environnement isolé `~/hypersonic-flow-simulation/.venv-post` (numpy + matplotlib) pour ne pas toucher au conda `base`.
- Figures : coupes Mach, p/p∞ et température (vue d'ensemble + zoom nez + zoom culot), pression pariétale en 3D,
  Cp le long du corps, convergence (le cycle limite du résidu y est bien visible, CD plat), **CD avant / après le bug**,
  décomposition de la traînée (avant-corps simulé + culot estimé).
- Lecture des figures :
  - choc oblique attaché à la pointe, détente en fin d'ogive (Cp légèrement négatif de x = 0,4 à 0,8 m) ;
  - sillage : cœur lent (Mach < 1) et chaud (environ 1 000 K, normal : l'air y est presque arrêté, donc T proche de T0) ;
  - les bords de fuite des ailettes et le bord du culot ressortent en vert sur la vue 3D : c'est l'artefact des arêtes vives ;
  - Cp à la pointe = 0,66, loin du Cp d'arrêt théorique derrière un choc droit (environ 1,8) : la pointe (rayon 5 mm)
    est trop peu maillée pour capturer l'arrêt. À noter pour la validation (distance de choc).
- **Copié sur C:** : `results/3d_euler_v5/` (historiques, `surface_p2.vtu`, `flow_p2.vtu`), `results/figures/3d/` (8 PNG),
  `config/mach45_3d_euler_v5_p*.cfg`, `run_3d_euler_v5.sh`, `mesh/aster-3d-v5.geo` (chemin de la CAO adapté à
  `cad/aster-3d.step`, même fichier que `aster.step` côté WSL, vérifié par md5), `postprocessing/make_figures.py`.

### 18/12, vers 10 h 00 : README GitHub en anglais
- L'ancien `README.md` (guide de travail en français + modèle de README) est déplacé dans **`docs/guide-fr.md`**,
  avec ses liens corrigés. Copie de sécurité de l'original dans le scratchpad de la session (`README.md.avant_anglais`).
- Nouveau **`README.md` en anglais** : conditions de vol, géométrie 2D et 3D, résultats 3D avec un niveau de confiance
  pour chaque chiffre, limites connues (arêtes vives, culot, pointe du nez), l'histoire du bug (tableau des 6 hypothèses
  + la ligne `Abs()`), cas 2D, commandes pour relancer, organisation du dépôt, prochaines étapes, références.
  Tous les liens vers les fichiers et les figures ont été vérifiés.
- Deux corrections par rapport au modèle d'origine : le cas 2D est **laminaire** (`KIND_TURB_MODEL= NONE`), pas
  Spalart-Allmaras ; et le modèle 3D est présenté comme une CAO personnelle inspirée d'ASTER, sans données du vrai missile.
- `.gitignore` complété : `*.su2` (maillages régénérables), `*_run.cfg` (configs temporaires du script), `.venv*/`.
- Pas encore de dépôt git ni de licence (le guide proposait MIT ou Apache 2.0).

### 18/12, vers 10 h 45 : animations (GIF pour le README, MP4 pour LinkedIn)
- Question : « on ne peut pas avoir une simulation de l'écoulement en vidéo ? » Réponse : la simulation existe
  (`flow_p2.vtu` contient tout le champ 3D), mais c'est un **état stationnaire**, une image figée. Pour une vidéo
  sans nouveau calcul, on anime ce champ : c'est fidèle à la physique, puisque des particules lâchées dans un écoulement
  stationnaire suivent exactement ses lignes de courant.
- `post/make_animations.py` (numpy, scipy, matplotlib, imageio-ffmpeg ajoutés au `.venv-post`), environ 1 min de rendu :
  - **`3d-flow-particles`** : 1 500 particules transportées par le champ de vitesse calculé (Runge-Kutta 2), dans le plan à 45°.
    Ce plan est un plan de symétrie entre les ailettes, donc les particules ne le quittent jamais. Fond coloré par Mach,
    ralenti : 1 s de vidéo = 0,27 ms de vol. On voit la déviation au choc du nez et le sillage lent derrière le culot.
  - **`3d-section-sweep`** : un plan x = constante qui avance du nez au sillage, coloré par p/p∞. On y voit le choc conique
    en anneau, les ailettes en croix et le sillage en dépression.
- Premier rendu raté : particules trop nombreuses et uniformes (effet « neige »), échelle log illisible, GIF de 17 Mo.
  Corrigé : traînées (segments) au lieu de points, semis concentré près du corps, zoom, ticks lisibles, GIF de 6,3 et 2,3 Mo.
- Copié sur C: dans `results/figures/3d/` (GIF + MP4). Le GIF des particules est en tête du README.
- Piste plus tard : une **vraie simulation instationnaire** (départ impulsif, pas de temps physique dans SU2) qui montrerait
  le choc se former. Coût estimé : environ 1 à 2 h de calcul. À lancer par l'utilisateur.

### 18/12, vers 11 h 00 : vue 3D en orbite avec ParaView (pvbatch)
- ParaView 6.2.0 Windows contient `pvbatch.exe`, qu'on peut lancer **depuis WSL** avec des chemins Windows.
  Script `postprocessing/render_3d_orbit.py` (sur C:, copie dans `post/`) : paroi colorée par p/p∞ (log, « Cool to Warm »),
  lignes de courant en tubes colorées par Mach (2 rangées de 35 graines dans les plans diagonaux entre les ailettes),
  surface du choc translucide (isosurface p = 1,25 p∞), caméra en orbite autour de l'axe du missile.
  240 images 1600 × 900 en 58 s, assemblées avec ffmpeg → `3d-orbit.mp4` (4,8 Mo) et `3d-orbit.gif` (7,2 Mo).
- Galères :
  - nom de palette « Viridis (matplotlib) » inconnu en 6.2 (c'est « Viridis ») ;
  - lignes de courant invisibles : `AppendDatasets` renvoie une grille non structurée et `Tube` exige des polydata →
    `AppendGeometry` ;
  - semis en sphère = « cage » qui cachait le missile → 2 rangées dans les plans diagonaux ;
  - orbite horizontale = taille du missile qui varie trop → orbite autour de l'axe (cadrage constant) ;
  - la 1re image était recadrée par ParaView (premier rendu = recentrage automatique) → un `Render()` avant la boucle ;
  - le symbole ∞ ne s'affiche pas dans la police de ParaView → « p_inf ».

### 18/12, vers 11 h 30 : préparation de la simulation instationnaire (départ impulsif)
- Idée : partir de l'écoulement libre partout (le missile « apparaît » d'un coup à Mach 4,5) et avancer en **temps physique**.
  On voit alors le choc se former au nez, glisser le long du corps, puis le sillage s'établir.
- `config/mach45_3d_euler_v5_unsteady.cfg` : `TIME_DOMAIN= YES`, dual time stepping ordre 2, pas de 10 µs (l'air avance de
  13 mm par pas), 250 pas = 2,5 ms (l'air parcourt 3,3 m, assez pour traverser le missile et le proche sillage),
  25 itérations internes max avec arrêt à rms[ρ] < 10⁻⁵, MUSCL + Venkatakrishnan, sorties `flow_000NN.vtu` à chaque pas
  (pression, température, Mach, vitesse seulement, 20 Mo par fichier).
- `run_3d_euler_v5_unsteady.sh` : reprise automatique au dernier pas écrit. En ordre 2 en temps, SU2 relit les pas
  `RESTART_ITER-1` et `RESTART_ITER-2` ; le script refait donc le dernier pas, qui a pu être coupé en cours d'écriture.
- Tests (dossier temporaire) : 3 pas en 64 s, stable dès le départ impulsif (pas de NaN, 25 itérations internes au 1er pas,
  puis 8). Reprise testée : `RESTART_ITER= 2` relit bien les pas 0 et 1 et continue. Le 3e pas montre déjà le choc au nez
  (151 kPa à la pointe).
- Estimation : environ 8 à 15 itérations internes par pas × 1,1 s × 250 pas ≈ **1 h à 1 h 30**. Disque : environ 7 Go
  (volume + surface + restart à chaque pas ; 932 Go libres).

### 18/12, 11 h 29 – 11 h 54 : calcul instationnaire (lancé par l'utilisateur)
- « Exit Success » en **25 min** seulement, au lieu de 1 h à 1 h 30 estimés : le nombre d'itérations internes par pas
  est tombé de 24 (pas 0) à 5 (pas 25) puis 3 (à partir du pas 200), soit 1 120 itérations internes au total.
  Leçon : une fois l'écoulement établi, chaque pas de temps part d'une solution presque juste. Dossier : 6,7 Go.
- Évolution du CD (pression) :

  | Pas | t | CD | Ce qui se passe |
  |---|---|---|---|
  | 0 | 0,01 ms | -0,160 | départ impulsif, le culot voit encore la pression de l'écoulement libre |
  | 9 | 0,10 ms | 0,116 | le choc du nez est formé : il fait déjà l'essentiel de la traînée |
  | 174 | 1,75 ms | 0,1238 | le sillage s'est établi derrière le culot (l'air a parcouru 2,3 m) |
  | 249 | 2,50 ms | **0,12446** | **identique au calcul stationnaire (0,12446)** |

- C'est une **vérification croisée** utile : deux méthodes différentes (pseudo-temps avec CFL adaptatif contre vrai temps
  en dual time stepping) arrivent au même état. Le culot reste faux pour les deux, pour la même raison (Euler, arêtes vives).

### 18/12, vers 12 h 00 : vidéo de la mise en place de l'écoulement
- Script `post/make_startup_video.py` (copié dans `postprocessing/`) : lit les 250 `flow_NNNNN.vtu`, coupe dans le plan à 45°
  (entre les ailettes). La géométrie de la coupe (arêtes coupées, poids barycentriques sur la grille d'image) est calculée
  **une seule fois**, car le maillage ne bouge pas ; chaque image ne fait que réinterpoler les valeurs. 300 images en 1 min.
- Mise en page : moitié haute = **strioscopie numérique** |∇ρ|/ρ∞ (échelle log), moitié basse = p/p∞ (palette divergente
  centrée sur p∞), bandeau du bas = CD(t) avec la valeur stationnaire en pointillés, horloge et distance parcourue par l'air.
- Galères :
  - 1er rendu en **Mach** (palette turbo) : tout est rouge (Mach 4,2 à 4,5), le choc du nez ne se voit presque pas
    → passage à la strioscopie, le rendu classique des souffleries pour voir les chocs ;
  - la strioscopie brute montrait les **facettes du maillage** (le gradient d'une interpolation linéaire est constant par triangle)
    → lissage gaussien de 3 pixels (7,5 mm) de la densité avant dérivation, en ignorant les pixels du corps ;
  - taches gris foncé dans le fond (bruit juste au-dessus du seuil) → palette qui part de la couleur du fond, seuil à 1/m ;
  - l'étiquette du CD était coupée à gauche et l'échelle log affichait des graduations « 6×10⁰ » → marges et graduations fixées.
- Limite visible : le choc du nez s'estompe au-delà de x ≈ 0,6 m, car les mailles grossissent loin du corps (le choc est étalé
  sur plusieurs centimètres). À dire si on montre la vidéo.
- Sorties : `3d-flow-startup.mp4` (3,1 Mo, 1600×900, 12 s) et `.gif` (0,9 Mo, 800 px), dans le README (section « Flow start-up »).

### 18/12, 14 h 00 – 14 h 30 : l'utilisateur lance lui-même un calcul et visualise dans ParaView
- Config de démo `config/demo_euler_3d.cfg` (Euler v5 ordre 1, 300 itérations max) : convergé à -6 en 183 itérations.
- Galère ParaView : ouvrir le **dossier** au lieu du fichier fait planter le lecteur ADIOS2 → ouvrir `flow_demo.vtu` lui-même.
- Lignes de courant (`Stream Tracer`, graines en ligne devant le nez) puis lignes animées avec le module
  **StreamLinesRepresentation** (à charger dans *Tools → Manage Plugins*, puis *Representation → Stream Lines*).

### 18/12, 14 h 30 – 15 h 20 : RANS, maillage v6 à couches de prismes
- **Constat de départ** : sur v5, le premier nœud au-dessus de la paroi est à environ 14 mm (y+ ≈ 8 000), alors que la couche
  limite fait environ 23 mm au culot. Un RANS sur v5 est impossible, même avec des lois de paroi : il faut des prismes.
- Outil : API Python de Gmsh (`pip install gmsh` dans `.venv-post`, version 5.0), fonction `extrudeBoundaryLayer`
  sur le maillage surfacique de v5. Script `mesh/aster-3d-v6-bl.py` + module `mesh/bl_normals.py`.
- Galères, dans l'ordre :
  1. le maillage surfacique exporté sans les éléments des courbes ne peut pas être extrudé → export avec `Mesh.SaveAll` ;
  2. 1er essai (30 couches de 3 µm à 1,9 mm) : **1 237 prismes retournés**, aux pieds des strakes et des ailettes.
     Ce sont des plaques de 6 mm : dans les coins rentrants à 90°, les colonnes de prismes se croisent → couche amincie
     (×0,1) près des pieds, rampe sur 5 cm : 209 restants ;
  3. les restants étaient aux **coins à 3 faces** (pied + bord d'attaque ou de fuite) : la normale moyenne de Gmsh y est
     presque couchée sur la paroi → **normales maison** (pondérées par les angles, orientées vers l'extérieur par lancer de
     rayons, puis corrigées pour « voir » toutes les faces voisines, n·n_face ≥ 0,35) : 7 restants, tous au bord du culot ;
  4. limiter l'épaisseur sur les micro-faces de la CAO a fait **disparaître des prismes** : la première maille amincie
     (environ 10⁻⁷ m) passait sous la tolérance de fusion des nœuds de Gmsh → `Geometry.Tolerance = 1e-12` ;
  5. derniers prismes retournés au bord du culot → lissage des normales sur x > 1,95 m : **0 prisme retourné**.
- Vérification indépendante en Python sur le fichier `.su2` : chaque face intérieure est partagée par exactement 2 éléments,
  et les 37 058 faces libres sont exactement les marqueurs `wall` (33 394) et `farfield` (3 664). Maillage étanche.
- 1re version : 573 127 nœuds, 1 001 820 prismes + 386 075 tétraèdres. Test SU2 : **12,4 Go de RAM** avant même la fin de la
  1re itération (WSL en a 13). Allègement : 20 couches de 5 µm (y+ ≈ 3) à 1,1 mm, étirement 1,33, épaisseur 4,5 mm
  → **406 163 nœuds**, 667 880 prismes + 385 819 tétraèdres, qualité minimale 0,070 (au lieu de 0,036).
- Test de 40 itérations RANS SA (ordre 1) : stable, pas de NaN, résidu vers -3,1, CFL qui commence à monter vers l'itération 35.
  Mais toujours 12 Go de RAM, 3 Go de swap et **17 s par itération**.

### 18/12, 15 h 20 : découverte, SU2 ne tournait pas en parallèle
- Dans le journal du test, chaque ligne (« 406163 grid points », etc.) apparaît **4 fois**. `ldd ~/SU2/bin/SU2_CFD` :
  « not a dynamic executable » : c'est le **binaire précompilé, série, sans MPI**.
- Conséquence : `mpirun -np 4 SU2_CFD` lançait **4 copies identiques du même calcul**, chacune sur tout le maillage, qui écrivaient
  les mêmes fichiers. C'était déjà le cas pour tous les calculs précédents (Euler v5 : 4 fois « grid points » dans `run_p2.log`).
- Les résultats restent justes (chaque copie fait le calcul complet), mais la RAM était multipliée par 4 sans aucun gain de temps.
  Les temps notés (1,05 s par itération en Euler v5) sont ceux d'**un seul cœur**. README corrigé.
- Explique aussi la mesure du début « 1,89 M d'éléments = 11,7 Go » : c'était 4 × environ 3 Go. La leçon n° 8 sur le budget RAM
  est donc à diviser par 4 pour un vrai calcul parallèle.
- Pistes : lancer SU2 sur 1 seul processus (environ 3 Go, mais lent) ou **compiler SU2 avec MPI** (`mpicxx`, Open MPI 4.1.6
  et ninja sont déjà installés).

### 18/12, 15 h 25 – 15 h 45 : SU2 compilé avec MPI, maillage fin rétabli, test RANS
- Décision de l'utilisateur : compiler. Sources `v8.6.0` (GitHub) dans `~/SU2-src`, installation dans **`~/SU2-mpi`**
  (l'ancien `~/SU2` n'est pas touché) : `./meson.py setup build --prefix=$HOME/SU2-mpi -Dwith-mpi=enabled
  -Denable-tecio=false -Denable-cgns=false --buildtype=release` puis `./ninja -C build -j 10 install`.
  « Run-time dependency MPI found: YES 4.1.6 », binaire lié à `libmpi.so.40`. Quelques minutes de compilation.
- Avec la vraie RAM disponible, retour au maillage v6 fin (30 couches de 3 µm à 1,9 mm, y+ ≈ 1,7, 573 127 nœuds).
- Test de 200 itérations, 8 processus MPI (dossier temporaire) : **5,7 Go de RAM** au total (au lieu de 12,4 Go + swap),
  **1,0 à 1,5 s par itération** (au lieu de 17 s), ParMETIS découpe bien le maillage (une seule ligne « grid points »).
  Résidu de -3,2 à -4,6 en 200 itérations, CFL au maximum (10) avec une coupure passagère vers l'itération 100,
  pas de NaN. CD : 20 au départ (frottement énorme du départ impulsif sur une maille de 3 µm), puis 0,264 et en baisse.
- Ordre de grandeur attendu : traînée de pression ≈ 0,19 (Euler + culot estimé) + frottement ≈ 0,1 (Cf ≈ 0,0017 sur environ
  1,5 m² mouillés) → CD total ≈ 0,3. Le 0,26 du test est dans la bonne zone, mais pas convergé.
- Script `run_3d_rans_v6.sh` (2 passes, reprise automatique, refuse de démarrer si un SU2 tourne déjà, `NP=8` par défaut).
  Durée estimée : passe 1 ≤ 35 min, passe 2 ≤ 2 h. **À lancer par l'utilisateur.**

### 18/12, 16 h 35 – 17 h 10 : calcul RANS v6 (lancé et arrêté par l'utilisateur)
- 8 processus MPI, 1,4 s par itération, 5,7 Go. Passe 1 : résidu -6 atteint à l'itération 909 (22 min), CD 0,3218.
- Passe 2 (ordre 2) : CD stabilisé dès l'itération 150 à 250 (0,2943 → 0,2939), puis **le CFL s'effondre au minimum (0,1)**
  et le résidu cale à -5,37, alors que le solveur linéaire converge normalement (même cycle limite qu'en Euler, probablement
  le limiteur aux chocs). Arrêt par l'utilisateur à l'itération 600 sur mon conseil : à CFL 0,1 la solution n'avance plus.
- **Résultats** (intégration Python de `surface_p2.vtu` : 0,2929, à 0,3 % du CD de SU2, 0,2939) :

  | Zone | CD pression | CD frottement | Euler v5 (pression) |
  |---|---|---|---|
  | Nez (x < 0,4 m) | 0,148 | 0,012 | 0,140 |
  | Corps, strakes, ailettes | 0,017 | 0,051 | -0,024 (artefacts) |
  | Culot | **0,065** | 0 | 0,009 (faux) |
  | **Total** | **0,230** | **0,063** | **0,1245** |

  **CD total RANS = 0,294.** L'estimation d'avant (environ 0,19 de pression + environ 0,1 de frottement ≈ 0,29) tombe juste au total,
  mais avec plus de culot et moins de frottement que prévu.
- **Culot** : pression moyenne 1 043 Pa = 0,086 p∞, Cp_culot = -0,0645 (corrélation -1/M² : -0,049 ; vide total :
  -2/(γM²) = -0,0705). On est à 91 % du vide : **probablement trop bas**. Les RANS ont tendance à sous-estimer la pression de
  culot, et le sillage proche n'a que des mailles de 20 mm pour la couche de cisaillement. À confirmer par un raffinement du sillage.
- **y+ < 1 partout** (médiane 0,28 au nez, 0,11 sur le corps, max 0,90) : la paroi est bien résolue, et même un peu trop
  (l'estimation de plaque plane donnait 1,7) → on pourrait épaissir la 1re maille au prochain maillage.
- **Température de paroi (adiabatique)** : 895 K sur le corps (médiane), culot 330 à 925 K. Mais **494 nœuds au-dessus de T0**
  (jusqu'à 1 605 K), tous au **bout du nez** (x < 0,035 m) et aux **bords d'attaque des ailettes** : des points d'arrêt mal résolus.
  Les schémas décentrés (HLLC) sont connus pour mal prédire les points d'arrêt sur des mailles non alignées. Pas d'effet notable
  sur le CD, mais ces températures locales ne sont pas exploitables.

### 18/12, 17 h 15 – 17 h 45 : livrable RANS (option A, « make it work first »)
- `post/make_figures_rans.py` (copié dans `postprocessing/`) : 6 figures en 10 s, dont la comparaison Euler / RANS du culot
  (Mach et p/p∞ côte à côte), la décomposition du CD, Cp, Cf et T de paroi le long du corps, la convergence et les coupes RANS.
  Le maillage RANS mélange prismes et tétraèdres : pour la coupe, chaque prisme est découpé en 3 tétraèdres.
- Copie sur C: : scripts de maillage v6, configs RANS, `run_3d_rans_v6.sh`, historiques et `surface_p2.vtu` dans
  `results/3d_rans_v6/`. `flow_p2.vtu` (104 Mo) reste dans WSL : il dépasse la limite de 100 Mo de GitHub
  (et `*.vtu` est exclu par le `.gitignore`, auquel `*.msh` a été ajouté).
- README : nouvelle section « 3D results (RANS) » en tête des résultats, avec les réserves, l'histoire des prismes,
  celle du faux parallélisme, la compilation de SU2 avec MPI dans « How to run », et des prochaines étapes mises à jour.

### 18/12, vers 18 h 00 : licence et préparation de la publication GitHub
- Licence **MIT** choisie par l'utilisateur : fichier `LICENSE` (© 2026 Tristan Gaveau) + section « License » du README.
- Les images 2D `mach-nose-contour.png` et `pressure-contour.png` (source jusqu'ici non vérifiée) ont été regardées :
  ce sont des zooms du cas 2D sur le nez arrondi de 5 mm (choc détaché, zone d'arrêt subsonique, p max 260 kPa, cohérent
  avec la pression d'arrêt derrière un choc droit à Mach 4,5, environ 300 kPa) → ajoutées au README, section 2D.
- Contenu publiable : 58 fichiers, 45 Mo, le plus gros fait 7,4 Mo (pas besoin de Git LFS). `gh` est déjà connecté
  au compte GitHub de l'utilisateur dans WSL.
- Nom de dépôt proposé : `hypersonic-interceptor-cfd`. Sur `/mnt/c`, tous les fichiers apparaissent exécutables
  → `git config core.fileMode false`, puis bit exécutable remis seulement sur les `.sh`.

---

## 5. Bilan des essais : réussis, ratés et pourquoi

| # | Essai | Résultat | Pourquoi |
|---|---|---|---|
| 1 | Calcul 3D sur le maillage fin (1,89 M) | ❌ abandonné | RAM saturée (11,7/13 Go) et swap : 47 s par itération, plus de 3 jours |
| 2 | Passer à `-np 8` | ❌ pas fait | Demande 14 à 16 Go, au-delà des 13 Go de WSL |
| 3 | Maillage grossier (255 k) | ✅ | 1 s par itération, 3 Go de RAM (mais bug farfield hérité) |
| 4 | Reprise sur restart | ❌ puis ✅ | Il manquait `SOLUTION_FILENAME`, ajouté |
| 5 | CFL et limiteur alignés sur le cas 2D | ❌ | Ce n'était pas la cause (le CFL atteignait bien 15) |
| 6 | Vérifier la paroi (fermeture, normales) | ✅ vérif | Paroi correcte, mais le bug était dans l'autre marqueur |
| 7 | Recalcul de la force en Python | ✅ vérif | A prouvé que le champ était faux, pas le calcul de force |
| 8 | Deux passes (ordre 1 puis ordre 2) | ❌ pour le CD, ✅ comme méthode | Stratégie saine, gardée, mais pas la cause |
| 9 | Domaine allongé et sillage raffiné (v3) | ❌ pour le CD | Pas la cause, mais le raffinement du sillage est gardé |
| 10 | Euler à la place du RANS | ❌ pour le CD, ✅ comme test | A éliminé la dernière piste numérique et orienté vers les conditions aux limites |
| 11 | Décomposer `farfield` par zone | ✅ **trouvé** | 26 082 triangles sur le missile |
| 12 | `Abs(Boundary{})` → maillage v4 | ✅ | CD de -1,12 à +0,077, écoulement physique |
| 13 | Point chaud au culot sur v4 | ✅ diagnostiqué | Relié aux tétraèdres dégénérés, eux-mêmes dus à des micro-faces de la CAO |
| 14 | Optimiseur Netgen dans Gmsh | ❌ | Pas compilé dans cette version de Gmsh |
| 15 | Algorithme 3D HXT | ❌ | Les tétraèdres plats viennent de la surface, pas de l'algorithme de volume |
| 16 | Réparation de la CAO (`HealShapes`) | ❌ | Casse la géométrie, volume non maillable |
| 17 | Raffinement local autour de l'arête du culot (v5) | ✅ | Plus aucun tétraèdre dégénéré, pour +1,4 % d'éléments seulement |
| 18 | Euler sur v5 | ✅ partiel | Avant-corps fiable (CD_avant = 0,141), pic des mailles dégénérées disparu, sillage en dépression ; CD total 0,1245 |
| 20 | Figures en Python directement depuis les VTU | ✅ | Reproductibles, sans ParaView, 5 s |
| 21 | Animations (particules, coupes qui défilent) | ❌ puis ✅ | 1er rendu illisible (« neige », GIF de 17 Mo), corrigé par des traînées et un zoom |
| 22 | Vue 3D en orbite avec ParaView `pvbatch` lancé depuis WSL | ❌ puis ✅ | 5 petites galères (palette, `Tube`, semis, orbite, recadrage), puis 240 images en 58 s |
| 23 | Euler instationnaire (départ impulsif), 250 pas de 10 µs | ✅ | 25 min ; CD final = CD stationnaire (0,12446), vérification croisée |
| 24 | Vidéo de mise en place : Mach, puis strioscopie brute, puis strioscopie lissée | ❌ ❌ ✅ | Mach trop uniforme pour voir le choc ; gradient brut = facettes du maillage ; lissage gaussien |
| 25 | Prismes extrudés avec les normales de Gmsh | ❌ | 1 237 prismes retournés (coins rentrants, coins à 3 faces) |
| 26 | Amincissement aux pieds + normales maison + lissage au culot + tolérance | ✅ | 0 prisme retourné, maillage étanche vérifié |
| 27 | RANS sur v6 avec `mpirun -np 4` | ❌ | 12 Go et swap : le binaire SU2 est série, 4 copies identiques tournaient |
| 28 | SU2 compilé avec MPI, test RANS 200 itérations sur 8 processus | ✅ | 5,7 Go, 1,4 s par itération, résidu qui descend, pas de NaN |
| 29 | RANS SA sur v6, 2 passes | ✅ partiel | CD = 0,294 (pression 0,230 + frottement 0,063), culot enfin simulé (0,065) ; y+ < 1 ; mais CFL qui s'effondre en passe 2, pression de culot sans doute trop basse, points chauds > T0 au nez et aux bords d'attaque |
| 19 | Raffiner encore les arêtes vives pour corriger le culot | ❌ (constaté sur v5) | Le pic baisse mais plus de nœuds sont touchés : limite de la condition de glissement Euler aux coins, pas du maillage |

---

## 6. Leçons apprises

1. **Vérifier les données d'entrée avant de régler le solveur.** Six hypothèses numériques ont été testées avant de regarder
   la répartition des marqueurs. Un contrôle de 10 lignes de Python dès le départ aurait suffi.
2. **Un résultat insensible à tous les réglages est un indice.** Si CD = -1,12 quel que soit le CFL, l'ordre, le maillage du sillage
   ou le modèle physique, le problème n'est pas numérique.
3. **Les contrôles physiques simples sont très efficaces** : T ≤ T0, p de culot < p∞, écoulement libre à l'infini,
   CD ≈ 0 pour un écoulement uniforme à la première itération.
4. **Gmsh : `Boundary{}` renvoie des numéros signés.** Toujours utiliser `Abs()` avant de faire des opérations sur les listes de surfaces,
   et **compter les éléments de chaque marqueur** après génération (`grep MARKER_ELEMS mesh.su2`).
5. **SU2 : `RESTART_FILENAME` (écriture) ≠ `SOLUTION_FILENAME` (lecture).**
6. **Un seul calcul par dossier**, et vérifier avec `pgrep -a SU2_CFD` avant de lancer.
7. **tmux** pour les calculs longs.
8. **Budget RAM** : en 3D, compter environ 6 Go par million de tétraèdres en RANS avec 4 processus
   (mesuré : 1,89 M donne 11,7 Go). Sur 13 Go, rester sous environ 1 M d'éléments.
9. **Les « ill-shaped tets » de Gmsh ne sont pas anodins** : même deux mailles dégénérées créent un point chaud local
   et empêchent le résidu de converger.
10. **Regarder où sont les mauvaises mailles avant de chercher un remède** : ici, 4 nœuds sur 4 sur la paroi montraient
    que le problème venait de la CAO (micro-faces), pas de l'algorithme de volume. Le remède efficace était un raffinement
    progressif autour de la zone, pas une réparation automatique de la CAO.
11. **Arrêter un calcul quand la grandeur visée est convergée** : le CD était figé depuis 700 itérations, inutile d'attendre
    les 4 000.
12. **Savoir ce qu'un modèle ne peut pas donner.** Euler (sans viscosité) décrit bien l'avant-corps et les chocs,
    mais pas le culot : sans couche de cisaillement, la pression de culot dépend de la viscosité numérique, et les arêtes vives
    créent des arrêts artificiels. Il faut séparer « avant-corps simulé » et « culot » quand on donne un CD Euler.
13. **Comparer ordre 1 et ordre 2 pour localiser un défaut** : un artefact présent dans les deux vient de la géométrie ou des
    conditions aux limites, pas du limiteur.
14. **Pour montrer des chocs, tracer le gradient de densité, pas le Mach** : à Mach 4,5 un choc oblique faible ne change le Mach
    que de quelques pourcents. Mais un gradient sur un maillage de tétraèdres doit être lissé, sinon on voit le maillage.
15. **Un calcul instationnaire coûte surtout au début** : les itérations internes chutent quand l'écoulement s'établit
    (24 → 3). L'estimation faite sur les premiers pas était trop pessimiste d'un facteur 3.
16. **Vérifier que le parallélisme est réel** : un journal où chaque ligne apparaît N fois, ou `ldd` qui répond
    « not a dynamic executable », veut dire que `mpirun -np N` lance N copies du même calcul série.
17. **Prismes en coin** : avec des plaques minces (strakes, ailettes), il faut amincir la couche aux pieds et contrôler les normales
    aux coins à trois faces ; toujours compter les éléments de volume négatif et vérifier l'étanchéité.

---

## 7. Résultats chiffrés

### 7.1 Avant et après correction du bug (maillage grossier ou v3 → v4)

| Grandeur | Avant (bug farfield) | Après (v4, Euler) |
|---|---|---|
| CD | **-1,12** (figé) | **+0,0771** (passe 2, convergé) |
| Pression moyenne sur le culot | environ 250 kPa | 21,6 kPa (encore trop haute, à cause des mailles dégénérées) |
| T au milieu du corps | 1 490 K (> T0, impossible) | 240 K |
| Convergence | plateau à -4, CFL qui s'effondre à 0,1 | passe 1 à -6 en 176 itérations ; passe 2 qui oscille entre -4,2 et -5,1 |

Décomposition de la force (v4, passe 2) : nez +601 N, corps +5 N, culot -270 N, total **+337 N (CD = 0,0771)**.

### 7.1 bis v4 → v5 (Euler, passe 2)

| Grandeur | v4 | v5 | Commentaire |
|---|---|---|---|
| CD total | 0,0771 | **0,1245** | borne basse (culot) |
| Force nez (x < 0,4 m) | +601 N | +610 N | |
| Force corps et ailettes | +5 N | +5 N | |
| **CD avant-corps** | 0,139 | **0,141** | ✅ fiable, indépendant du maillage à 1,5 % |
| Force culot | -270 N | -71 N | encore faussée par les arêtes vives |
| p juste derrière le culot (x 2,00–2,03 m) | 17,0 kPa | **7,0 kPa** | ✅ enfin sous p∞ |
| T max paroi | 1 718 K | 1 445 K | > T0 = 1 094 K : artefact aux arêtes vives |
| Nœuds paroi > 1 100 K | 95 | 423 | tous sur les arêtes vives (et 6 à la pointe du nez) |
| Résidu passe 2 | -4,2 à -5,1 | -4,2 à -5,1 | cycle limite |

Décomposition de la force (v5, passe 2) : nez +610 N, corps +5 N, culot -71 N, total **+544 N (CD = 0,1245)**.
CD total estimé avec une pression de culot corrigée (Cp ≈ -1/M²) : **environ 0,19** (pression seule).

### 7.2 Contrôles sur la solution v4 (passe 1, Euler)

| Zone | p | T | Mach | Verdict |
|---|---|---|---|---|
| Écoulement libre amont | 12 112 Pa | | 4,50 | ✅ |
| Sortie du domaine (x > 2,8 m) | 11 981 Pa | | 4,27 | ✅ |
| Nez (x de 0 à 0,02 m) | 31 kPa | 376 K | 3,32 | ✅ plausible |
| Milieu du corps | 11,4 kPa | 232 K | 4,31 | ✅ |
| Face du culot | 26 kPa | jusqu'à 1 790 K | | ⚠️ mailles dégénérées |

Décomposition de la force (v4, passe 1) : nez +480 N, corps +9 N, culot -393 N, total +96 N (CD = 0,022).

### 7.3 Ordres de grandeur attendus (pour valider la suite)
- CD d'un corps élancé à Mach 4,5 : environ 0,1 à 0,5 selon la forme du nez et la traînée de culot.
  Le 0,077 (v4) était trop bas ; le 0,1245 (v5) reste une borne basse ; environ 0,19 avec un culot réaliste.
- Température d'arrêt au nez : environ 1 094 K, à ne jamais dépasser.
- Pression de culot en supersonique : inférieure à p∞ (typiquement 0,2 à 0,6 × p∞).

### 7.4 Performances mesurées

| Maillage | Éléments | RAM (4 processus) | Temps par itération |
|---|---|---|---|
| Fin | 1 888 073 | 11,7 Go (+ swap) | environ 47 s |
| Grossier | 254 825 | environ 3 Go | environ 1 s |
| v3 / v4 | 617 704 | environ 5,5 Go | environ 1,1 à 1,3 s (Euler) |
| v5 | 626 541 | non mesuré (environ 5,5 Go) | environ 1,05 s (Euler) |
| v5 instationnaire | 626 541 | | 1,3 s par itération interne (écriture des VTU comprise), 25 min pour 250 pas |

---

## 8. Inventaire des fichiers

Dossier WSL `~/hypersonic-flow-simulation` :

| Fichier / dossier | Rôle | Valide ? |
|---|---|---|
| `cad/aster.step` | CAO du missile 3D | ✅ |
| `mesh/ogive-cylinder.geo`, `mesh/mesh.su2`, `config/mach45.cfg`, `results/` | cas 2D | ✅ |
| `mesh/aster-3d.geo` → `mesh_3d.su2` | maillage fin | ❌ bug farfield (corriger `Abs()` avant de le réutiliser) |
| `mesh/aster-3d-coarse.geo` → `mesh_3d_coarse.su2` | maillage grossier | ❌ bug farfield |
| `mesh/aster-3d-v3.geo` → `mesh_3d_v3.su2` | domaine 6 m et sillage raffiné | ❌ bug farfield |
| `mesh/aster-3d-v4.geo` → `mesh_3d_v4.su2` | v3 + correction `Abs()` | ✅ (2 tétraèdres dégénérés au culot) |
| **`mesh/aster-3d-v5.geo` → `mesh_3d_v5.su2`** | **v4 + raffinement de l'arête du culot** | ✅ **maillage de référence actuel** (base pour le RANS) |
| `config/mach45_3d_euler_v4_p1.cfg`, `_p2.cfg` + `run_3d_euler_v4.sh` | Euler en 2 passes sur v4 | ✅ terminé |
| **`config/mach45_3d_euler_v5_p1.cfg`, `_p2.cfg` + `run_3d_euler_v5.sh`** | **Euler en 2 passes sur v5** | ✅ terminé (18/12, 1 h 12) |
| `config/mach45_3d_v3_p*.cfg`, `run_3d_v3.sh` | RANS en 2 passes (mais maillage v3) | à pointer vers v4 pour un futur RANS |
| **`results_3d_euler_v5/`** | **meilleur résultat Euler** (`flow_p2.vtu`, `surface_p2.vtu`, `history_p2.csv`) | ✅ (avant-corps) |
| `results_3d_euler_v4/` | résultats Euler v4 (culot faussé par les mailles dégénérées) | ⚠️ remplacé par v5 |
| `results_3d/`, `results_3d_coarse*/`, `results_3d_v2/`, `results_3d_v3/`, `results_3d_euler/` | anciens résultats | ❌ trace seulement |
| **`post/make_figures.py`** + `.venv-post/` | génère les 8 figures 3D : `.venv-post/bin/python post/make_figures.py results_3d_euler_v5 figures_3d` | ✅ |
| `figures_3d/` | les 8 PNG et les vidéos (copiés dans `results/figures/3d/` sur C:) | ✅ |
| `config/mach45_3d_euler_v5_unsteady.cfg` + `run_3d_euler_v5_unsteady.sh` | Euler instationnaire, départ impulsif | ✅ terminé (18/12, 11 h 54) |
| `results_3d_unsteady_v5/` | 250 × (`flow_`, `surface_`, `restart_`), `history_unsteady.csv` ; 6,7 Go | ✅ (historique copié sur C:) |
| `post/make_startup_video.py` | vidéo de la mise en place de l'écoulement | ✅ |
| `NOTES.md` | renvoie vers ce cahier | |

Dossier C: (OneDrive) : **`README.md` (README GitHub en anglais)**, `docs/guide-fr.md` (ancien guide en français), `CAHIER_DE_BORD.md` (**ce fichier**),
`results/figures/` (figures 2D ; `mach-nose-contour.png` et `pressure-contour.png` du 17/12 à 22 h 24,
source exacte non vérifiée).

Dossier de travail ParaView : `C:\Users\trist\hypersonic-preview\`
(copies de `flow_3d_coarse.vtu` et `surface_flow_3d_coarse.vtu` **d'avant la correction**,
et `pressure-contour.png` = vue du culot avec le bug).

---

## 9. Prochaines étapes

1. ✅ Euler v4 terminé (CD = 0,0771).
2. ✅ Euler v5 terminé (CD = 0,1245, CD avant-corps = 0,141). Culot pas fiable en Euler (arêtes vives).
   → **Décidé** : on fait le RANS (point 4) pour avoir un vrai culot.
3. Mettre `Abs()` aussi dans `aster-3d.geo`, si on veut le maillage fin.
4. **RANS : décidé, prochaine étape** (après la vue 3D ✅ et la vidéo instationnaire ✅). Ajouter des couches de prismes à la paroi (première maille de 0,1 à 0,2 mm, ratio 1,2, 20 à 30 couches),
   sinon les températures et le frottement à la paroi ne sont pas fiables.
5. ✅ Figures Euler 3D en Python (`post/make_figures.py`, copiées dans `results/figures/3d/`).
   Reste éventuellement : des vues ParaView plus « belles » pour LinkedIn. Ancienne formulation : **Figures 3D** dans ParaView (Mach, pression, température, coupe z = 0, zooms nez et culot) et figure avant / après le bug.
6. **Validation** : distance de choc au nez et température d'arrêt (comparer à 1 094 K), CD contre ordres de grandeur.
7. ✅ Résultats Euler v5 copiés sur C:, ✅ README anglais (`README.md`), guide déplacé dans `docs/guide-fr.md`.
   Reste : `git init`, choix de la licence, premier push. Ancienne formulation : ranger le dépôt, ranger le dépôt (structure du README § 7), README GitHub **en anglais**,
   avec une section « Lessons learned » qui raconte le bug.
8. Post LinkedIn à partir du § 2.

---

## 10. Aide-mémoire des commandes

```bash
# --- tmux ---
tmux new -s cfd            # nouvelle session
tmux attach -t cfd         # revenir
tmux ls                    # lister
# détacher sans arrêter : Ctrl+B puis D

# --- Lancer / reprendre (dans tmux) ---
cd ~/hypersonic-flow-simulation && ./run_3d_euler_v5.sh        # reprend tout seul
./run_3d_euler_v5.sh fresh                                     # repart de zéro (efface les résultats)

# --- Vérifier qu'un seul calcul tourne ---
pgrep -a SU2_CFD

# --- Suivre l'avancement (autre terminal) ---
# Euler : colonnes itération, rms[Rho], CFL, CD
tail -f ~/hypersonic-flow-simulation/results_3d_euler_v5/history_p1.csv | awk -F, '{print $3, $4, "CFL="$13, "CD="$15}'
# (remplacer history_p1 par history_p2 pour la passe 2)
# RANS : les colonnes sont décalées d'un cran, $14 pour le CFL et $16 pour le CD

# --- Instationnaire (depart impulsif), dans tmux ---
cd ~/hypersonic-flow-simulation && ./run_3d_euler_v5_unsteady.sh          # reprend tout seul apres Ctrl+C
# suivi : pas de temps, iterations internes, rms[Rho], CD
tail -f ~/hypersonic-flow-simulation/results_3d_unsteady_v5/history_unsteady.csv | awk -F, '{print $1, $2, $3, "CD="$14}'

# --- Vue 3D ParaView depuis WSL ---
"/mnt/c/Program Files/ParaView 6.2.0/bin/pvbatch.exe" 'postprocessing\render_3d_orbit.py' '<dossier resultats Windows>' '<dossier images Windows>' 240

# --- Maillage ---
gmsh mesh/aster-3d-v5.geo -3 -format su2 -o mesh/mesh_3d_v5.su2
grep -E "^NELEM|^NPOIN|^MARKER_TAG|^MARKER_ELEMS" mesh/mesh_3d_v5.su2   # TOUJOURS vérifier les marqueurs
# et vérifier dans la sortie de Gmsh : "No ill-shaped tets in the mesh"
```

**ParaView (Windows)**
1. Copier les `.vtu` de WSL vers `C:\Users\trist\hypersonic-preview\` (ou demander à Claude de le faire).
2. File → Open → choisir le fichier → lecteur **XML Unstructured Grid Reader** → **Apply**.
3. Filters → Alphabetical → **Slice** (Origin 0,0,0 ; Normal 0,0,1) → Apply → cacher le volume (icône œil).
4. Choisir le champ dans le menu de couleur (Pressure, Mach, Temperature, Momentum X).
   **Rescale to custom data range** pour fixer l'échelle.
5. Vue **+Z**, **Zoom to Box** sur la zone voulue, puis File → **Save Screenshot**.

**Arrêt propre** : Ctrl+C dans le terminal du calcul. Les scripts en 2 passes écrivent un restart toutes les 100 itérations.

### RANS v6 (SU2 compilé avec MPI)

```bash
# maillage v6 (prismes) : 50 s, vérifier "ALL ELEMENTS VALID"
cd ~/hypersonic-flow-simulation/mesh && ../.venv-post/bin/python aster-3d-v6-bl.py
# calcul (dans tmux) : 2 passes, reprise automatique après Ctrl+C ; NP=6 ./run_3d_rans_v6.sh pour changer le nombre de processus
cd ~/hypersonic-flow-simulation && ./run_3d_rans_v6.sh
# suivi : itération, secondes par itération, résidu rms[Rho], CFL moyen, CD (history_p2.csv pour la passe 2)
tail -f results_3d_rans_v6/history_p1.csv | awk -F, '{print "it",$3,"s/it",$4,"rms[Rho]",$6,"CFL",$20,"CD",$22}'
# vérifier que SU2 tourne vraiment en parallèle : UNE seule ligne attendue
grep -c "grid points" results_3d_rans_v6/run_p1.log
```
