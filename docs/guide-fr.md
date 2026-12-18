# Hypersonic Flow Simulation — Instructions complètes

> Guide de travail d'origine (en français). Le README du dépôt, en anglais, est [`../README.md`](../README.md).

> Simulation CFD d'un écoulement hypersonique autour d'un corps élancé ogive-cylindre — CAO, SU2, ParaView

---

## Contexte opérationnel

Analyse aérothermodynamique d'un corps élancé de type intercepteur en vol à Mach 4.5–5. Caractérisation de l'onde de choc détachée, du coefficient de traînée et de l'échauffement pariétal. Géométrie ogive tangente + corps cylindrique, représentative des véhicules aérodynamiques à haute vitesse.

**Références de validation :**
- Billig, F.S. (1967). *Shock-wave shapes around spherical- and cylindrical-nosed bodies.* Journal of Spacecraft and Rockets, 4(6), 822-823.
- Anderson, J.D. (2006). *Hypersonic and High-Temperature Gas Dynamics.* AIAA Education Series.
- Données NACA/NASA sur cônes et ogives en écoulement hypersonique.

---

## 1. Géométrie — CAO du corps élancé

### 1.1 Dimensions

Géométrie classique ogive tangente + cylindre, utilisée dans la littérature ouverte :

| Élément | Dimension |
|---------|-----------|
| Longueur totale | 2 000 mm |
| Diamètre du corps (D) | 180 mm |
| Nez | Ogive tangente, longueur 400 mm (fineness ratio ≈ 4.4) |
| Rayon de tip | 5 mm (arrondi, pas pointu — plus réaliste et plus stable numériquement) |
| Ailettes | Non modélisées (axisymétrique dans un premier temps) |

> **Pourquoi ces dimensions :** un fineness ratio L_ogive/D ≈ 2.2 est typique des corps aérodynamiques supersoniques/hypersoniques. Ça donne un bon compromis traînée/volume.

### 1.2 Outil CAO

**Option A — Logiciel CAO classique (recommandé pour un rendu pro)**
- CATIA, SolidWorks, Fusion 360 ou FreeCAD
- Créer le profil 2D (demi-section longitudinale)
- Révolution 360° pour obtenir le solide
- Exporter en .STEP

**Option B — Directement dans Gmsh**
- Profil par points + splines dans un fichier .geo
- Plus rapide, moins visuel

### 1.3 Construction du profil de l'ogive tangente

L'ogive tangente est un arc de cercle qui relie le tip au corps cylindrique :

```
Rayon de courbure de l'ogive :
R_ogive = (r² + L²) / (2·r)

Avec :
- r = rayon du corps = 90 mm
- L = longueur de l'ogive = 400 mm
- R_ogive = (90² + 400²) / (2 × 90) = 937.8 mm
```

**Dans ton logiciel CAO :**
1. Tracer l'axe de révolution (axe X)
2. Placer un point au tip : (0, 5) → rayon de tip 5 mm
3. Tracer un arc de cercle R = 937.8 mm qui relie (0, 5) à (400, 90)
4. Prolonger horizontalement de 400 mm à 2000 mm à y = 90 mm (corps cylindrique)
5. Fermer le profil par l'axe
6. Revolve 360°

### 1.4 Domaine de calcul

Le corps est fixe, l'écoulement arrive de la gauche.

| Zone | Distance |
|------|----------|
| Amont du nez | 3 × L_totale = 6 m |
| Aval (sillage) | 5 × L_totale = 10 m |
| Rayon du domaine | 10 × D = 1.8 m |

Forme : cylindre extérieur.

### 1.5 Choix 2D axisymétrique vs 3D

| | 2D Axisymétrique | 3D complet |
|---|---|---|
| Quand | Corps de révolution, incidence 0° | Avec ailettes ou angle d'attaque ≠ 0° |
| Avantage | Rapide (~10 min), validation facile | Réaliste, plus visuel |
| Maillage | ~50 000 éléments | ~2–5 millions |
| **Recommandation** | **Faire en premier** | Après validation 2D |

---

## 2. Maillage (Gmsh)

### 2.1 Installation

```bash
# Linux
sudo apt install gmsh
# macOS
brew install gmsh
# Windows : https://gmsh.info
```

### 2.2 Stratégie de maillage

**Type d'éléments :** triangles (2D) ou tétraèdres (3D)

**Raffinement par zone :**

| Zone | Taille de maille |
|------|-----------------|
| Tip du nez (R = 5 mm) | 0.3–0.5 mm |
| Surface de l'ogive | 1–2 mm |
| Surface du corps cylindrique | 3–5 mm |
| Zone de choc détachée (amont, ~2D en avant du nez) | 2 mm |
| Sillage proche (1D en aval) | 5 mm |
| Champ lointain | 50–200 mm |

**Couche limite (inflation) :**
- Première maille : 0.1–0.2 mm (vise y+ ≈ 30–50 pour wall functions)
- Taux de croissance : 1.2
- Nombre de couches : 20–30

### 2.3 Conditions de vol (pour dimensionner la couche limite)

```
Altitude : 15 km (atmosphère standard ISA)
- T∞ = 216.65 K
- P∞ = 12 112 Pa
- ρ∞ = 0.195 kg/m³
- μ∞ = 1.42e-5 Pa·s
- a∞ = 295 m/s (vitesse du son)
- V∞ = Mach 4.5 × 295 = 1 328 m/s
- Re/m = ρ·V/μ = 1.82e7 m⁻¹
```

### 2.4 Surfaces nommées (Physical Groups dans Gmsh)

| Surface | Nom | BC SU2 |
|---------|-----|--------|
| Entrée (amont) | `farfield` | MARKER_FAR |
| Sortie (aval) | `farfield` | MARKER_FAR |
| Paroi latérale domaine | `farfield` | MARKER_FAR |
| Surface du corps | `wall` | MARKER_HEATFLUX |
| Axe de symétrie (si 2D) | `symmetry` | MARKER_SYM |

> **Astuce :** regrouper toutes les surfaces lointaines sous un même Physical Group `farfield`.

### 2.5 Export au format SU2

```bash
gmsh missile.geo -2 -o mesh.su2 -format su2
```

---

## 3. Configuration SU2

### 3.1 Installation

```bash
# Via pip (le plus simple)
pip install SU2

# Ou compiler avec MPI pour le parallèle
git clone https://github.com/su2code/SU2.git
cd SU2
meson build -Dwith-mpi=enabled
ninja -C build install
```

### 3.2 Fichier de configuration

Créer `hypersonic.cfg` :

```ini
% =============================================
%  Hypersonic flow over ogive-cylinder body
% =============================================

% ----- SOLVER -----
SOLVER= NAVIER_STOKES
KIND_TURB_MODEL= SA
MATH_PROBLEM= DIRECT
RESTART_SOL= NO

% ----- FREE-STREAM (ISA 15 km, Mach 4.5) -----
MACH_NUMBER= 4.5
AOA= 0.0
SIDESLIP_ANGLE= 0.0
FREESTREAM_TEMPERATURE= 216.65
FREESTREAM_PRESSURE= 12112.0
INIT_OPTION= TD_CONDITIONS
FREESTREAM_OPTION= TEMPERATURE_FS

% ----- REFERENCE -----
REF_ORIGIN_MOMENT_X= 1.0
REF_ORIGIN_MOMENT_Y= 0.0
REF_ORIGIN_MOMENT_Z= 0.0
REF_LENGTH= 0.18
REF_AREA= 0.02545
% (REF_AREA = π × 0.09² = section frontale)

% ----- BOUNDARY CONDITIONS -----
MARKER_FAR= ( farfield )
MARKER_HEATFLUX= ( wall, 0.0 )
% (paroi adiabatique — 0 flux imposé)
MARKER_SYM= ( symmetry )

MARKER_PLOTTING= ( wall )
MARKER_MONITORING= ( wall )

% ----- NUMERICAL METHOD -----
NUM_METHOD_GRAD= WEIGHTED_LEAST_SQUARES
CFL_NUMBER= 1.0
CFL_ADAPT= YES
CFL_ADAPT_PARAM= ( 0.5, 1.5, 1.0, 100.0 )

MUSCL_FLOW= YES
SLOPE_LIMITER_FLOW= VENKATAKRISHNAN
VENKAT_LIMITER_COEFF= 0.05

% ----- SCHÉMA CONVECTIF -----
CONV_NUM_METHOD_FLOW= ROE
ENTROPY_FIX_COEFF= 0.1

% ----- CONVERGENCE -----
ITER= 10000
CONV_RESIDUAL_MINVAL= -8
CONV_FIELD= RMS_DENSITY

% ----- OUTPUT -----
OUTPUT_FILES= RESTART, PARAVIEW
VOLUME_OUTPUT= COORDINATES, SOLUTION, PRIMITIVE, RESIDUAL
SURFACE_OUTPUT= COORDINATES, SOLUTION, SKIN_FRICTION, HEAT_FLUX
OUTPUT_WRT_FREQ= 500
CONV_FILENAME= history
VOLUME_FILENAME= flow
SURFACE_FILENAME= surface_flow
RESTART_FILENAME= restart_flow

% ----- MESH -----
MESH_FILENAME= mesh.su2
MESH_FORMAT= SU2
```

### 3.3 Notes sur la configuration

**CFL :** commencer bas (1.0) car l'hypersonique est raide. Le CFL adaptatif va monter progressivement.

**Limiteur :** Venkatakrishnan avec un coeff bas (0.05) pour éviter les oscillations près du choc. Si ça diverge, baisser à 0.01.

**Paroi adiabatique vs isotherme :**
- `MARKER_HEATFLUX= ( wall, 0.0 )` → paroi adiabatique (température de paroi = température de récupération). Donne la température max que voit la structure.
- Alternative : `MARKER_ISOTHERMAL= ( wall, 300.0 )` → paroi à 300 K. Plus réaliste si le corps est refroidi. Donne le flux thermique.
- **Recommandation :** faire les deux et comparer.

---

## 4. Lancement du calcul

### 4.1 En séquentiel

```bash
SU2_CFD hypersonic.cfg
```

### 4.2 En parallèle (MPI)

```bash
# D'abord partitionner le maillage
SU2_DEF hypersonic.cfg

# Puis lancer
mpirun -np 4 SU2_CFD hypersonic.cfg
```

### 4.3 Suivi de convergence

Le fichier `history.csv` contient les résidus et coefficients à chaque itération.

Vérifier :
- **Résidus** : doivent baisser d'au moins 4–5 ordres de grandeur
- **Cd, Cl** : doivent se stabiliser
- **Pas de divergence** (NaN) → si ça diverge, baisser le CFL et/ou le Venkat coeff

Temps estimé :
- 2D axisym, 50k éléments : 5–15 min
- 3D, 2M éléments, 4 CPU : 2–6 h

---

## 5. Post-traitement ParaView

### 5.1 Ouvrir les résultats

```bash
paraview flow.vtu
# ou flow.szplt selon le format choisi
```

### 5.2 Visualisations à produire

**1. Champ de pression (Mach / nombre de Mach)**
- Colorer par `Mach` ou `Pressure`
- L'onde de choc détachée apparaît comme une discontinuité nette
- Utiliser un colormap adapté (coolwarm ou jet)
- **Screenshot obligatoire** pour le repo

**2. Champ de température**
- Colorer par `Temperature`
- La température maximale est au point d'arrêt (nez)
- T_stagnation ≈ T∞ × (1 + (γ-1)/2 × M²) ≈ 216.65 × (1 + 0.2 × 4.5²) ≈ 1 093 K
- Vérifier que la simu donne une valeur cohérente

**3. Carte d'échauffement pariétal (si isotherme)**
- Surface du corps, colorer par `Heat_Flux`
- Le max est au nez, diminue le long du corps

**4. Profil de pression le long de la paroi**
- Plot Over Line → le long de la surface du corps
- Comparer avec les corrélations analytiques (Newtonian theory pour les grandes inclinaisons)

**5. Distance de choc détachée (standoff distance)**
- Mesurer dans ParaView : distance entre le tip et le début du choc
- Comparer avec Billig (1967) :

```
Δ/R = 0.143 × exp(3.24/M²)
Avec R = rayon de nez = 5 mm, M = 4.5
Δ/R = 0.143 × exp(3.24/20.25) = 0.143 × exp(0.16) = 0.143 × 1.174 = 0.168
Δ = 0.168 × 5 = 0.84 mm
```

> Le choc détachée sera très proche du nez (~1 mm). C'est normal en hypersonique.

**6. Lignes de courant**
- Filters → Stream Tracer
- Montre le contournement du corps et le sillage

### 5.3 Export des figures

- File → Save Screenshot → PNG 1920×1080 minimum
- Utiliser un fond blanc ou noir uni (pas le fond gris par défaut)
- Ajouter une échelle de couleurs lisible

---

## 6. Études paramétriques (bonus, si le temps le permet)

### 6.1 Effet du nombre de Mach

Faire des runs à Mach 3, 4, 5, 6, 7 (changer seulement `MACH_NUMBER` dans le .cfg).

Tracer : Cd vs Mach → courbe classique en aéro haute vitesse.

### 6.2 Effet de l'angle d'attaque (3D seulement)

Runs à AOA = 0°, 5°, 10°, 15°.

Tracer : Cl et Cd vs AOA → coefficients aérodynamiques.

### 6.3 Convergence de maillage

3 maillages : grossier, moyen, fin. Montrer que les résultats convergent. C'est ce qui fait la différence entre un projet étudiant et un travail d'ingénieur.

---

## 7. Contenu du repo GitHub

```
hypersonic-flow-simulation/
├── README.md
├── docs/
│   └── technical-report.pdf
├── cad/
│   ├── ogive-cylinder.step       # CAO exportée
│   └── profile-dimensions.png    # schéma coté de la géométrie
├── mesh/
│   ├── ogive-cylinder.geo        # script Gmsh
│   ├── mesh-coarse.su2
│   ├── mesh-medium.su2
│   └── mesh-fine.su2
├── config/
│   ├── mach3.cfg
│   ├── mach45.cfg
│   ├── mach5.cfg
│   └── mach7.cfg
├── results/
│   ├── figures/
│   │   ├── mach-contour.png
│   │   ├── temperature-contour.png
│   │   ├── pressure-wall.png
│   │   ├── heatflux-wall.png
│   │   ├── shock-standoff.png
│   │   └── cd-vs-mach.png
│   └── animations/
│       └── mach-sweep.gif
├── postprocessing/
│   ├── plot_cd_vs_mach.py
│   ├── plot_wall_pressure.py
│   └── billig_correlation.py
└── validation/
    └── billig-standoff-data.csv
```

---

## 8. Template README

```markdown
# Hypersonic Flow Simulation over Ogive-Cylinder Body

> Compressible Navier-Stokes simulation at Mach 4.5 around a slender
> ogive-cylinder body using SU2, validated against Billig's shock
> standoff correlation.

## Operational Context

Aerothermal analysis of a high-speed slender body representative of
aerospace interceptor geometries — predicting shock structure,
aerodynamic loads and wall heating for thermal protection design.

## Geometry

| Parameter | Value |
|-----------|-------|
| Total length | 2 000 mm |
| Body diameter | 180 mm |
| Nose | Tangent ogive, L = 400 mm |
| Tip radius | 5 mm |
| Fineness ratio | 2.2 |

![Geometry](cad/profile-dimensions.png)

## Flow Conditions

| Parameter | Value |
|-----------|-------|
| Mach | 4.5 |
| Altitude | 15 km (ISA) |
| T∞ | 216.65 K |
| P∞ | 12 112 Pa |
| Re/m | 1.82 × 10⁷ |
| Turbulence model | Spalart-Allmaras |

## Key Results

![Mach contour](results/figures/mach-contour.png)

![Temperature field](results/figures/temperature-contour.png)

| Metric | SU2 | Billig (1967) | Error |
|--------|-----|---------------|-------|
| Shock standoff | X.XX mm | 0.84 mm | X.X% |
| Stagnation temp | XXXX K | 1 093 K (isentropic) | X.X% |

![Cd vs Mach](results/figures/cd-vs-mach.png)

## How to Run

```bash
# Generate mesh
gmsh mesh/ogive-cylinder.geo -2 -o mesh.su2

# Run simulation
SU2_CFD config/mach45.cfg

# Visualize
paraview flow.vtu
```

## References

- Billig, F.S. (1967). Shock-wave shapes around spherical- and
  cylindrical-nosed bodies. J. Spacecraft and Rockets.
- Anderson, J.D. (2006). Hypersonic and High-Temperature Gas Dynamics.
  AIAA Education Series.
```

---

## Checklist avant push

- [ ] La CAO est propre et cotée (screenshot ou schéma dans le repo)
- [ ] Le maillage est suffisamment fin au nez et dans la couche limite
- [ ] Les résidus convergent (montrer la courbe de convergence)
- [ ] Le standoff distance correspond à Billig (< 15% d'erreur)
- [ ] La température de stagnation est cohérente avec la théorie
- [ ] Les figures sont en haute résolution, fond propre
- [ ] README en anglais avec images et table de résultats
- [ ] .gitignore : exclure restart*.dat, flow*.vtu volumineux (ou utiliser Git LFS)
- [ ] Licence : MIT ou Apache 2.0

---

## 9. Cahier de bord

Le journal complet du projet (galères, essais réussis et ratés, résultats, leçons, prochaines étapes) est dans
[`CAHIER_DE_BORD.md`](../CAHIER_DE_BORD.md).
