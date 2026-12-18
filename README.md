# Hypersonic Flow Simulation: Mach 4.5 Interceptor (SU2, 2D and 3D)

CFD study of a slender body at **Mach 4.5, 15 km altitude**. It runs the whole open-source chain
(CAD → Gmsh → SU2 → Python post-processing) on a laptop.

- **2D axisymmetric** ogive-cylinder, laminar Navier–Stokes: converged to 10⁻⁸.
- **3D RANS** (Spalart–Allmaras) on a finned interceptor (ASTER-like geometry, own CAD), with 30 prism layers at the wall
  (y+ < 1): **CD = 0.294** = pressure 0.230 + skin friction 0.063. The base drag (0.065) is simulated, not estimated.
- **3D Euler** first, on the same body: forebody CD = 0.141, but no friction and a base corrupted by sharp-edge artefacts.
- The 3D run first returned a **negative drag (CD = −1.12)**. The cause turned out to be a one-line bug in the mesh
  script, not the solver (see [The bug](#the-bug-a-negative-drag-that-no-solver-setting-could-change)).

![Tracer particles in the computed Mach 4.5 flow](results/figures/3d/3d-flow-particles.gif)

*Tracer particles carried by the computed velocity field, in the symmetry plane between the fins (slow motion: 1 s of animation = 0.27 ms of flight). The flow is steady; the particles show its streamlines.*

---

## Flow conditions

| Parameter | Value |
|---|---|
| Mach | 4.5 |
| Altitude | 15 km (ISA) |
| T∞ / p∞ / ρ∞ | 216.65 K / 12 112 Pa / 0.195 kg/m³ |
| V∞ | 1 328 m/s |
| Re per metre | 1.82 × 10⁷ |
| Stagnation temperature T0 | 1 094 K (upper bound for any adiabatic solution) |
| Dynamic pressure q∞ | 171.7 kPa |
| Reference area | 0.02545 m² (body cross-section, D = 180 mm) |
| Angle of attack | 0° |

## Geometry

| | 2D case | 3D case |
|---|---|---|
| Body | Tangent ogive + cylinder | Interceptor with long strakes and 4 cruciform tail fins |
| Length | 2 000 mm | 2 000 mm |
| Body diameter | 180 mm | 180 mm (fin tip radius 170 mm) |
| Nose | Tangent ogive, L = 400 mm, tip radius 5 mm | Ogive |
| CAD | [`cad/ogive-cylinder.step`](cad/ogive-cylinder.step), [dimensions](profile-dimensions.pdf) | [`cad/aster-3d.step`](cad/aster-3d.step) |

The 3D model is my own CAD, loosely inspired by the shape of the ASTER missile. It uses no real vehicle data.

![3D orbit: wall pressure, streamlines and nose shock](results/figures/3d/3d-orbit.gif)

*ParaView render (pvbatch script): wall coloured by p/p∞, streamlines coloured by Mach, translucent nose shock surface (p = 1.25 p∞). The camera orbits the missile axis.*

---

## 3D results (RANS Spalart–Allmaras, mesh v6)

| Setting | Value |
|---|---|
| Mesh | Mesh v5 surface + **30 prism layers** (first cell 3 µm, growth 1.25, 9.7 mm in total), then tetrahedra: 1 001 820 prisms + 386 075 tetrahedra, 573 127 nodes, no inverted element ([`mesh/aster-3d-v6-bl.py`](mesh/aster-3d-v6-bl.py)) |
| Model | RANS, Spalart–Allmaras, adiabatic no-slip wall, Sutherland viscosity |
| Numerics | HLLC, implicit (FGMRES + ILU), adaptive CFL up to 10. Pass 1: 1st order to 10⁻⁶ (909 iterations). Pass 2: 2nd order (MUSCL + Venkatakrishnan), restarted from pass 1 |
| Cost | **8 MPI ranks** (SU2 compiled from source with MPI), 1.4 s per iteration, 5.7 GB of RAM, 22 min for pass 1, pass 2 stopped after 600 iterations |

| Quantity | RANS v6 | Euler v5 | Comment |
|---|---|---|---|
| Nose pressure (x < 0.4 m) | 0.148 | 0.140 | consistent (+6 %, boundary-layer displacement) |
| Body + strakes + fins, pressure | 0.017 | −0.024 | Euler value corrupted at the sharp edges |
| **Base face, pressure** | **0.065** | 0.009 | Euler base not physical; RANS mean base pressure 0.086 p∞ |
| **Skin friction** | **0.063** | — | not available in Euler |
| **Total CD** | **0.294** (SU2), 0.293 (Python integration) | 0.124 | |
| Wall y+ | median 0.28 (nose), 0.11 (body), max 0.90 | — | ✅ wall-resolved |
| Wall temperature (body, adiabatic) | about 900 K | — | ✅ below T0 = 1 094 K |

![Base flow, Euler vs RANS](results/figures/3d/3d-rans-base-comparison.png)

*The Euler solution has no shear layer: the flow turns around the base rim almost without losing energy. The RANS
solution separates at the rim, forms a low-pressure recirculation region behind the base (dark blue) and a
recompression further downstream. That base suction is what the Euler model could not give.*

![Drag breakdown, Euler vs RANS](results/figures/3d/3d-rans-drag-comparison.png)

| | |
|---|---|
| ![Wall Cp, Cf and temperature](results/figures/3d/3d-rans-wall.png) | ![RANS convergence](results/figures/3d/3d-rans-convergence.png) |

![Temperature, RANS](results/figures/3d/3d-rans-temperature-slice.png)

### Prism layers on a finned body

Gmsh's `extrudeBoundaryLayer` extrudes the wall mesh along its normals. On this geometry the first attempt gave
**1 237 inverted prisms**, and four fixes were needed (script [`mesh/aster-3d-v6-bl.py`](mesh/aster-3d-v6-bl.py),
normals in [`mesh/bl_normals.py`](mesh/bl_normals.py)):

| Problem | Where | Fix | Inverted prisms left |
|---|---|---|---|
| Prism columns cross in concave 90° corners | roots of the 6 mm strakes and fins | layer thinned to 10 % at the roots, back to 100 % over 5 cm | 209 |
| Averaged normal almost tangent to the wall | 3-face corners (root + leading or trailing edge) | own normals: angle-weighted, oriented by ray casting, then corrected until every adjacent face is "seen" (n·n_face ≥ 0.35) | 7 |
| Thinned first cells (~10⁻⁷ m) merged by Gmsh, so prisms disappeared | sub-millimetre CAD faces at the base rim | `Geometry.Tolerance = 1e-12` | 12 |
| Columns still crossing on the micro-faces | base rim | Laplacian smoothing of the normals for x > 1.95 m | **0** |

An independent Python check on the `.su2` file confirms that the mesh is watertight. Every interior face is shared by
exactly two elements, and the 37 058 free faces are exactly the `wall` and `farfield` markers.

### RANS limitations

- **Base pressure probably too low.** 0.086 p∞ is 91 % of the way to vacuum (Cp_base = −0.0645, against −1/M² = −0.049
  from the usual correlation). RANS models tend to under-predict supersonic base pressure, and the near wake has 20 mm
  cells for the shear layer. The base drag of 0.065 is therefore probably an upper bound; a refined near-wake mesh would
  test it.
- **Hot spots above T0** (up to 1 605 K on 494 nodes) at the nose tip and the fin leading edges. These are
  under-resolved stagnation points, a known weakness of upwind schemes on non-aligned meshes. They do not change the drag,
  but local wall temperatures there are not usable.
- **Pass 2 stalled.** After about 250 iterations the adaptive CFL dropped to its minimum (0.1) and the residual stayed at
  10⁻⁵·⁴. CD had already settled (0.2943 → 0.2939 between iterations 150 and 250), so the run was stopped.
- Adiabatic wall: no heat-flux prediction yet (an isothermal wall would be needed).

### A parallel run that was not parallel

The precompiled SU2 binary is serial (`ldd SU2_CFD` → "not a dynamic executable"). `mpirun -np 4` therefore started
**4 identical copies** of the same computation; every line of the log appeared 4 times. The Euler results are still
valid, because each copy ran the full case, but memory was multiplied by 4: the first RANS test used 12.4 GB and swapped.
After compiling SU2 8.6.0 with MPI, the same case runs in 5.7 GB on 8 real ranks.

---

## 3D results (Euler, mesh v5)

| Setting | Value |
|---|---|
| Mesh | 626 541 tetrahedra, minimum quality 0.012, refined near-wake box and base edge ([`mesh/aster-3d-v5.geo`](mesh/aster-3d-v5.geo)) |
| Domain | Cylinder, x from −0.5 to 6 m, radius 1.5 m |
| Solver | SU2 8.6.0, Euler, HLLC, implicit, adaptive CFL |
| Strategy | Pass 1: 1st order from freestream, residual 10⁻⁶ in 183 iterations. Pass 2: 2nd order (MUSCL + Venkatakrishnan limiter), restarted from pass 1 |
| Cost | One core of an i7-12700H laptop (WSL2, 13 GB), about 1.05 s per iteration, 70 min for pass 2 (the precompiled SU2 binary is serial: see the logbook) |

| Quantity | Value | Confidence |
|---|---|---|
| Nose pressure force (x < 0.4 m) | +610 N, CD = 0.140 | ✅ unchanged between meshes v4 and v5 (1.5 %) |
| Body + fins | +5 N, CD = 0.001 | ✅ |
| **Forebody CD** | **0.141** | ✅ |
| Base, as computed | −71 N, CD = −0.016 | ❌ corrupted by sharp-edge artefacts (see below) |
| Base, estimated (Cp_base ≈ −1/M²) | CD ≈ +0.049 | correlation, not simulated |
| **Total pressure drag** | **0.1245 computed (lower bound), ≈ 0.19 with the estimated base** | friction not included (Euler) |
| Mid-body flow (x = 1.0–1.2 m) | 11.0 kPa, 239 K, Mach 4.23 | ✅ |
| Pressure just behind the base | 7.0 kPa (0.57 p∞) | ✅ below p∞, as expected |

![Mach number, 3D Euler](results/figures/3d/3d-mach-slice.png)

![Cross-sections from nose to wake](results/figures/3d/3d-section-sweep.gif)

*Cross-sections travelling from the nose to the wake: the conical nose shock grows as a ring, the strakes and the 4 fins appear end-on, and the low-pressure wake follows the base.*

| | |
|---|---|
| ![Pressure](results/figures/3d/3d-pressure-slice.png) | ![Temperature](results/figures/3d/3d-temperature-slice.png) |
| ![Convergence](results/figures/3d/3d-convergence.png) | ![Drag breakdown](results/figures/3d/3d-drag-breakdown.png) |

![Wall Cp](results/figures/3d/3d-wall-cp.png)

### Flow start-up (unsteady run)

![Impulsive start: shocks and wake establishing](results/figures/3d/3d-flow-startup.gif)

*Unsteady Euler run from an impulsive start (the missile appears in a uniform Mach 4.5 flow), 250 steps of 10 µs,
dual time stepping (2nd order). Top half: numerical schlieren |∇ρ|; bottom half: p/p∞. The nose shock forms within
the first steps, a starting vortex leaves the base and is carried downstream, and the wake shocks settle behind it.
The far part of the nose shock fades out because the cells grow away from the body.*

| Check | Result |
|---|---|
| Drag after 0.1 ms (nose shock formed) | CD = 0.116 |
| Drag after 1.75 ms (wake established, air has travelled ≈ 2.3 m) | CD = 0.1238 |
| Drag at 2.5 ms | **CD = 0.12446, same as the steady run (0.12446)** |
| Cost | 250 steps, 3 to 24 inner iterations each, 25 min on one core, 6.7 GB of output |

The unsteady and steady solvers reach the same state, which cross-checks both. Config:
[`config/mach45_3d_euler_v5_unsteady.cfg`](config/mach45_3d_euler_v5_unsteady.cfg), history:
[`results/3d_unsteady_v5/history_unsteady.csv`](results/3d_unsteady_v5/history_unsteady.csv).

### Euler limitations

- **Sharp rear edges.** The base rim and the fin trailing edges show non-physical spots: up to 118 kPa and 1 445 K,
  which is above T0. SU2 stores the unknowns at mesh vertices. At a convex corner the slip-wall condition uses an
  averaged normal, so the oncoming flow partly stagnates against it. The artefact is already present at 1st order.
  Refining the corner lowers the peak but spreads it over more nodes, so it is a limit of the inviscid wall model,
  not of the mesh. This is also why the residual settles into a limit cycle between 10⁻⁴·² and 10⁻⁵·¹,
  while CD stays fixed to ±0.00002.
- **Base pressure.** An inviscid solution has no shear layer, so its base pressure is not reliable. The base is
  therefore reported separately from the forebody.
- **Nose tip.** Wall Cp at the tip is 0.66, against about 1.8 for stagnation behind a normal shock. The tip region
  needs more resolution before shock stand-off can be checked against Billig's correlation.
- No skin friction, no wall heat flux (Euler).

---

## The bug: a negative drag that no solver setting could change

![Before / after](results/figures/3d/3d-bug-before-after.png)

The first 3D runs converged to **CD = −1.12**, as if the air were pushing the missile forward. The base pressure
was about 20 times too high, and temperatures on the body exceeded T0. Six hypotheses were tested one at a time:

| Hypothesis | Test | Outcome |
|---|---|---|
| CFL / limiter too aggressive | Aligned on the converged 2D case | No change |
| Force sign or wall normals wrong | Recomputed the force in Python from the binary VTU | Force correct, field wrong |
| Start-up too violent | Two passes, 1st then 2nd order | No change |
| Wake too short or too coarse | Domain extended to 6 m, refined wake box | No change |
| Turbulence model / boundary layer | Euler instead of RANS SA | No change |
| **Boundary markers** | **Counted triangles per marker by location** | **26 082 of the 29 744 "farfield" triangles were on the missile** |

In Gmsh, `Boundary{ Volume{...}; }` returns **signed** surface tags. The script removed the missile surfaces from that
list by value, so the negative tags slipped through and most of the missile became a farfield boundary. The fix was one line:

```gmsh
all_surfs() = Abs(Boundary{ Volume{v_fluid()}; });
```

After the fix, CD went from −1.12 to a positive value and the flow became physical. A later mesh (v5) also removed two
degenerate tetrahedra caused by sub-millimetre CAD faces on the base edge. Lesson: when a result ignores every solver
setting, check the input data. Counting elements per boundary marker takes ten lines of Python.

The full log, including the failed attempts and why they failed, is in [`CAHIER_DE_BORD.md`](CAHIER_DE_BORD.md) (French).

---

## 2D axisymmetric case

Laminar Navier–Stokes, adiabatic wall, [`config/mach45.cfg`](config/mach45.cfg). Density residual reached 10⁻⁸
in 462 iterations.

| Mach | Temperature |
|---|---|
| ![Mach 2D](results/figures/mach-contour.png) | ![Temperature 2D](results/figures/temperature-contour.png) |
| ![Mach at the blunt nose, 2D](results/figures/mach-nose-contour.png) | ![Pressure at the blunt nose, 2D](results/figures/pressure-contour.png) |

*Bottom row: detached bow shock and subsonic stagnation region at the 5 mm nose tip (2D case).*

---

## How to run

Tested with Gmsh 4.12.1 and SU2 8.6.0 on Ubuntu 24.04 (WSL2). The Euler runs used the precompiled serial SU2 binary;
the RANS run uses SU2 compiled with MPI:

```bash
# SU2 with MPI (needs mpicxx / libopenmpi-dev and ninja); installs into ~/SU2-mpi
git clone --depth 1 --branch v8.6.0 https://github.com/su2code/SU2.git SU2-src && cd SU2-src
./meson.py setup build --prefix=$HOME/SU2-mpi -Dwith-mpi=enabled -Denable-tecio=false -Denable-cgns=false --buildtype=release
./ninja -C build -j 10 install
```

```bash
# 3D RANS: prism-layer mesh (Python gmsh API, numpy, scipy; about 50 s, prints "ALL ELEMENTS VALID"), then two passes
cd mesh && python aster-3d-v6-bl.py && cd ..
./run_3d_rans_v6.sh                     # 8 MPI ranks by default (NP=6 ./run_3d_rans_v6.sh to change)
python postprocessing/make_figures_rans.py results_3d_rans_v6 results_3d_euler_v5 figures_3d

# 3D mesh (check the Gmsh output for "No ill-shaped tets in the mesh")
gmsh mesh/aster-3d-v5.geo -3 -format su2 -o mesh/mesh_3d_v5.su2
grep -E "^MARKER_TAG|^MARKER_ELEMS" mesh/mesh_3d_v5.su2      # always check the markers

# 3D Euler run, two passes, resumes automatically after Ctrl+C (results in results_3d_euler_v5/)
./run_3d_euler_v5.sh

# Figures (numpy + matplotlib only, no ParaView needed)
python postprocessing/make_figures.py results_3d_euler_v5 figures_3d
python postprocessing/make_animations.py results_3d_euler_v5 figures_3d   # + scipy, imageio-ffmpeg
pvbatch postprocessing/render_3d_orbit.py results/3d_euler_v5 frames 240     # ParaView 6.2, then ffmpeg

# Unsteady start-up run (results in results_3d_unsteady_v5/, about 7 GB), then its video
./run_3d_euler_v5_unsteady.sh
python postprocessing/make_startup_video.py results_3d_unsteady_v5 figures_3d
```

`make_figures.py` reads SU2's binary VTU files directly. It cuts every tetrahedron with a plane through the axis
to draw the slices, and integrates the wall pressure to recompute and break down the drag.

## Repository layout

```
├── cad/                  STEP files (2D ogive-cylinder, 3D interceptor)
├── mesh/                 Gmsh scripts: aster-3d-v5.geo (tetrahedra), aster-3d-v6-bl.py + bl_normals.py (prism layers);
│                         .su2 meshes are regenerated, not stored
├── config/               SU2 configs (2D; 3D Euler pass 1, pass 2 and unsteady; 3D RANS pass 1 and pass 2)
├── run_3d_euler_v5.sh    two-pass Euler run script with restart handling
├── run_3d_euler_v5_unsteady.sh   unsteady start-up run, resumes from the last time step
├── run_3d_rans_v6.sh     two-pass RANS run script (SU2 with MPI)
├── postprocessing/       make_figures.py, make_figures_rans.py, make_animations.py, make_startup_video.py,
│                         render_3d_orbit.py (ParaView)
├── results/
│   ├── figures/          2D figures (ParaView) and 3d/ (Python figures, GIF and MP4 animations)
│   ├── 3d_euler_v5/      convergence histories (+ VTU files, not tracked)
│   ├── 3d_rans_v6/       convergence histories of the RANS run (+ wall VTU, not tracked)
│   └── 3d_unsteady_v5/   history of the unsteady run (CD per time step)
├── docs/guide-fr.md      original working guide (French)
└── CAHIER_DE_BORD.md     full project log (French)
```

## Next steps

1. **Base pressure check**: refine the near wake (shear layer, recompression) and see whether the RANS base pressure
   rises towards the correlation.
2. **Stagnation points**: refine the nose tip and the fin leading edges, and try a less dissipative scheme for heating
   (e.g. AUSM+-up or SLAU2). Then validate shock stand-off against Billig (1967) and stagnation temperature against T0.
3. Isothermal wall for heat-flux predictions; mesh convergence study (v4 → v5 already shows forebody CD within 1.5 %).
4. Thicker first cell (the measured y+ is 0.1 to 0.9 against 1.7 estimated), to reduce the mesh size.

## License

[MIT](LICENSE). The CAD models are my own and use no real vehicle data.

## References

- Billig, F. S. (1967). *Shock-wave shapes around spherical- and cylindrical-nosed bodies.* J. Spacecraft and Rockets, 4(6).
- Anderson, J. D. (2006). *Hypersonic and High-Temperature Gas Dynamics.* AIAA Education Series.
- Economon, T. D. et al. (2016). *SU2: An Open-Source Suite for Multiphysics Simulation and Design.* AIAA Journal, 54(3).
- Spalart, P. R. and Allmaras, S. R. (1992). *A one-equation turbulence model for aerodynamic flows.* AIAA Paper 92-0439.
- Geuzaine, C. and Remacle, J.-F. (2009). *Gmsh: a 3-D finite element mesh generator.* IJNME, 79(11).
