// =========================================================================
// Maillage 3D v5 (= v4 + raffinement de l arete du culot, plus de tetraedres plats) : base grossiere + domaine allonge (x jusqu a 6 m) + sillage raffine
// =========================================================================
SetFactory("OpenCASCADE");

// 1. Importation du solide STEP et conversion mm -> m
v_missile() = ShapeFromFile("../cad/aster-3d.step");
Dilate {{0, 0, 0}, {0.001, 0.001, 0.001}} { Volume{v_missile()}; }

// 2. Domaine fluide cylindrique (x de -0.5 m a 6.0 m, rayon 1.5 m)
Cylinder(100) = {-0.5, 0.0, 0.0, 6.5, 0.0, 0.0, 1.5, 2*Pi};

// 3. Soustraction booléenne : Domaine fluide - Missile
v_fluid() = BooleanDifference{ Volume{100}; Delete; }{ Volume{v_missile()}; Delete; };

// 4. Identification automatique des surfaces (missile vs champ lointain)
all_surfs()  = Abs(Boundary{ Volume{v_fluid()}; });   // Abs : Boundary renvoie des numeros negatifs (orientation), sinon le -= ci-dessous ne les retire pas
wall_surfs() = Surface In BoundingBox {-0.05, -0.30, -0.30, 2.05, 0.30, 0.30};

farfield_surfs() = all_surfs();
farfield_surfs() -= wall_surfs();

Physical Surface("wall")     = {wall_surfs()};
Physical Surface("farfield") = {farfield_surfs()};
Physical Volume("fluid")     = {v_fluid()};

// 5. Raffinement localisé (nez, ailettes, corps et sillage)
Mesh.MeshSizeExtendFromBoundary = 0;
Mesh.MeshSizeFromPoints = 0;
Mesh.MeshSizeFromCurvature = 8;

Field[1] = Distance;
Field[1].SurfacesList = {wall_surfs()};
Field[1].Sampling = 100;

Field[2] = Threshold;
Field[2].InField = 1;
Field[2].SizeMin = 0.0120;
Field[2].SizeMax = 0.2200;
Field[2].DistMin = 0.015;
Field[2].DistMax = 0.500;

Field[3] = Ball;
Field[3].Radius  = 0.04;
Field[3].VIn     = 0.0025;
Field[3].VOut    = 0.2200;
Field[3].XCenter = 0.0;
Field[3].YCenter = 0.0;
Field[3].ZCenter = 0.0;

Field[4] = Min;
// Sillage : boite raffinee derriere le culot (x de 1.95 a 3.5 m, |y|,|z| < 0.3 m)
Field[5] = Box;
Field[5].VIn  = 0.020;
Field[5].VOut = 0.2200;
Field[5].XMin = 1.95;
Field[5].XMax = 3.50;
Field[5].YMin = -0.30;
Field[5].YMax = 0.30;
Field[5].ZMin = -0.30;
Field[5].ZMax = 0.30;
Field[5].Thickness = 0.30;

// Arete du culot : la CAO y a de toutes petites faces (0,2 a 0,4 mm) qui creent des tetraedres plats.
// On raffine progressivement autour des courbes du culot pour eviter le saut brutal 0,2 mm -> 12 mm.
rim_curves() = Curve In BoundingBox {1.98, -0.20, -0.20, 2.01, 0.20, 0.20};
Field[6] = Distance;
Field[6].CurvesList = {rim_curves()};
Field[6].Sampling = 200;
Field[7] = Threshold;
Field[7].InField = 6;
Field[7].SizeMin = 0.002;
Field[7].SizeMax = 0.2200;
Field[7].DistMin = 0.002;
Field[7].DistMax = 0.04;

Field[4].FieldsList = {2, 3, 5, 7};
Background Field = 4;
