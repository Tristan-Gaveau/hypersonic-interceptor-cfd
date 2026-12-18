// =========================================================================
// Maillage 2D Axisymétrique — Corps Ogive-Cylindre (Unités : mètres)
// =========================================================================

// Paramètres géométriques
R_tip   = 0.005;      // Rayon du nez arrondi (5 mm)
r_body  = 0.090;      // Rayon du corps cylindrique (90 mm -> D = 180 mm)
R_ogive = 0.9378;     // Rayon de courbure de l'ogive tangente
L_total = 2.000;      // Longueur totale du corps (2 000 mm)

// Raccordement tangent exact entre le nez R=5mm et l'ogive R=937.8mm
x_ogive_end = 0.39403856;
x_tan       = 0.00291467;
y_tan       = 0.00454438;

// Domaine fluide (champ lointain)
x_inlet  = -0.50;     // 0.5 m en amont du nez
x_outlet =  3.00;     // 1.0 m en aval du culot
y_far    =  1.50;     // Hauteur du domaine

// Tailles de mailles (conformes au cahier des charges)
lc_tip   = 0.0004;    // 0.4 mm au nez
lc_ogive = 0.0015;    // 1.5 mm sur l'ogive
lc_cyl   = 0.0040;    // 4.0 mm sur le cylindre
lc_far   = 0.0800;    // 80 mm au champ lointain

// --- Points du corps ---
Point(1) = {0.0,         0.0,    0, lc_tip};    // Pointe du nez
Point(2) = {R_tip,       0.0,    0, lc_tip};    // Centre du cercle du nez
Point(3) = {x_tan,       y_tan,  0, lc_tip};    // Jonction nez / ogive
Point(4) = {x_ogive_end, -0.8478,0, lc_ogive};  // Centre du cercle de l'ogive
Point(5) = {x_ogive_end, r_body, 0, lc_ogive};  // Jonction ogive / cylindre
Point(6) = {L_total,     r_body, 0, lc_cyl};    // Extrémité arrière cylindre
Point(7) = {L_total,     0.0,    0, lc_cyl};    // Centre du culot (sur l'axe)

// --- Points du domaine extérieur ---
Point(10) = {x_inlet,  0.0,   0, lc_far};
Point(11) = {x_inlet,  y_far, 0, lc_far};
Point(12) = {x_outlet, y_far, 0, lc_far};
Point(13) = {x_outlet, 0.0,   0, lc_far};

// --- Courbes ---
Circle(1) = {1, 2, 3};     // Nez arrondi
Circle(2) = {3, 4, 5};     // Ogive tangente
Line(3)   = {5, 6};        // Corps cylindrique
Line(4)   = {6, 7};        // Culot

Line(5)   = {10, 1};       // Axe de symétrie amont
Line(6)   = {7, 13};       // Axe de symétrie aval
Line(7)   = {10, 11};      // Entrée (inlet)
Line(8)   = {11, 12};      // Paroi supérieure (farfield)
Line(9)   = {12, 13};      // Sortie (outlet)

// --- Contour fermé et surface fluide ---
Curve Loop(1) = {5, 1, 2, 3, 4, 6, -9, -8, -7};
Plane Surface(1) = {1};

// --- Raffinement zone de choc détachée (en amont du nez) ---
Field[1] = Box;
Field[1].VIn  = 0.002;     // 2 mm devant le nez pour capturer le choc
Field[1].VOut = lc_far;
Field[1].XMin = -0.05;
Field[1].XMax =  0.45;
Field[1].YMin =  0.0;
Field[1].YMax =  0.25;
Field[1].Thickness = 0.30;

// --- Couche limite (Boundary Layer) le long de la paroi ---
Field[2] = BoundaryLayer;
Field[2].CurvesList = {1, 2, 3};
Field[2].Size = 0.00015;   // Première maille : 0.15 mm (y+ ~ 30-50)
Field[2].Ratio = 1.2;      // Taux de croissance
Field[2].Thickness = 0.015;// Épaisseur totale ~15 mm (~25 couches)
Field[2].Quads = 0;        // Triangles (ou 1 pour quadrangles structurés)
BoundaryLayer Field = 2;

Background Field = 1;

// --- Physical Groups pour SU2 ---
Physical Curve("wall")     = {1, 2, 3, 4};
Physical Curve("symmetry") = {5, 6};
Physical Curve("farfield") = {7, 8, 9};
Physical Surface("fluid")  = {1};
