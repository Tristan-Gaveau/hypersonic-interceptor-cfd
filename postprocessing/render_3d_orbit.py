"""3D orbit animation of the Euler solution with ParaView (pvbatch), frames written as PNG.

Usage (Windows, from the project folder):
    "C:\\Program Files\\ParaView 6.2.0\\bin\\pvbatch.exe" postprocessing\\render_3d_orbit.py <results dir> <frames dir> [n_frames]
Then assemble with ffmpeg (see make_animations.py or the logbook).

Scene: wall coloured by p/p_inf, streamlines (tubes) coloured by Mach, translucent shock surface (p = 1.25 p_inf).
"""
import math
import os
import sys

from paraview.simple import (AppendGeometry, Calculator, ColorBy, Contour, CreateView, GetColorTransferFunction,
                             GetOpacityTransferFunction, GetScalarBar, Render, SaveScreenshot, Show,
                             StreamTracer, Text, Tube, XMLUnstructuredGridReader)

RES = sys.argv[1]
OUT = sys.argv[2]
N = int(sys.argv[3]) if len(sys.argv) > 3 else 180
P_INF = 12112.0
os.makedirs(OUT, exist_ok=True)

flow = XMLUnstructuredGridReader(FileName=[os.path.join(RES, "flow_p2.vtu")])
flow.PointArrayStatus = ["Mach", "Pressure", "Velocity"]
wall = XMLUnstructuredGridReader(FileName=[os.path.join(RES, "surface_p2.vtu")])
wall.PointArrayStatus = ["Pressure"]

wall_p = Calculator(Input=wall, Function="Pressure/%g" % P_INF, ResultArrayName="p_ratio")

# two rakes of seeds upstream of the nose, in the two diagonal planes between the fins
rakes = []
for sy, sz in ((1, 1), (1, -1)):
    st = StreamTracer(Input=flow, SeedType="Line")
    st.Vectors = ["POINTS", "Velocity"]
    st.SeedType.Point1 = [-0.06, -0.20 * sy, -0.20 * sz]
    st.SeedType.Point2 = [-0.06, 0.20 * sy, 0.20 * sz]
    st.SeedType.Resolution = 34
    st.MaximumStreamlineLength = 3.2
    st.IntegrationDirection = "FORWARD"
    rakes.append(st)
both = AppendGeometry(Input=rakes)
tubes = Tube(Input=both)
tubes.Radius = 0.0018
tubes.NumberofSides = 8

shock = Contour(Input=flow, ContourBy=["POINTS", "Pressure"], Isosurfaces=[1.25 * P_INF])

view = CreateView("RenderView")
view.ViewSize = [1600, 900]
view.OrientationAxesVisibility = 0
view.UseColorPaletteForBackground = 0
view.Background = [0.055, 0.067, 0.09]
try:
    view.EnableRenderOnInteraction = 0
except AttributeError:
    pass
try:
    view.UseFXAA = 1
except AttributeError:
    pass

d_wall = Show(wall_p, view)
ColorBy(d_wall, ("POINTS", "p_ratio"))
lut_p = GetColorTransferFunction("p_ratio")
lut_p.ApplyPreset("Cool to Warm", True)
lut_p.UseLogScale = 1
lut_p.RescaleTransferFunction(0.3, 6.0)
lut_p.AutomaticRescaleRangeMode = "Never"
d_wall.Specular = 0.4
bar_p = GetScalarBar(lut_p, view)
bar_p.Title = "wall p / p_inf"
bar_p.ComponentTitle = ""
bar_p.WindowLocation = "Any Location"
bar_p.Position = [0.90, 0.08]
bar_p.ScalarBarLength = 0.35
bar_p.TitleFontSize = 14
bar_p.LabelFontSize = 12
bar_p.RangeLabelFormat = "{:.1f}"
d_wall.SetScalarBarVisibility(view, True)

d_tub = Show(tubes, view)
ColorBy(d_tub, ("POINTS", "Mach"))
lut_m = GetColorTransferFunction("Mach")
lut_m.ApplyPreset("Turbo", True)
lut_m.RescaleTransferFunction(0.0, 4.6)
lut_m.AutomaticRescaleRangeMode = "Never"
bar_m = GetScalarBar(lut_m, view)
bar_m.Title = "Mach (streamlines)"
bar_m.ComponentTitle = ""
bar_m.WindowLocation = "Any Location"
bar_m.Position = [0.90, 0.55]
bar_m.ScalarBarLength = 0.35
bar_m.TitleFontSize = 14
bar_m.LabelFontSize = 12
bar_m.RangeLabelFormat = "{:.1f}"
d_tub.SetScalarBarVisibility(view, True)

d_sh = Show(shock, view)
ColorBy(d_sh, None)
d_sh.AmbientColor = d_sh.DiffuseColor = [0.75, 0.85, 1.0]
d_sh.Opacity = 0.13

title = Text(Text="Mach 4.5 at 15 km: interceptor in SU2 (3D Euler)")
dt = Show(title, view)
dt.WindowLocation = "Upper Left Corner"
dt.FontSize = 22
dt.Color = [1, 1, 1]
sub = Text(Text="Wall pressure, streamlines and nose shock surface (p = 1.25 p_inf). Steady solution, camera orbit.")
ds = Show(sub, view)
ds.WindowLocation = "Lower Left Corner"
ds.FontSize = 15
ds.Color = [0.75, 0.75, 0.75]

cam = view.GetActiveCamera()
# orbit around the missile axis, from a 3/4 front view: the framing stays the same all the way round
center = [1.0, 0.0, 0.0]
DX, R = -1.9, 1.9
Render(view)                           # the first render resets the camera: do it before positioning
for i in range(N):
    t = 2 * math.pi * i / N + math.radians(30)
    view.CameraPosition = [center[0] + DX, R * math.cos(t), R * math.sin(t)]
    view.CameraFocalPoint = center
    view.CameraViewUp = [0, -math.sin(t), math.cos(t)]
    view.CameraViewAngle = 28
    Render(view)
    SaveScreenshot(os.path.join(OUT, "frame_%04d.png" % i), view, ImageResolution=[1600, 900])
    if i % 20 == 0:
        print("frame", i, flush=True)
print("done")
