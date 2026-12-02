import math
from photonring import geodesic as g

b = 12.0
res = g.path(b, r_max=40.0, max_half_turns=1.0)
pts = res["points"]
print("b = {}  fate={}  n_points={}".format(b, res["fate"], len(pts)))
print()
print("first 12 points (incoming end):")
for i, (x, y) in enumerate(pts[:12]):
    print("  {:2d}  x={:10.4f}  y={:10.4f}  r={:9.4f}".format(
        i, x, y, math.hypot(x, y)))
print()
print("last 6 points (outgoing end):")
for i, (x, y) in enumerate(pts[-6:]):
    print("  x={:10.4f}  y={:10.4f}  r={:9.4f}".format(x, y, math.hypot(x, y)))
print()
print("NOTE: the endpoints are NOT at y=b. The path is built from periapsis")
print("outward, so the first point is wherever the -phi branch stopped, i.e. at")
print("radius r_max, not on the asymptote.")
print()
print("direction of the first segment:")
x0, y0 = pts[0]
x1, y1 = pts[1]
print("  angle = {:.3f} deg".format(math.degrees(math.atan2(y1 - y0, x1 - x0))))
print()
print("The physically meaningful check is the asymptotic height AND slope")
print("together: extrapolating the incoming straight part should give y = b.")
