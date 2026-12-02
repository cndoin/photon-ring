import math
from photonring import geodesic as g

print("Cross-check: does path() reproduce the deflection that deflection() computes?")
print()
for b in (12.0, 8.0, 6.0, 5.6):
    res = g.path(b, r_max=200.0, max_half_turns=1.0)
    pts = res["points"]
    # incoming slope (from the far end, which is pts[0] side)
    (x0, y0), (x1, y1) = pts[0], pts[1]
    in_ang = math.atan2(y1 - y0, x1 - x0)
    # outgoing slope
    (xa, ya), (xb, yb) = pts[-2], pts[-1]
    out_ang = math.atan2(yb - ya, xb - xa)
    # for a ray coming in along +x at angle ~0 and leaving at out_ang, the
    # deflection is the total turning
    turned = abs(out_ang - in_ang)
    exact = g.deflection(b)
    print("b={:6.2f}  turned={:8.4f} rad  deflection()={:8.4f} rad  ratio={:.4f}".format(
        b, turned, exact, turned / exact if exact else float("nan")))

print()
print("The trajectory turns by (pi + deflection) in total when measured as the")
print("sweep angle, but the ASYMPTOTIC angle change is just the deflection.")
print()
print("incoming angle should be ~0 (horizontal), outgoing should be ~deflection")
for b in (12.0, 8.0, 6.0):
    res = g.path(b, r_max=200.0, max_half_turns=1.0)
    pts = res["points"]
    (x0, y0), (x1, y1) = pts[0], pts[1]
    in_ang = math.atan2(y1 - y0, x1 - x0)
    (xa, ya), (xb, yb) = pts[-2], pts[-1]
    out_ang = math.atan2(yb - ya, xb - xa)
    print("b={:6.2f}  in={:8.4f}  out={:8.4f}  out-in={:8.4f}  deflection()={:8.4f}".format(
        b, in_ang, out_ang, out_ang - in_ang, g.deflection(b)))
