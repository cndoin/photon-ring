import math
from photonring import geodesic as g

print("captured ray b=4.0, tracing to the horizon")
print()
for r_max in (40.0, 100.0, 400.0):
    res = g.path(4.0, r_max=r_max)
    pts = res["points"]
    rs = [math.hypot(*p) for p in pts]
    print("r_max={:6.1f}  n={:4d}  r_first={:8.3f}  r_min={:8.4f}  converged={}".format(
        r_max, len(pts), rs[0], min(rs), res.get("converged")))

print()
print("The loop condition is `u < u_horizon` with u_horizon = 1/RS = 0.5.")
print("It exits when u >= 0.5, i.e. r <= 2. Starting from r=40, does it get there?")
print()
res = g.path(4.0, r_max=40.0)
rs = [math.hypot(*p) for p in res["points"]]
print("last 8 radii:", ["%.4f" % r for r in rs[-8:]])
