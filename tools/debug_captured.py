import math
from photonring import geodesic as g

b = 4.0
mass = 1.0
r0 = 40.0
u = 1.0 / r0
disc = 1.0 / (b * b) - u * u * (1.0 - 2.0 * mass * u)
du = math.sqrt(disc)
print("b=%.1f  r0=%.1f  u0=%.6f  du0=%.6f" % (b, r0, u, du))
print()
print("The null condition gives (du/dphi)^2 = 1/b^2 - u^2(1-2Mu).")
print("At the start this is positive, so du/dphi = +sqrt is one branch.")
print()
print("BUT: is du/dphi > 0 the correct direction for INWARD motion?")
print("u = 1/r, so u increasing <=> r decreasing <=> moving inward. Yes.")
print()
print("So integrate forward in phi with du>0 and watch u.")
print()
u, du, phi = 1.0 / r0, du, 0.0
for step in range(12):
    u1, du1 = g._rk4(u, du, 0.005, mass)
    print("  step %2d  u=%.6f (r=%.3f)  du=%.6f" % (step, u, 1.0 / u, du))
    u, du = u1, du1

print()
print("u is %s" % ("INCREASING (correct)" if u > 1.0 / r0 else "DECREASING (wrong!)"))
print()
print("Now check the turning-point structure: for b=4 < b_c=", g.critical_impact_parameter())
print("there should be NO real turning point, so F(u)=1/b^2-u^2+2Mu^3 > 0 for all u>0.")
for uu in (0.01, 0.1, 0.25, 0.4, 0.5):
    F = 1.0 / (b * b) - uu * uu * (1.0 - 2.0 * mass * uu)
    print("   u=%.3f (r=%6.3f)  F=%+.6f" % (uu, 1.0 / uu, F))
