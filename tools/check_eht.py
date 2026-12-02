"""Independent check of the M87*/SgrA* shadow prediction against EHT measurements.

This is the single most compelling number the package can print, so it is worth
computing outside the CLI code to make sure the CLI is not quietly wrong.
"""

import math

G = 6.67430e-11          # m^3 kg^-1 s^-2 (CODATA 2018)
C = 2.99792458e8         # m/s (exact)
MSUN = 1.98892e30        # kg
PC = 3.0856775814913673e16   # m
UAS = 4.84813681109536e-12   # rad per microarcsecond

# b_c = 3*sqrt(3)*M in geometric units, so in physical units
#   b_c = 3*sqrt(3) * G*M/c^2       [metres]
B_C_COEFF = 3.0 * math.sqrt(3.0)


def shadow_diameter_uas(mass_msun, distance_pc):
    """Angular diameter of the shadow edge (the photon-ring / critical curve)."""
    r_g = G * mass_msun * MSUN / (C * C)     # gravitational radius, metres
    b_c = B_C_COEFF * r_g                    # metres
    theta = b_c / (distance_pc * PC)         # radians, small-angle
    return 2.0 * theta / UAS                 # microarcseconds


TARGETS = [
    # name, mass in Msun, distance in pc, measured ring diameter uas, uncertainty
    ("M87*", 6.5e9, 16.8e6, 42.0, 3.0),
    ("Sgr A*", 4.297e6, 8.277e3, 51.8, 2.3),
]

print("Schwarzschild shadow diameter vs the EHT measurement")
print()
print(f"{'target':>8} {'M [Msun]':>12} {'D':>12} {'predicted':>12} {'measured':>12} {'ratio':>8}")
for name, m, d, meas, unc in TARGETS:
    pred = shadow_diameter_uas(m, d)
    unit = "Mpc" if d > 1e5 else "kpc"
    dd = d / 1e6 if d > 1e5 else d / 1e3
    print(f"{name:>8} {m:12.3e} {dd:9.3f} {unit} {pred:12.2f} {meas:9.1f}+-{unc:3.1f} "
          f"{pred/meas:8.4f}")

print()
print("Note on what is being compared, because it is easy to overstate:")
print("  * The EHT 'ring diameter' is the diameter of the EMISSION ring, measured")
print("    at the peak brightness, not the critical curve b_c. They differ by")
print("    roughly 10% because the emission comes from slightly outside the")
print("    photon sphere and the image is blurred by the finite resolution.")
print("  * The EHT masses are themselves derived assuming GR, so this is a")
print("    consistency check, not an independent measurement of M.")
print("  * Schwarzschild is the a=0 case. M87* is inferred to have a/M ~ 0.9,")
print("    Sgr A* maybe ~0.5, and spin shifts the diameter at the few-percent")
print("    level. The prediction above is therefore the non-spinning value.")
print()
print("So: the honest claim is 'GR with these masses and distances predicts a")
print("shadow of this size, and the measured ring is of that size'. It is NOT")
print("'we independently confirmed GR'.")
