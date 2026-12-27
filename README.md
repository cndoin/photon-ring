# photon-ring

**A black hole's shadow is not a picture of the hole. It is a measurement — and
almost everything you might want to measure has cancelled out of it.**

You can see one in your browser, right now, with no install:

**[→ Open the real-time lensing renderer](https://cndoin.github.io/photon-ring/web/)**
&nbsp;·&nbsp;
**[→ Open the interactive inverse problem](https://cndoin.github.io/photon-ring/web/inverse.html)**

No dependencies. Python standard library only, 3.8+. Two hundred lines of physics,
verified against published constants.

```bash
pip install git+https://github.com/cndoin/photon-ring
photonring compare
```

```
predicted Schwarzschild shadow diameter vs the EHT ring diameter

M87*
  mass                 = 6.5e+09 M_sun
  distance             = 16.8 Mpc
  predicted diameter   = 39.6983 uas
  EHT measured         = 42.0000 +- 3.0000 uas
  deviation            = -0.77 sigma   (consistent within 1 sigma)

Sgr A*
  mass                 = 4.297e+06 M_sun
  distance             = 8.277 kpc
  predicted diameter   = 53.2673 uas
  EHT measured         = 51.8000 +- 2.3000 uas
  deviation            = +0.64 sigma   (consistent within 1 sigma)
```

Two predictions, no free parameters, both inside one sigma of an actual
interferometric measurement.

---

## Why this is not just another black hole renderer

There are a dozen of those. Every one of them answers *"what does it look like."*
This one also answers *"what can you actually learn from it"*, and the answer is
not what you would guess.

| you measure | you can recover |
|---|---|
| the pattern of image rings | the source's angular radius, to **3×10⁻¹⁴** |
| the size of the shadow | **not the mass** — it cancelled |
| the shape, if you have no distance | **not the distance** — it cancelled |

The reason is one line. Every screen radius is a **ratio** to the critical impact
parameter:

```
r_k = 1 + exp(C − θ − kπ),     C = ln[216(7 − 4√3)] − π
```

`b_c = 3√3 · GM/c²`. Scale the mass up and the distance up by the same factor, and
**every number in that expression is unchanged**. The image is identical. That is
not a limitation of the method; it is a property of the geometry, and no amount of
clever fitting removes it.

The package says so in code rather than in a footnote:

```python
>>> from photonring import inverse
>>> fit = inverse.fit_source_radius([1.0267339043, 1.0011552768, 1.0000499240])
>>> fit["source_angular_radius"]
0.08...
>>> fit["mass_recoverable"]
False
```

**[Play with this yourself →](https://cndoin.github.io/photon-ring/web/inverse.html)**
Drag the mass slider and watch the entire image refuse to change.

---

## What is verified, and against what

A test that compares code to itself passes while the physics is wrong, which is
the most expensive kind of green. Every number below is checked against something
outside this repository.

### The shadow edge

The code does not take `b_c = 3√3 M` on trust. It bisects the turning-point
equation for the largest `b` where a photon can still escape, and compares:

```
analytic   b_c = 5.196152422706632
bisection  b_c = 5.196152422706646
relative error    2.7e-15          — machine precision
```

### The strong-field divergence

Near `b_c` the deflection diverges logarithmically. Bozza (2002) gives the
coefficient and the constant in closed form. Measured:

| x = b/b_c − 1 | deflection | defl + ln x + π |
|---:|---:|---:|
| 1e−2 | 4.229662 | 2.766084 |
| 1e−3 | 6.510645 | 2.744482 |
| 1e−4 | 8.810486 | 2.741739 |
| 1e−6 | 13.415286 | **2.741368** |

`ln[216(7−4√3)] = 2.7413626138`. Six significant figures, against a constant this
code never inputs. The log coefficient comes out as exactly −1.

### The photon ring's `e^−π`

Each extra half-turn compresses the image by `e^−π = 0.0432139183`. This is
computed **three independent ways** and they agree:

| route | value | agreement |
|---|---|---|
| closed form from the lens ladder | 0.043214 | — |
| numerical: integrating the linearised orbit equation over a half turn | 0.043087 | 0.3% (finite step) |
| `wave.e_folding_per_half_orbit()` from the Lyapunov exponent | 0.043213918263772 | **exact** |

And the growth over a half orbit comes out as `cosh(π)` to a relative error of
**3.4×10⁻¹⁴** — computed by marching 314,160 RK4 steps, not by evaluating `cosh`.

### Three independent implementations agree

`metric.py` computes the same deflection for any static spherically symmetric
metric. For Schwarzschild it must reproduce the dedicated code:

| b | generic metric | dedicated Schwarzschild | rel |
|---:|---:|---:|---:|
| 6 | 1.719388310228 | 1.719388310230 | 8e−13 |
| 10 | 0.590395787606 | 0.590395787605 | 1e−12 |
| 500 | 0.008047467968 | 0.008047467968 | 7e−13 |

### Kerr reduces to Schwarzschild

At spin `a = 10⁻⁷` the shadow's deviation from a circle of radius `b_c` is
`2.00000001 × 10⁻⁷` — which is exactly `2a`, the predicted displacement. The
**shape** residual, after removing that displacement, is `2.7×10⁻¹⁵`. The
small-spin shadow is a displaced circle, not a distorted one, and the code
recovers that rather than assuming it.

---

## Mutation testing

A green suite proves nothing unless it can go red. Seven plausible single-line
errors are applied, and each must be caught:

```
[wrong coefficient in the orbit equation (2u instead of u)]      caught by 2 tests
[wrong critical impact parameter (sqrt2 instead of sqrt3)]       caught by 11
[wrong derivative at the turning point]                          caught by 1
[deflection missing the -pi (wrong zero point)]                  caught by 10
[wrong Bozza constant prefactor (16 instead of 216)]             caught by 2
[off-by-one in the winding order]                                caught by 4
[sign error in the closed-form inverse]                          caught by 5

all 7 mutations caught
```

Two of these **initially survived**, and both were real holes:

- The orbit-equation coefficient survived because every numerical test went
  through the quadrature, which never touches the ODE integrator. The entire code
  path that draws the figures was untested — a wrong spacetime would have
  rendered a pretty picture. Fixed by recovering the deflection *from the
  trajectory* and comparing it against the quadrature: two independent routes
  agreeing to `2×10⁻⁷`.
- The turning-point derivative survived because I reasoned it "could only affect
  one quadrature node" and therefore could not matter. Measured, it moves the
  answer by `7.4×10⁻⁴` near `b_c` — far above the `2×10⁻⁷` the suite already
  achieved. **The reasoning was wrong; the measurement decided it.** The false
  reasoning is recorded in `tools/mutation_check.py` so it is not repeated.

---

## Install

```bash
pip install git+https://github.com/cndoin/photon-ring
```

Or just clone it — there is nothing to install:

```bash
git clone https://github.com/cndoin/photon-ring
cd photon-ring
python -m unittest discover -s tests     # 60+ tests, no dependencies
python -m photonring check               # verify against published values
python -m photonring render              # write the SVG figures
```

## Use

```python
from photonring import geodesic, lens, inverse, kerr, metric, wave

geodesic.deflection(10.0)          # 0.5903957876 rad
geodesic.critical_impact_parameter()   # 5.196152422707
lens.image_radii(max_order=4)      # where the photon-ring images land

# what an image can tell you, and what it cannot
inverse.fit_source_radius([1.0267, 1.0012, 1.00005])

# the shadow of a spinning hole
kerr.shadow_curve(a=0.9, inclination=1.5)
kerr.shadow_asymmetry(a=0.9, inclination=1.5)

# any static spherically symmetric metric, not just Schwarzschild
metric.reissner_nordstrom(1.0, 0.5)

# where geometric optics stops being valid
wave.critical_wavelength()
```

For an inverse fit, multiple radii are indexed by image order starting at 0 (the
direct image is only a consistency diagnostic). Preserve missing orders with
`None` in Python, e.g. `fit_source_radius([r0, None, r2])`. A single supplied
radius is assumed to be winding order 1; the image order is not independently
determined. The returned `observation_orders`, `fit_anchor_order`, and
`order_assumption` make this convention explicit, fitted radii and RMS use the
same observed orders, and `observed_ratio_orders` identifies consecutive
winding pairs. A radius implying a non-positive source angle is rejected, not
clamped to a different angle. These are diagnostics of the same leading-order
strong-deflection approximation, not an exact reconstruction of the direct
image.

## Command line

```
photonring table       the numbers, as a table
photonring check       verify against published values
photonring compare     prediction vs the EHT measurement
photonring shadow      distant-observer angular size from mass and distance
photonring fit         recover a source radius from observed ring radii
photonring render      write the SVG figures
photonring bench       timing
```

Every subcommand takes `--json`. Numerical input errors (including NaN,
infinity, or an unrepresentable shadow size) produce an error object with
`"ok": false` and a nonzero exit status, not an invalid JSON success result.
Invalid source angles are rejected before any SVG output is created. Argument
syntax and usage errors with `--json` return a single error object and retain
argparse's exit code 2; normal text usage errors and help remain unchanged.

The `shadow` command uses the distant-observer small-angle approximation
`theta = b_c/D`. It requires `b_c/D << 1`, not just a finite number. Ratios
`b_c/D >= 1` are clearly outside this approximation and are rejected; smaller
ratios are **not** automatically certified accurate or valid. This command
does not calculate a finite-distance observer's shadow.

---

## What is not claimed

- **No rotating metrics in the renderer.** The browser version is Schwarzschild.
  `kerr.py` computes the spin-dependent shadow shape, but the WebGL shader does
  not integrate Kerr geodesics.
- **Geometric optics.** `wave.py` gives the leading-order correction and says
  where the approximation fails; the renderer does not apply it.
- **No thin-lens approximation in the geodesic integration.** The deflection is
  integrated exactly, so it is valid at any scattering impact parameter
  including the many-winding ones. The separate `shadow` angular-size command
  uses the distant-observer small-angle approximation stated above. Using
  the small-angle lens equation instead would put the higher orders in the wrong
  place — the single most common error in figures of this kind.
- **The EHT comparison is a consistency check, not a confirmation of GR.** The
  EHT masses are themselves inferred assuming GR. The honest statement is "GR with
  these masses and distances predicts a shadow of this size, and the measured ring
  is of that size."
- **The renderer is not novel.** [oseiskar/black-hole](https://github.com/oseiskar/black-hole)
  is the same artifact (277 stars) and
  [iAART/aart](https://github.com/iAART/aart) is the professional version of the
  photon-ring work (57 stars, used in published research). The photon-ring
  geometry is a solved, published problem.
- **Trending #1 is not achievable and this README will not pretend otherwise.**
  Of 1,141 repositories matching "black hole simulation", 19 have more than 10
  stars and 4 have more than 100. The top two are 2,688 and 381 — a 7× gap that
  code quality does not explain. See
  [`docs/prior-art.md`](docs/prior-art.md) for the survey and a realistic estimate,
  and [`docs/research-trending.md`](docs/research-trending.md) for the category
  ceilings.

---

## Files

| path | what |
|---|---|
| `photonring/geodesic.py` | orbit equation, turning points, exact deflection, path tracing |
| `photonring/lens.py` | shadow edge, image ladder, `e^−π` demagnification |
| `photonring/inverse.py` | closed-form lens inversion, what is recoverable |
| `photonring/metric.py` | any static spherically symmetric metric |
| `photonring/kerr.py` | spinning black hole shadow, spin from asymmetry |
| `photonring/wave.py` | Lyapunov exponent, where geometric optics fails |
| `photonring/render.py` | SVG figures, no script, no external font |
| `photonring/cli.py` | the command line |
| `web/index.html` | real-time WebGL2 lensing renderer, single file |
| `web/inverse.html` | interactive: what an image can and cannot determine |
| `tests/test_physics.py` | every expected value from outside the code |
| `tools/mutation_check.py` | breaks the physics on purpose |
| `tools/check_web.py` | the pages are offline-safe |

## References

- Chandrasekhar, *The Mathematical Theory of Black Holes*, ch. 3
- Bozza, *Gravitational lensing in the strong field limit*, PRD 66, 103001 (2002)
- Misner, Thorne & Wheeler, *Gravitation*, §25.6
- Bardeen, *Timelike and null geodesics in the Kerr metric* (1973)
- EHT Collaboration, ApJL 875, L1 & L6 (2019); ApJL 930, L12 (2022)

## License

MIT.
