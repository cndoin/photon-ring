# photon-ring

**What the shape of a black hole's shadow tells you, and what it does not.**

A shadow is not an outline of the hole. It is a projection of the set of photon
orbits that never come back — and the bright ring at its edge is light that has
gone *around the hole* one or more times before reaching you. Its geometry is
fixed by general relativity with no free parameters, so where those rings fall is
a test of the theory rather than a fit to it.

This package computes that geometry, draws it, and then asks the inverse
question: **given an image, what can you actually recover?** The answer is
narrower than most treatments admit, and saying so precisely is the point.

No dependencies. Python standard library only, 3.8 and up.

```bash
python -m photonring.cli check     # verify the physics against published values
python -m photonring.cli table     # the numbers
python -m photonring.cli render    # write the figures
python -m unittest discover -s tests
```

---

## The two figures

![null geodesics](docs/geodesics.svg)

A parallel bundle of photons crossing the hole. Rays with impact parameter below
`b_c = 3√3 M` are captured; the ones just above it wind around the photon sphere
at `r = 3M` before escaping. That pile-up is the ring.

![lensed image](docs/image.svg)

What the observer sees: the shadow, then the winding orders crowding its edge.
Successive orders are separated by a factor `e^-π ≈ 0.0432` — that constant is
derived below, not assumed.

---

## What is verified, and how

Every number below is checked against a source *outside this code*. A test that
compares an implementation to itself passes while the physics is wrong, which is
the most expensive kind of green.

### The shadow edge

```
b_c = 3√3 M = 5.196152422706632
```

The code does not take this on trust. `capture_threshold()` bisects the
turning-point equation

```
(du/dφ)² = 1/b² − u²(1 − 2Mu),     u = 1/r
```

to find the largest `b` for which a turning point exists at all, and the two
agree to **2.7 × 10⁻¹⁵** — machine precision.

```
$ python -m photonring.cli check
  [ok  ] b_c = 3 sqrt(3) M
         computed 5.19615242271
         expected 5.19615242271  (tol 1.0e-12)
  [ok  ] bisection on the turning-point equation
         computed 5.19615242271
         expected 5.19615242271  (tol 1.0e-11)
```

### The weak-field limit

Deflection must approach Einstein's `4M/b`. Computed:

| b | deflection | 4M/b | ratio |
|---:|---:|---:|---:|
| 25.98 | 0.1742924928 | 0.1539600718 | 1.13206 |
| 103.92 | 0.0396203835 | 0.0384900179 | 1.02937 |
| 519.62 | 0.0077419433 | 0.0076980036 | 1.00571 |
| 5196.15 | 0.0007702370 | 0.0007698004 | 1.00057 |

The ratio closes on 1 from above, with the `O(1/b)` correction general relativity
predicts.

### The strong-field limit

Near `b_c` the deflection diverges logarithmically. Bozza (2002) gives

```
defl ≈ −ln(b/b_c − 1) + ln[216(7 − 4√3)] − π
```

so `defl + ln(x) + π` should converge to `ln[216(7−4√3)] = 2.7413626138` with the
coefficient of the log **exactly −1**. Measured:

| x = b/b_c − 1 | defl | defl + ln x + π |
|---:|---:|---:|
| 1e−2 | 4.229662 | 2.766084 |
| 1e−3 | 6.510645 | 2.744482 |
| 1e−4 | 8.810486 | 2.741739 |
| 1e−5 | 11.112739 | 2.741407 |
| 1e−6 | 13.415286 | **2.741368** |

Agreement to six significant figures with a published constant this code never
inputs. That is the strongest single check here, because the log coefficient and
the additive constant are both independent of the implementation.

### The photon ring's `e^-π`

An extra half-turn costs `Δφ = π`. In the strong-deflection limit
`d(defl)/d(ln b) → −1`, so `Δ(ln b) = −π`: each successive image is compressed by
`e^-π`. Measured from the computed image radii:

| order | screen radius | excess over 1 | ratio to previous |
|---:|---:|---:|---:|
| 0 | 1.6186410634 | 6.186e−01 | |
| 1 | 1.0267339043 | 2.673e−02 | |
| 2 | 1.0011552768 | 1.155e−03 | 0.043214 |
| 3 | 1.0000499240 | 4.992e−05 | 0.043214 |
| 4 | 1.0000021574 | 2.157e−06 | 0.043214 |

`e^-π = 0.04321391826`. The measured ratio is 0.043214 at every order.

---

## The inverse problem, stated honestly

This is where most write-ups overclaim, so here is the precise version.

Given an image of a thin ring source, the screen radii are

```
r_k = 1 + exp(C − θ − kπ),     C = ln[216(7 − 4√3)] − π
```

with `θ` the source's angular radius. Two things follow.

**Recoverable: the source's angular radius.** The structure is nearly rigid —
`ln(r_k − 1)` is linear in `k` with slope `−π` regardless of `θ`, so `θ` reads
off directly. Round-trip on the code's own forward map:

```
truth θ = 0.08
radii   = 1.6186410634, 1.0267339043, 1.0011552768, 1.0000499240, 1.0000021574
recovered θ = 0.079999999999997      relative error 3.2e-14
```

**Not recoverable: the absolute mass.** Screen radii are ratios to
`b_c = 3√3 M`, so `M` cancels. Scaling the mass and the source distance together
leaves every number in that table unchanged. This is the basic scale degeneracy
of lensing, and no amount of fitting removes it. `fit_source_radius()` returns
`mass_recoverable: False` and says why, rather than inventing a value:

```python
>>> from photonring import inverse
>>> fit = inverse.fit_source_radius([1.0267339043, 1.0011552768, 1.0000499240])
>>> fit["mass_recoverable"]
False
>>> fit["why_not_mass"]
'screen radii are ratios to b_c = 3*sqrt(3)*M, so M cancels; an image fixes the
 source\'s angular size, not the mass. Recovering M needs one absolute quantity.'
```

Recovering a mass needs one absolute input — a distance, a source size, or a
redshift. Real measurements have that (EHT used the known distance to M87). A
package that reported a mass from shape alone would be reporting the scale it
assumed.

**Order 0 is not part of that law.** The direct image sits where
`defl(b) = θ` on the weak-deflection branch, not the winding branch. An earlier
version of `fit_source_radius` included it in the formula and returned negative
`θ`; the fix is in the source and the reason is in the code.

---

## What is not claimed

- **No Kerr.** Spin changes the shadow's shape at the few-percent level and
  breaks the axisymmetry this package relies on for its closed form. Schwarzschild
  only.
- **Geometric optics.** The wave-optics corrections near `b_c` are not computed;
  they matter for the interference fringe inside the photon ring, not for where
  the rings fall.
- **No thin-lens approximation.** The deflection is integrated exactly, so it is
  valid at any impact parameter including the many-winding ones. Using the
  small-angle lens equation instead would put the higher orders in the wrong
  place — which is the single most common error in figures of this kind.
- **Captured rays are drawn along their asymptote**, not integrated to `r = 2M`.
  The orbit equation's `u(φ)` diverges at the horizon, and RK4 on it leaves the
  physical branch there. The vector says so; the fate (`captured`) is exact
  either way since it follows from `b < b_c`.

---

## Files

| path | what |
|---|---|
| `photonring/geodesic.py` | orbit equation, turning points, exact deflection, path tracing |
| `photonring/lens.py` | shadow edge precision, image radii, `e^-π` demagnification |
| `photonring/inverse.py` | closed-form lens inversion, source-radius recovery |
| `photonring/render.py` | the two SVGs, no script, no external font |
| `photonring/cli.py` | `table`, `check`, `render`, `fit` |
| `tests/test_physics.py` | 42 tests, every expected value from outside the code |
| `tools/mutation_check.py` | breaks the physics on purpose; all 7 mutants caught |

The test suite takes about 9 seconds:

```
$ python -m unittest discover -s tests
Ran 42 tests in 8.8s
OK
```

### Mutation testing

A green suite proves nothing unless it can go red. `tools/mutation_check.py`
applies seven plausible single-line mistakes and requires each to be caught:

```
[wrong coefficient in the orbit equation (2u instead of u)]
  caught by 2 test(s)
[wrong critical impact parameter (sqrt2 instead of sqrt3)]
  caught by 11 test(s)
[wrong derivative at the turning point]
  caught by 1 test(s)
[deflection missing the -pi (wrong zero point)]
  caught by 10 test(s)
[wrong Bozza constant prefactor (16 instead of 216)]
  caught by 2 test(s)
[off-by-one in the winding order]
  caught by 4 test(s)
[sign error in the closed-form inverse]
  caught by 5 test(s)

all 7 mutations caught
```

Two of these initially **survived**, and both were real holes rather than noise:

- The orbit-equation coefficient survived because every numerical test went
  through `deflection()`, which is a quadrature that never touches the ODE
  integrator. The entire code path that draws the figures was untested. Fixed by
  adding a test that recovers the deflection *from the trajectory* and compares it
  with the quadrature — two independent numerical routes, agreeing to `2 × 10⁻⁷`.
- The turning-point derivative survived because I reasoned it "could only affect
  one quadrature node" and therefore "could not matter." Measured, it moves the
  answer by `7.4 × 10⁻⁴` near `b_c` — far above the `2 × 10⁻⁷` the suite already
  achieved. The reasoning was wrong; the measurement decided it. Fixed by
  cross-checking Simpson against composite Gauss-Legendre, and the false reasoning
  is recorded in `tools/mutation_check.py` so it is not repeated.

The mutation script also journals its edits to disk. An earlier run was killed
mid-mutation and left a corrupted `geodesic.py` behind, because the `finally` that
restores the file never ran. Any journal left by an interrupted run is now replayed
at startup, and the tree is re-verified green before the script reports success.

---

## References

- Chandrasekhar, *The Mathematical Theory of Black Holes*, ch. 3 — the orbit
  equation and the quadrature used here.
- Bozza, *Gravitational lensing in the strong field limit*, Phys. Rev. D 66,
  103001 (2002) — the log divergence and the constant `ln[216(7−4√3)]`.
- Misner, Thorne & Wheeler, *Gravitation*, §25.6 — the weak-field expansion whose
  second-order coefficient `15π/4 − 4` the tests use.
- Event Horizon Telescope Collaboration, *First M87 Event Horizon Telescope
  Results I*, ApJL 875, L1 (2019) — the shadow measurement this geometry predicts.

## License

MIT.
