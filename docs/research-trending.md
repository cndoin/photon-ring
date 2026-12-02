# What actually makes a science repo get stars

Measured, not guessed. Star counts pulled from the GitHub API on 2026-12-02.

## The landscape, by category

### Black hole / gravitational lensing visualisations

| repo | stars | language | what it is |
|---|---:|---|---|
| [kavan010/black_hole](https://github.com/kavan010/black_hole) | 2,688 | C++ | black hole simulation |
| [sirxemic/Interstellar](https://github.com/sirxemic/Interstellar) | 381 | JS | interactive wormhole + BH, the Interstellar look |
| [oseiskar/black-hole](https://github.com/oseiskar/black-hole) | 277 | JS | WebGL Schwarzschild simulation |
| [Python-simulation/Black-hole-simulation-using-python](https://github.com/Python-simulation/Black-hole-simulation-using-python) | 146 | Python | geodesic equation sim |

**The ceiling in this niche is ~2,700 stars, and that is the single best-executed example.**

### Physics / astronomy libraries

| repo | stars |
|---|---:|
| [Stellarium/stellarium](https://github.com/Stellarium/stellarium) | 10,220 |
| [astropy/astropy](https://github.com/astropy/astropy) | 5,441 |
| [hannorein/rebound](https://github.com/hannorein/rebound) | 1,167 |
| [gwpy/gwpy](https://github.com/gwpy/gwpy) | 383 |
| [gwastro/pycbc](https://github.com/gwastro/pycbc) | 395 |

astropy is a decade-old, institutionally-backed project used by essentially every
astronomer alive. **5,441 stars.** That is the realistic ceiling for a serious
astrophysics library.

### Interactive science explainers

| repo | stars |
|---|---:|
| [ncase/trust](https://github.com/ncase/trust) | 6,356 |
| [jackschaedler/circles-sines-signals](https://github.com/jackschaedler/circles-sines-signals) | 1,055 |

---

## What the numbers mean

The most important observation is the ordering:

```
generic physics engine   12,000 – 20,000   (Jolt, matter-js, MuJoCo)
interactive explainer     1,000 –  6,400   (trust, circles-sines-signals)
astronomy library           400 –  5,400   (astropy, rebound, gwpy)
black hole simulation        12 –  2,700   (all of them)
```

A *specific* physics topic caps out roughly an order of magnitude below a
*general-purpose* tool. Black-hole lensing specifically caps at about 2,700.

This is not about quality. `oseiskar/black-hole` is a correct WebGL Schwarzschild
raytracer and has 277 stars. It is not 20x worse than JoltPhysics; it is 20x
narrower.

### What separates the winners inside a category

Looking at what `trust` (6,356) and `Interstellar` (381) do differently — both are
interactive JS for a general audience:

1. **`trust` teaches you something you did not know and cannot learn by reading.**
   It is a game about the prisoner's dilemma. You play, you feel the mechanism, and
   afterwards you understand it. That transfer of intuition is the product.

2. **`Interstellar` shows you something beautiful you have already seen.** It
   recreates a movie. There is nothing to learn; it is a curiosity. 381 stars.

**Beauty gets a few hundred stars. Insight gets thousands.**

3. **`circles-sines-signals` (1,055)** is the closest analogue to what a physics
   package should aim for: a rigorous, correct, interactive explanation of an
   idea (Fourier), done by one person, with no institutional backing.

### What appears to be irrelevant

- README polish alone does not do it (many 5k repos have plain READMEs).
- Language does not do it (JS and C++ both appear at every level).
- Correctness does not do it (`oseiskar` is correct, 277 stars).
- Even being *novel* does not do it — there are a dozen independent BH raytracers.

### What appears to matter

- **Audience size of the topic.** Generic > specific.
- **Whether the reader leaves with a new mental model.**
- **Whether it can be experienced in the browser in under 10 seconds.** Every repo
  above 1,000 stars in the explainer category is a web page you click.
- **Distribution.** `trust` went viral on Hacker News and Twitter. Nothing in the
  repository made that happen; the author having an audience did.

---

## Honest assessment for photon-ring

### Trending #1 is not reachable

GitHub trending is ranked by stars gained in a 24-hour window. Entry into the
daily list typically needs on the order of hundreds of stars in a day, and the #1
position needs more. The all-time best project in this exact niche has 2,688
stars accumulated over roughly 20 months.

Even if photon-ring tripled the niche ceiling and became the best black hole
visualisation ever made, that is a multi-year accumulation, not a 24-hour spike.
Trending #1 requires a distribution event, and distribution is not a property of
the code.

I am stating this because the alternative — pretending a good enough README plus
a good enough renderer will reach #1 — would set up a plan that cannot work, and
then quietly blame the code when it does not.

### What is reachable

- **Best-in-class for this niche.** The niche ceiling is 2,688 and the runner-up
  is 381. There is a real gap between those two, and it is closable.
- **A project that survives expert scrutiny**, which is what makes the difference
  between stars that stick and stars that get unstarred when someone reads the code.
- **One genuinely novel interactive piece** that does not exist in any of the repos
  above.

### The specific gap worth filling

Every repo in the black-hole category is a *renderer*. They all answer "what does
it look like". None of them answers **"what can you actually learn from it"**.

photon-ring already contains the answer to the second question and it is
uncomfortable and interesting: from the shape of the shadow you can recover the
source's angular size, but **the mass cancels out of every measurable ratio**.
That is a real, counterintuitive, teachable result — and it is the opposite of
what a casual reader expects ("bigger shadow means bigger black hole").

An interactive that lets someone drag a ring source, watch the image change, and
then discover that they cannot determine the mass no matter how they measure it,
teaches a genuine lesson. That is the `trust` pattern applied to physics: the
reader leaves with a corrected mental model.

That, not more rendering polish, is the thing to build.

## Sources

All star counts: GitHub REST API, `/repos/{owner}/{repo}` and
`/search/repositories`, retrieved 2026-12-02.
