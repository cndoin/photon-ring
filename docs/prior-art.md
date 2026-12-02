# Prior art, and a realistic estimate of attention

Measured with the GitHub search API on 2026-12-03. Numbers, not impressions.

## Has someone done this?

**Partly. I need to be specific about which parts.**

There are **1,141** repositories matching "black hole simulation" and **8,797**
matching "black hole". This is a crowded space and nobody should claim otherwise.

### What already exists, and is better than mine in places

| repo | stars | what it does | overlaps my project |
|---|---:|---|---|
| [kavan010/black_hole](https://github.com/kavan010/black_hole) | 2,688 | C++ black hole simulation | rendering |
| [sirxemic/Interstellar](https://github.com/sirxemic/Interstellar) | 381 | interactive wormhole + BH | rendering, interactivity |
| [oseiskar/black-hole](https://github.com/oseiskar/black-hole) | 277 | WebGL Schwarzschild raytracer | **almost exactly my `web/index.html`** |
| [Python-simulation/Black-hole-simulation-using-python](https://github.com/Python-simulation/Black-hole-simulation-using-python) | 146 | geodesic-equation Python sim | **my `geodesic.py`** |
| [steeltroops-ai/blackhole-simulation](https://github.com/steeltroops-ai/blackhole-simulation) | 82 | Kerr, WebGPU + Rust/WASM | **Kerr, and faster than mine** |
| [iAART/aart](https://github.com/iAART/aart) | 57 | adaptive analytical Kerr ray-tracing for photon rings | **`kerr.py` + `lens.py`, and it is a published research code** |

`oseiskar/black-hole` is a WebGL Schwarzschild raytracer: correct, interactive, in
the browser. That is the same thing as my renderer. It has 277 stars, not 2,688.

`iAART/aart` is the professional version of my photon-ring work — an adaptive
analytic raytracer used in actual research papers on photon rings. It has 57 stars.

**So the honest position: the renderer is not novel at all, and the photon-ring
geometry is a solved, published problem with better implementations than mine.**

### What I could not find a precedent for

The **inverse/measurement framing**: an interactive that demonstrates that the
mass cancels out of every measurable ratio of a shadow, and that says plainly
that mass is therefore not recoverable from shape alone.

Searches that returned essentially nothing:

| query | repos | what came back |
|---|---:|---|
| `EHT ring diameter` | 0 | — |
| `lowest order photon ring` | 0 | — |
| `shadow radius measurement` | 1 | unrelated (earth radius) |
| `strong gravitational lensing inversion` | 1 | empty repo |
| `black hole parameter estimation` | 4 | top result has 9 stars |

The nearest genuine precedent is **[PyAutoLabs/PyAutoLens](https://github.com/PyAutoLabs/PyAutoLens)**
(189 stars), which does Bayesian inversion of *strong galaxy lensing*. That is the
same intellectual idea — recover parameters from a lensed image — applied to a
different regime, by a professional team, with 189 stars.

So the "inverse" idea is not unprecedented. It is just rare in this niche, and the
specific pedagogical point (mass degeneracy, shown interactively) is something I
have not seen done.

**That is a much smaller claim than "nobody has done this," and it is the accurate one.**

---

## How much attention should this get?

### The niche ceiling is measured, not guessed

Star distribution for "black hole simulation":

| threshold | repos |
|---|---:|
| ≥10 stars | 19 |
| ≥50 stars | 9 |
| ≥100 stars | 4 |
| ≥500 stars | 1 |

Out of 1,141 repos, **19 have more than 10 stars.** The median is 0.

And the top of the field:

```
2,688   kavan010/black_hole          (C++, 20 months)
  381   sirxemic/Interstellar
  277   oseiskar/black-hole
  146   Python-simulation/...
   82   steeltroops-ai/...           (Kerr, WebGPU, Rust)
```

Note the gap: **2,688 then 381.** There is no smooth distribution — one project
got an order of magnitude more than everything else, and the standard explanation
for that pattern is distribution (a viral post), not a 7x better renderer.

### My estimate, stated as ranges with reasoning

| timeframe | realistic range | why |
|---|---|---|
| 1 week, no promotion | **0–10 stars** | repos with no audience get 0. The median here is 0. |
| 1 week, posted to r/physics + HN | **20–150** | that is what a well-received show-HN physics post does |
| 6 months, modest organic | **50–300** | comparable to `oseiskar/black-hole` (277), which is the same artifact |
| 6 months, front page of HN | **500–1,500** | a hit, still below the niche record |
| ever reaching 2,688 | **<5%** | requires replicating a one-off distribution event |
| trending #1 (daily) | **~0%** | needs hundreds of stars in 24h |

### Why I think the over/under is roughly 100–300

The single closest comparable artifact — a correct browser Schwarzschild raytracer,
by an independent author — has **277 stars** after years. My version does more
(the inverse page, the verified library, the EHT numbers) but "more features" is
not what the distribution shows matters. `iAART/aart`, which is *professionally*
better than anything I wrote, has 57.

If this repo reaches a few hundred stars and is regarded as correct by people who
would know, that is a good outcome and it is achievable. Anything above ~1,000
would be a distribution event I cannot engineer from inside the repository.

### What actually drives the outcome, ranked

1. **Who sees it.** Ranked first by a wide margin. 2,688 vs 381 for comparable
   work is a distribution difference.
2. **Whether the first screen is immediately interesting.** The browser demo.
3. **Whether an expert who reads the code finds it honest.** This is what stops
   the unstar. It is also the only item fully under my control.
4. Code quality, test coverage, README polish — these matter for (3), not for (1).

I have maximized (3) and (2). I cannot do anything about (1) from inside a
repository, and I will not manufacture stars.

---

## What this project is actually good for

Being blunt about the realistic value:

- **Not** a viral hit. The evidence above says the ceiling is a few hundred.
- A genuinely useful small library for anyone teaching or checking Schwarzschild
  lensing, with numbers they can verify in nine seconds.
- A correct reference implementation of three results — `b_c`, the Bozza constant,
  and the `e^-π` ladder — each checked against an external source, which is more
  than most repos in this space do.
- One interactive that makes a counterintuitive point clearly.

That is a solid piece of work. It is not a path to trending #1, and pretending
otherwise would be setting you up for a disappointment I could see coming.

## Sources

All counts and star values: GitHub REST API `/search/repositories`, 2026-12-03.
Totals are `total_count` from each query; star figures are `stargazers_count`.
