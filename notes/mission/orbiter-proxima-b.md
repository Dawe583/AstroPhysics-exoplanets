# Orbiter to Proxima Cen b — arrival model

**What this file is.** The trajectory work in `src/trajectory/` solves the easy
half of the problem: how to get a spacecraft from Earth to the neighbourhood of
Proxima Centauri. `search.py` finds departure dates and times of flight whose
Lambert arc lands on the star. This file asks the next question — what does it
cost to *stop*, and can it be aimed at the planet at all — and the answers are
uncomfortable in three separate ways.

**For the write-up, read `orbiter-paper-report.md` in this directory.** It is
the paper-shaped version of the same numbers, with the full input table, the
equations written out, a cross-check table, and an explicit assumptions and
unknowns section. This file is the working note; that one is the document.

Every number below is `derived` in `src/trajectory/arrival.py` from the quoted
archive values, and the module is the authority. Run it directly:

```
.venv/bin/python -m trajectory.arrival
```

---

## 1 · The headline: the arrival excess is tens of thousands of km/s

`search.py` reports $v_{\infty,\rm arr}$ — the speed left over after the fall
into **Proxima's** well. For every time of flight the solver accepts, that
number is enormous. Measured on this workspace's own solver, departures in 2026:

| time of flight | $v_{\infty,\star}$ | in $c$ | capture burn into the Hill radius |
|---|---|---|---|
| 42 yr | — | 0.1010 | **REFUSED**, above the 0.1c ceiling |
| 45 yr | 28 311 km/s | 0.0944 | 28 262 km/s |
| 50 yr | 25 482 km/s | 0.0850 | 25 433 km/s |
| 60 yr | 21 238 km/s | 0.0708 | 21 189 km/s |
| 70 yr | 18 207 km/s | 0.0607 | 18 158 km/s |

**Nothing in this workspace, and nothing that exists, delivers a 28 000 km/s
impulsive burn.** That is the finding, and it is not a modelling gap — it is the
physics of the distance divided by the flight time.

The trade is unavoidable and monotone: a slower arrival requires a longer flight,
and a longer flight is the only thing that lowers $v_\infty$. So this is the
quantitative form of the argument for low thrust, not for a bigger rocket.

### The 42 yr claim this file used to make

An earlier version of `arrival.py` set `CRUISE_DAYS = 42 * 365.25` and described
it as "the shortest flight any honest transfer can claim". **The solver refuses
it**, at 0.1011c, and it also refuses the geometric floor $d/(0.1c) = 42.44$ yr,
at 0.1001c. A real arc has to accelerate from Earth's 30 km/s to cruise speed, so
$d/t$ is a lower bound that no transfer achieves. The constant is now *derived*
from `lambert.NEWTONIAN_SPEED_LIMIT_C` and carries a 6% margin, landing at 45.0
yr where windows demonstrably solve.

---

## 2 · Proxima b's own orbital speed, and when it matters

$$\boxed{v_{\rm orb} = \sqrt{\frac{GM_\star}{a_p}} = \sqrt{\frac{G(0.1221\,M_\odot)}{0.04848\,{\rm AU}}} = 47.268\ \mathrm{km\,s^{-1}}}$$

An orbiter has to reach the **planet**, not the star, and the planet is moving.
The arrival excess at b is the difference of two vectors, and the angle between
them is unknown because the orbit's orientation is masked — so the honest answer
is a band, not a number:

$$v_{\infty,b} \in \left[\,\left|v_{\rm orb} - v_{\infty,\star}\right|,\; v_{\rm orb} + v_{\infty,\star}\right]$$

| $v_{\infty,\star}$ | band at the planet | band width |
|---|---|---|
| 6 km/s | 41.27 – 53.27 km/s | 29% |
| **28 311 km/s (real)** | **28 263 – 28 358 km/s** | **0.33%** |

**This corrects a framing error.** An earlier draft of this module treated the
planet's 47 km/s as *the* arrival problem and designed the capture around it. In
the regime that actually occurs, the planet's motion is a three-parts-in-a-thousand
correction to a 28 000 km/s arrival. The band formula is right in both regimes;
which effect dominates is a property of the flight time, not of the geometry.

---

## 3 · Where a bound orbit can sit

Three radii bound any orbit, and they are two orders of magnitude apart:

$$r_{\rm Hill} = a_p\left(\frac{m_p}{3M_\star}\right)^{1/3},\qquad r_{\rm SOI} = a_p\left(\frac{m_p}{M_\star}\right)^{2/5},\qquad r_{\rm Roche} = 2.44\,R_p\left(\frac{\rho_p}{\rho_s}\right)^{1/3}$$

| bound | km | $R_b$ | what it limits |
|---|---|---|---|
| $r_{\rm Roche}$, $\rho_s = 3000$ | 1.938e4 | 2.98 | where a satellite stays intact |
| $r_{\rm SOI}$ | 1.062e5 | 16.33 | where Proxima's pull beats the Sun's |
| $r_{\rm Hill}$ | 1.489e5 | 22.88 | where the orbit survives Gyr |

`derived`, from the quoted $a_p$, $M_p$, $M_\star$, $R_p$; mean density of b
comes out at 5463 kg/m³. Both $r_{\rm Hill}$ and $r_{\rm SOI}$ are **linear in
$a_p$** — the $1/3$ and $2/5$ powers belong to the mass ratio, and a test checks
that scaling exactly, because attaching the exponent to the wrong variable is an
easy slip that still returns a plausible radius.

### Orbit radius is not worth optimising

Decomposing the corner spread at the real arrival excess:

| effect | km/s |
|---|---|
| radius (Roche → Hill, at fixed direction) | **2.98** |
| encounter direction (prograde → retrograde, at fixed radius) | **94.54** |

The direction matters 32× more than the radius, and **both are negligible against
the 28 000 km/s total**. The Oberth effect is real and correctly signed — deeper
is cheaper — and it is worth about 3 km/s on a 28 000 km/s problem. No
orbit-selection study changes the order of magnitude of the mission.

---

## 4 · The aiming problem, which is worse than the speed problem

Two separate gaps, and both exceed the Hill radius by orders of magnitude.

### 4.1 Orientation is masked

`pl_orbincl`, `pl_orblper` and `pl_imppar` are all absent in `ps`. The orbit's
size and period are known; its plane and the planet's position within it are not.
At any instant b lies *somewhere* on the circle of radius $a_p$:

$$2\pi a_p = 4.557\times10^{7}\ \mathrm{km} = \mathbf{306}\ \times\ r_{\rm Hill}$$

### 4.2 The period is not known well enough

$P \propto a^{3/2}M^{-1/2}$, so the quoted $\sigma_a = 0.598\%$ and
$\sigma_{M_\star} = 1.802\%$ propagate to a period error near **0.9%**. Over a
45 yr cruise — 1469 revolutions — that is not a slow drift:

| source | $\delta P/P$ | revolutions of phase |
|---|---|---|
| $\sigma_a$ | +0.897% | **+13.18** |
| $\sigma_{M_\star}$ | −0.901% | **−13.23** |
| $\sigma_P$ | +0.005% | +0.07 |
| RSS | | **18.68 rev** |

$$\text{along-track} = 2\pi a_p \times 18.68 = 8.512\times10^{8}\ \mathrm{km} = \mathbf{5717}\ \times\ r_{\rm Hill}$$

The two contributions have opposite signs — a larger $a$ lengthens the period, a
larger mass shortens it — so they combine in quadrature, not as a sum.

### 4.3 The archive's own error bars are inconsistent

Solving each pair of $(a, P, M_\star)$ for the third:

| relation | result | vs quoted | in $\sigma_P$ |
|---|---|---|---|
| $P$ from $(a, M_\star)$ | 11.15795 d | 11.18465 d | **−50.4 σ** |
| $a$ from $(P, M_\star)$ | 0.048557 AU | 0.04848 AU | +0.160% |

Three quoted numbers with one relation between them disagree by 50 times the
quoted uncertainty on the period. Either $\sigma_P$ is understated by more than
an order of magnitude, or one of the three is off. **This file does not say
which**, and the trajectory does not depend on it — but the aiming does, because
that discrepancy alone is 3.3 revolutions of phase.

---

## 5 · What is *not* a constraint

Alpha Cen A and B sit ~14 000 AU from Proxima. Their combined tidal acceleration
on b:

$$\frac{\Delta a}{a_{\rm cent}} = \frac{2M_{AB}}{M_\star}\left(\frac{a_p}{d}\right)^3 = 1.4\times10^{-15}$$

against b's own central acceleration of 0.308 m/s². Three orders of magnitude past
relevance for a mission, so no term in the model carries it. It is computed
rather than asserted, because `search.py` targets the *star* and this model
orbits the *planet* — a change of centre of force that should be checked rather
than assumed.

*(A unit note, kept because it hid inside a ratio: the km/s² → m/s² factor was
written as `1e9` once, which reported the Sun's pull on Proxima as 3.1e5 m/s²
instead of 0.31 while leaving the *ratio* correct. A ratio-only test cannot see
this class of bug, so `summarise()` prints all three numbers and a test asserts
the two absolute values.)*

---

## 6 · What would actually have to happen

The numbers here do not support a ballistic orbiter, and they say what they
support instead:

1. **Arrive slowly or not at all.** $v_\infty$ is set entirely by flight time.
   Every doubling of flight time is a large cut in arrival speed, and it is the
   only lever there is.
2. **Low thrust, not high thrust.** The circular-orbit bound in
   `spiral_thrust_to_mass` already exceeds 1 g at these speeds (8.96 m/s²), which
   is not a thruster specification but a demonstration that the impulsive framing
   is wrong. Gravity losses dominate and the circular algebra does not describe
   the capture.
3. **A navigation campaign, not a better conic.** The phase error is 5717 Hill
   radii and the orientation gap is 306. No amount of solver accuracy fixes
   either; they need observations and orbit determination en route.
4. **Fetch the masked elements.** `pl_orbincl`, `pl_orblper`, `pl_imppar`, and a
   credible $\sigma_P$. These are the highest-value missing data for this file,
   the same conclusion §6 of `settleable/01-alpha-centauri.md` reached from the
   data side.

---

## 7 · Provenance and limits

| quantity | status | source |
|---|---|---|
| $a_p$, $P$, $M_p$, $M_\star$, $R_p$ | quoted | `ps.pl_orbsmax`, `pl_orbper`, `pl_bmasse`, `st_mass`, `pscomppars.pl_rade` |
| $\sigma_a$, $\sigma_P$, $\sigma_{M_\star}$ | quoted | same rows, read from the archive error fields, not retyped |
| $v_{\infty,\star}$ vs flight time | measured | `search.solve_with_reason`, departures 2026 |
| $v_{\rm orb}$, Hill, SOI, Roche | derived | `arrival.py` |
| capture $\Delta v$, spiral $a_T$ | derived | `arrival.py` |
| phase and orientation budgets | derived | `arrival.py` |

**What this file does not compute.** The planet's position at arrival — still
masked, still not computable from these files. The low-thrust trajectory, which
needs a thruster and a mass this workspace does not hold. Radiation environment
at 0.048 AU around an active M dwarf. And the arrival geometry of a real
intercept, which needs an ephemeris for b that section 4.1 says does not exist
here.
