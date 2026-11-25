# A ballistic orbiter at Proxima Cen b is not a propulsion problem

**A two-body Lambert arc reaches Proxima Centauri with an arrival excess of
28 310 km/s (0.0944 c), a departure excess within 0.12 % of the same figure,
and an aiming uncertainty of 5717 Hill radii — and no orbit selection, capture
geometry or burn profile changes the order of any of those numbers.** Every
value is computed from the NASA Exoplanet Archive row for Proxima Cen b, and the
code that produces them is in `exoplanets/src/trajectory/`. The claim we can
defend is a negative one, and the paper it supports is the argument for low
thrust rather than for a bigger rocket.

---

## 1 · Inputs

All from `ps` and `pscomppars` for the row filed as `Proxima Cen`, quoted with
their published uncertainties. There is no row named "Alpha Centauri" in the
archive; Proxima is the third member of the triple.

| quantity | symbol | value | uncertainty | source |
|---|---|---|---|---|
| parallax | $\varpi$ | 768.5 mas | ±0.203 | `ps.sy_plx` |
| distance | $d$ | 1.30119 pc = 4.2439 ly | ±0.00034 | `ps.sy_dist` |
| effective temperature | $T_\star$ | 2900 K | ±100 | `ps.st_teff` |
| radius | $R_\star$ | 0.141 $R_\odot$ | ±0.021 | `ps.st_rad` |
| mass | $M_\star$ | 0.1221 $M_\odot$ | ±0.0022 | `ps.st_mass` |
| semi-major axis | $a_p$ | 0.04848 AU | ±0.00029 | `ps.pl_orbsmax` |
| period | $P$ | 11.18465 d | ±0.00053 | `ps.pl_orbper` |
| planet mass | $M_p$ | 1.055 $M_\oplus$ | ±0.055 | `ps.pl_bmasse` |
| planet radius | $R_p$ | 1.020 $R_\oplus$ | — | `pscomppars.pl_rade` |
| insolation | $S_{\rm ins}$ | 0.641 $S_\oplus$ | — | `pscomppars.pl_insol` |
| equilibrium temperature | $T_{\rm eq}$ | 218.0 K | — | `pscomppars.pl_eqt` |
| eccentricity | $e$ | 0.0 | **none** | `ps.pl_orbeccen` |

Constants are taken from `astropy` rather than typed in: $G = 6.67430\times10^{-11}$
m³ kg⁻¹ s⁻², $c = 299\,792.458$ km s⁻¹, $M_\odot$, $R_\odot$, $\mathrm{au}$,
$L_\odot$, $\sigma_{\rm SB}$, $M_\oplus = 5.9722\times10^{24}$ kg,
$R_\oplus = 6.371\times10^{6}$ m.

**Masked, and therefore absent rather than estimated:** `pl_orbincl`,
`pl_orblper`, `pl_imppar`, `st_met`, `st_age`, and the error bar on $e$. Every
one is `None` in the data structure and propagates as `None`. This is the single
most consequential fact in the paper and §5 is about it.

---

## 2 · Method

The model is a patched-conic two-body treatment, computed in kilometres and
seconds throughout. The single unit discipline that matters: every expression
that adds $v_\infty^2$ to $\mu/r$ takes both arguments in km, because this
workspace has already shipped that bug twice (§8).

### 2.1 The transfer

Lambert's problem is solved from Earth's heliocentric position at departure to
Proxima's at arrival, for a grid of departure dates and times of flight, using
the universal-variable formulation with Stumpff functions $C_2(z)$,
$C_3(z)$. Departure positions come from a cached JPL Horizons vector table
(27 731 daily rows, 2024-01-01 to 2099-12-03); target positions come from the
quoted right ascension, declination, parallax, proper motion and systemic radial
velocity, propagated linearly. Linear propagation is not an approximation that
matters here: the Galactic acceleration over a decade moves the position by
roughly a microarcsecond.

The time equation is

$$\Delta t(z) = \frac{1}{\sqrt{\mu}}\left[\left(\frac{y}{C_2}\right)^{3/2} C_3 + A\sqrt{y}\right],
\qquad y = r_1 + r_2 + A\,\frac{zC_3 - 1}{\sqrt{C_2}}$$

solved on $[z_{\rm floor}, 4\pi^2)$, where the upper end is held just below
$4\pi^2$ because $C_2$ vanishes there and $\Delta t$ diverges. Each solution is
verified by propagating the departure state with an independent integrator and
measuring the landing error, which is bounded below one part in $10^{10}$.

### 2.2 The orbital scales

$$v_{\rm orb} = \sqrt{\frac{GM_\star}{a_p}},
\qquad r_{\rm Hill} = a_p\left(\frac{m_p}{3M_\star}\right)^{1/3},
\qquad r_{\rm SOI} = a_p\left(\frac{m_p}{M_\star}\right)^{2/5},
\qquad r_{\rm Roche} = 2.44\,R_p\left(\frac{\rho_p}{\rho_s}\right)^{1/3}$$

$$\Delta v = \sqrt{v_\infty^2 + \frac{2\mu_p}{r}} - \sqrt{\frac{\mu_p}{r}},
\qquad a_T = \frac{\Delta v\,N_{\rm rev}}{T}$$

### 2.3 Aiming

Kepler's third law, $P \propto a^{3/2}M^{-1/2}$, gives
$\delta P/P = \tfrac32\,\delta a/a - \tfrac12\,\delta M/M$. Over a cruise of
$N = t/P$ revolutions a relative period error becomes $N\,\delta P/P$
revolutions of phase, and therefore an along-track miss of $2\pi a_p$ times
that. The two contributions have opposite signs and are independent, so they
combine in quadrature.

---

## 3 · Results

### 3.1 The arrival excess is tens of thousands of km/s

| time of flight | $v_{\infty,\star}$ | $v_{\infty,\star}/c$ | solved |
|---|---|---|---|
| 42.00 yr | — | 0.1010 | **refused** |
| 42.44 yr | — | 0.1001 | **refused** |
| 45 yr | 28 310.8 km/s | 0.0944 | yes |
| 50 yr | 25 481.6 km/s | 0.0850 | yes |
| 60 yr | 21 238.1 km/s | 0.0708 | yes |
| 70 yr | 18 207.1 km/s | 0.0607 | yes |

`numeric`, measured by `search.solve_with_reason` for departures in 2026.

The refusals are not a solver failure. `lambert` caps any arc at
`NEWTONIAN_SPEED_LIMIT_C` = 0.1 c, and crossing 4.2439 ly in $t$ needs at least
$d/t$. At 42 yr that is 0.1010 c. **The shortest honest flight is therefore not
42 yr — it is refused as well**, and the geometric floor $d/(0.1c) = 42.44$ yr
is itself refused at 0.1001 c, because a real arc has to accelerate from
Earth's 30 km/s to cruise speed and so takes strictly longer than the
light-crossing bound. The phase budget below is quoted at 45.0 yr, where
windows demonstrably solve.

### 3.2 The departure excess is the same number

| time of flight | $v_{\infty,\rm dep}$ | $C_3$ (km²/s²) | $v_{\infty,\rm dep}/v_{\infty,\rm arr}$ |
|---|---|---|---|
| 45 yr | 28 276.1 km/s | 7.995e8 | 0.99878 |
| 55 yr | 23 132.4 km/s | 5.35e8 | 0.99850 |
| 65 yr | 19 571.4 km/s | 3.83e8 | 0.99823 |

**There is no cheap launch followed by a coast.** Whatever the spacecraft leaves
Earth with, it still has on arrival, because the distance has to be crossed at
close to cruise speed. The habit of quoting a small $C_3$ and coasting is an
Earth-to-Mars reflex and is wrong here by a factor of 340.

### 3.3 Where a bound orbit can sit

| bound | value | in $R_b$ | what it limits |
|---|---|---|---|
| $r_{\rm Roche}$, $\rho_s = 3000$ kg m⁻³ | 1.938e4 km | 2.98 | satellite survival |
| $r_{\rm SOI}$ | 1.062e5 km | 16.33 | where Proxima's pull beats the Sun's |
| $r_{\rm Hill}$ | 1.489e5 km | 22.88 | survival over Gyr |

`derived`. Mean density of b is 5462.9 kg m⁻³. Both $r_{\rm Hill}$ and
$r_{\rm SOI}$ are linear in $a_p$; the $1/3$ and $2/5$ powers belong to the
mass ratio, and a test pins that scaling exactly.

### 3.4 Capture, and why orbit selection is irrelevant

Proxima b orbits its star at $v_{\rm orb} = 47.268$ km s⁻¹. Because the orbit
orientation is masked, the arrival excess at the *planet* is a band rather than
a number:

$$v_{\infty,b} \in \left[\left|v_{\rm orb} - v_{\infty,\star}\right|,\; v_{\rm orb} + v_{\infty,\star}\right]$$

At the real arrival excess this spans 28 263 to 28 358 km s⁻¹ — **0.33 % wide**.
Decomposing the corner spread at that value:

| effect | km s⁻¹ |
|---|---|
| radius (Roche → Hill, direction fixed) | 2.98 |
| encounter direction (prograde → retrograde, radius fixed) | 94.54 |

The encounter direction matters 32× more than the radius, and **both are
negligible against 28 300**. The Oberth effect is real and correctly signed —
deeper is cheaper, and $\Delta v$ rises monotonically with $r$ — but it is worth
3 km s⁻¹ on a 28 000 km s⁻¹ problem. No orbit-selection study changes the order
of magnitude of the mission.

The deeper reason is that this is not an Oberth manoeuvre at all. Oberth helps
when the kinetic energy to discard is comparable to the potential well available.
Here

$$\frac{\mu_p/r}{v_\infty^2} = 3.5\times10^{-15}$$

at the Hill radius, and $1.3\times10^{-15}$ at the surface. The planet's well is
fifteen orders of magnitude too shallow to be worth braking in. Braking there is
a 28 000 km s⁻¹ burn that happens to occur near a planet.

### 3.5 The target cannot be aimed at

Two independent gaps, each far larger than the Hill sphere.

**Orientation.** With $i$, $\Omega$ and $\omega$ all masked, the planet lies
somewhere on the circle of radius $a_p$:

$$2\pi a_p = 4.557\times10^{7}\ \mathrm{km} = 306\ \times\ r_{\rm Hill}$$

**Period.** Over a 45 yr cruise — 1469 revolutions:

| source | $\delta P/P$ | revolutions of phase |
|---|---|---|
| $\sigma_a$ | +0.897 % | +13.18 |
| $\sigma_{M_\star}$ | −0.901 % | −13.23 |
| $\sigma_P$ | +0.005 % | +0.07 |
| **RSS** | | **18.68** |

$$\text{along-track} = 2\pi a_p \times 18.68 = 8.512\times10^{8}\ \mathrm{km} = 5717\ \times\ r_{\rm Hill}$$

**Separately, the archive's own error bars are mutually inconsistent.**
Solving each pair of $(a, P, M_\star)$ for the third:

| relation | result | quoted | pull |
|---|---|---|---|
| $P$ from $(a, M_\star)$ | 11.15795 d | 11.18465 d | **−50.4 $\sigma_P$** |
| $a$ from $(P, M_\star)$ | 0.048557 AU | 0.04848 AU | +0.160 % |

Either $\sigma_P$ is understated by more than an order of magnitude, or one of
the three numbers is wrong. This report does not claim to know which. The
trajectory does not depend on it; the aiming does, because that discrepancy
alone is 3.3 revolutions of phase.

### 3.6 The radiative environment

Building the star's luminosity from its quoted radius and temperature,

$$L_\star = 4\pi R_\star^2\sigma T_{\rm eff}^4 = 4.85\times10^{23}\ \mathrm{W},
\qquad S = \frac{L_\star}{4\pi a_p^2} = 734\ \mathrm{W\,m^{-2}} = 0.539\,S_\oplus$$

The archive quotes $S_{\rm ins} = 0.641\,S_\oplus$, **16 % higher**.
Reconciling the two needs either $T_{\rm eff} = 3028$ K at the quoted radius
(**1.28 $\sigma_{T_\star}$**) or $R_\star = 0.154\,R_\odot$ at the quoted
temperature (**0.61 $\sigma_{R_\star}$**).

**Both pulls are inside the quoted error bars, so this is not a contradiction.**
The numbers agree to about a sigma. What survives is the width: $S$ at this
planet is known only to roughly ±30 %, because $\sigma_{R_\star}$ is 21 % and
enters $S$ linearly while $\sigma_{T_\star}$ enters to the fourth power.

### 3.7 The implied albedo is not a result about the planet

The textbook equilibrium temperature already assumes full redistribution — the
$2a$ in the denominator is where the factor of four went:

$$T_{\rm eq} = T_\star\left(\frac{R_\star}{2a}\right)^{1/2}(1-A)^{1/4}$$

With $A = 0$ and the quoted $T_\star$, $R_\star$, $a_p$ this gives **238.48 K**,
against the archive's 218.0 K. Solving for the albedo:

$$A = 1 - \left(\frac{218.0}{238.48}\right)^4 = \mathbf{0.302}$$

**An earlier version of this report called that 0.302 "a real result" and
declared the $A = 0$ premise in `notes/settleable/01-alpha-centauri.md` the
thing to correct. That reading is wrong, and the error is worth recording
because it produced a confident claim about an atmosphere from a number that
measures a star.**

A Bond albedo is a property of a *surface*. Proxima b and Proxima d sit at
0.04848 and 0.02881 AU and receive fluxes differing by a factor of 2.83, yet
both return an implied albedo of **0.302 and 0.310** — a spread of 0.008,
against the 0.0005 that the printed precision of `pl_orbsmax` and `pl_eqt`
permits. Two surfaces 2.83x apart in received flux do not share an albedo to
three decimals.

The same flatness holds across the whole snapshot. Of the 636 stars in
`data/transits/exoplanets_pscomp.ecsv` carrying two or more planets with
`st_teff`, `st_rad`, `pl_orbsmax` and `pl_eqt` all present, the **median
within-star spread of implied albedo is 0.0035**, while the implied albedos
**range from 0.000 to 0.90 between stars** — a factor of 260. A quantity that
is constant inside a system and varies only between systems is a stellar
parameter, not a planetary one.

The mechanism is a provenance split inside a single archive row. `pl_eqt` is
computed by the archive from the *discovery reference's* adopted $L_\star$;
`st_teff` and `st_rad` come from the host-star table. Where those two
luminosities disagree, their ratio lands in the $(1-A)^{1/4}$ slot and is
indistinguishable from an albedo. Here the whole offset is absorbed by
$R_\star = 0.1178\,R_\odot$ against the quoted $0.141 \pm 0.021$ —
**1.10 $\sigma_{R_\star}$**.

So the correction to the note is narrower than it first appeared, and in the
other direction: **the $A = 0$ premise stands, and the missing statement is
that the archive's own columns are not self-consistent for this row.** §3.6
reports the same defect through $S$; it is one finding seen through two
columns, not two findings, since both are derived from the disputed $L_\star$.
`implied_albedo_is_per_star` in `src/trajectory/arrival.py` is the test, and
`test_the_implied_albedo_is_a_stellar_offset_not_a_surface` asserts it.

---

## 4 · Cross-checks

Each is computed by a route sharing no code with the quantity it checks.

| quantity | check | agreement |
|---|---|---|
| capture $\Delta v$ | pericentre speed from $a_{\rm hyp} = -\mu/2E$, $v^2 = \mu(2/r - 1/a)$ | 1e-9 relative |
| capture at $r = R_p$ | `system.capture_dv_km_s`, the formula this generalises | exact |
| orbital period | Kepler's third law against the quoted $P$ | −0.24 % |
| $\Delta v(r)$ monotonicity | sampled across 24 radii, sign checked | monotone |
| arrival vs departure excess | two independent solver outputs | 0.12 % |
| capture leaves $e = 0$ | `kepler.state_to_elements` | at the 1.5e-8 floor |
| flux | $L/4\pi a^2$ against $4\pi R^2\sigma T^4/4\pi a^2$ | exact |
| $T_{\rm eq}(A)$ | fed the implied albedo back | reproduces 218.0 K |
| Hill / SOI scaling | $a$ varied 8× with masses fixed | exactly 8× |
| Lambert arc | independent integrator, landing error | < 1 part in 1e10 |

---

## 5 · What is assumed

This is the section an expert should attack first, and it is the weakest part of
the work.

1. **Two-body throughout.** Solar and triple perturbations are ignored in
   transfer, capture and stability. Justified where it is used — the triple's
   tidal acceleration on b is $1.4\times10^{-15}$ of b's own central
   acceleration — and not justified for long-term orbital stability, which is
   treated by the Hill radius, a sufficient bound and not a substitute for an
   $N$-body integration.
2. **A blackbody star.** An M5.5 dwarf is not one. This directly sets §3.6.
3. **$e = 0$ is an assumption, not a measurement.** `pl_orbeccen` is 0.0 with no
   error bar. Every orbital speed here is an upper bound, since the true speed
   scales as $\sqrt{1-e^2}$.
4. **Circular target orbit for the capture.** An eccentric target changes the
   pericentre speed and hence $\Delta v$; the band in §3.4 already dominates
   that effect by 32:1, so it is not the sensitive term.
5. **Single grey body for the thermal case.** A spacecraft is mirrors, radiators
   and blankets. The emissivity is a parameter, not a measurement.
6. **Spherical absorbing body.** $S/4$, standard for a uniform sphere, exact
   only in that idealisation.
7. **Linear proper-motion propagation** of the target, valid here only because
   Galactic acceleration is negligible over decades.
8. **A Newtonian conic**, at speeds where time dilation stretches the flight by
   ~0.5 % at 0.1 c and the arc's *shape* is wrong well before that. This is why
   the speed ceiling exists and why nothing above 0.1 c is claimed.

---

## 6 · What is unknown

Ranked by how much each would move the answer.

1. **Orbit orientation** (`pl_orbincl`, `pl_orblper`, `pl_imppar`). Worth 306
   Hill radii of targeting uncertainty. Present in the literature, absent from
   these files. **Highest value.**
2. **A credible $\sigma_P$.** The quoted value is 50σ from consistency with $a$
   and $M_\star$. Worth several revolutions of phase.
3. **Separation of Alpha Cen A and B.** Needed to finish replacing the
   `sy_snum` flag that was demoted in `habitable-30ly.md` §1.5. Not needed for
   any result in this report.
4. **Non-blackbody spectrum of an M dwarf**, which would tighten §3.6.
5. **Flare activity.** M dwarfs flare; the quiet fraction is not modelled and it
   is a spacecraft design constraint, not a trajectory one.
6. **Interstellar dust** and Poynting–Robertson drag, ignored entirely.
7. **A thruster.** Nothing in this workspace holds a specific impulse, so no
   propulsion option is compared. §3.4 gives the requirement; naming a vehicle
   would require data not present.

---

## 7 · What follows

1. **Arrive slowly, or not usefully at all.** $v_\infty$ is set entirely by
   flight time; the only lever is a longer flight. This is the quantitative
   form of the argument for low thrust.
2. **Braking near the planet cannot work.** $\mu_p/r$ is $10^{-15}$ of the
   kinetic energy to shed. Capture is not a manoeuvre that timing improves.
3. **Navigation, not trajectory accuracy, is the binding problem.** 5717 Hill
   radii and 306 Hill radii of uncertainty need observation and orbit
   determination en route. No solver accuracy fixes either.
4. **The orbit is not the variable.** 3 km s⁻¹ of Oberth gain on a
   28 000 km s⁻¹ requirement is not a design freedom.
5. **One premise in the existing notes needs revising, and it is the 42 yr
   flight time** (§3.1), not the albedo. The $A = 0$ correction this section
   previously called for is withdrawn in §3.7: the 0.302 is a stellar-parameter
   offset, so `settleable/01-alpha-centauri.md`'s premise stands.

---

## 8 · Errors found and corrected in this work

Recorded because each produced a plausible-looking wrong answer, and each is
now guarded by a test.

| error | effect | caught by |
|---|---|---|
| `1e9` for km/s² → m/s² | central acceleration reported as 3.1e5 m s⁻² instead of 0.31; the **ratio stayed correct** | absolute-value assertions |
| star-relative speed fed to a planet-relative burn | capture understated 7× | identity against the band |
| `P_d * 86400**2` precedence | $a$ from $(P,M)$ wrong by 2 orders | closed-form cross-check |
| $(1\,\mathrm{pc}) \to (\mathrm{ly})$ inverted | 4.24 ly became 0.40; flight floor 30000 c | distance against the quoted parallax |
| light-years divided by km/s | floor became 0.05 s | same test |
| extra $f^{1/4}$ on an already-redistributed $T_{\rm eq}$ | 238 K reported as 337 K | value pinned in a test |
| "3σ flux pull" asserted, never measured | it is 1.28σ; a false contradiction | sigma measured, then asserted |
| `zip(..., strict=True)` on staggered sequences | `ValueError` at import | the module runs |
| `kepler.CIRCULAR_EPS` below the resolution floor | 1e-12 threshold against a 1.5e-8 floor | floor measured |
| $v_{\infty,\rm dep} = 84.1$ km/s assumed | $C_3$ understated 340× | measured against the solver |
| $R_\star$ in $R_\odot$ divided by $a$ in AU | bare $T_{\rm eq}$ off by 14.7×; "3390 K" and "10 400 K" in two notes, and with them a fabricated "high albedo" for GJ 486 b whose true implied value is *impossible* | $R_\odot$ and AU converted before the ratio |
| $\mathrm{pc} \to \mathrm{ly}$ factor applied twice | $t_c$ understated 10.64×; Proxima b read as 0.399 yr and 4.0 yr at 0.1c instead of 4.244 and 42.4 | $t_c = d/c$ against $c = 1\ \mathrm{ly/yr}$ |
| per-star quantity read as a per-planet one | 0.302 called "a real result" about Proxima b's surface | within-star vs between-star spread |

---

## 9 · Reproduction

```
cd ~/Developer/AstroPhysics

# the whole suite: 70 tests
.venv/bin/python exoplanets/tests/test_trajectory.py

# every derived number in this report
cd exoplanets/src && ../../../.venv/bin/python -m trajectory.arrival

# the quoted inputs, with provenance
.venv/bin/python -m trajectory.system
```

Interpreter `~/Developer/AstroPhysics/.venv/bin/python`, Python 3.14.3.
astropy 8.0.1, numpy 2.5.3. Ephemeris table: JPL Horizons, cached at
`exoplanets/data/trajectory/earth_horizons.ecsv`, 27 731 daily rows from
2024-01-01 (JD 2460311.25) to 2099-12-03 (JD 2488041.25).

**CI status.** The GitLab pipeline for this branch cannot run: the account
requires identity verification before it will create a job
(`{"base":["Identity verification is required in order to run CI jobs"]}`), and
the only active runners on the instance are macOS while the config historically
requested a Linux image. The local suite is the authoritative gate, and it is
what every number above was checked against.
