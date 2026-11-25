# Potentially habitable and settleable planets within 30 light-years

A second selection, run over the same 102 planets inside 30 ly. **None of the five
systems chosen for the transit study survive this filter**, and that is the finding,
not a failure — the transit targets are close to their stars because that is what
makes a 0.1 % transit measurable.

Every number below is `quoted` from `exoplanets_pscomp.ecsv` or `derived` here, and
the derivation is written out so the premises can be attacked.

---


> **Correction, added after the first pass.** This note originally claimed that no
> `pl_orbeccen` column existed anywhere. That was true of the local PSCompPars
> snapshot and **false of the archive**: the `ps` table carries eccentricity, period
> and transit epoch, all with errors. Four of the nine survivors are eccentric.
> Section 2.2 below has the numbers and the consequence.

---
## 1 · The criteria, and where each one comes from

### 1.1 Inside 30 light-years

$$
d \le 30\ \mathrm{ly} = 9.198\ \mathrm{pc}
$$

`derived`, $(1\ \mathrm{ly}) = 0.306601\ \mathrm{pc}$, astropy `u.lightyear`.

### 1.2 In the habitable zone

Star flux at the planet, relative to Earth's:

$$
S_{\mathrm{ins}} = \frac{L_\star}{4\pi a^2}\Big/ \frac{L_\odot}{4\pi \mathrm{AU}^2}
= \frac{L_\star}{L_\odot}\left(\frac{1\ \mathrm{AU}}{a}\right)^{2}
$$

Conservative band, **quoted** from Kopparapu et al. 2013 (ADS `2013ApJ...765..131K`),
scaled for a Sun-like host with an Earth-mass planet:

$$
0.35 \le S_{\mathrm{ins}} \le 1.11
$$

**Premise, stated plainly:** that band is a solar scaling. The archive gives no
stellar luminosity for these rows, so the $T_\mathrm{eff}$ dependence of the inner
edge is *not* applied. For an M dwarf the runaway-greenhouse limit sits higher than
for the Sun, so this filter is **conservative** against M dwarfs — it can only
remove candidates, never invent them.

### 1.3 Survivable temperature

$$
T_{\mathrm{eq}} = T_\star\left(\frac{R_\star}{2a}\right)^{1/2}\left(1-A\right)^{1/4},
\qquad 200\ \mathrm{K} \le T_{\mathrm{eq}} \le 320\ \mathrm{K}
$$

The band is wider than the equilibrium-temperature habitable zone on purpose: $A$ is
unknown for every one of these planets, and $T_{\mathrm{eq}}$ scales as
$(1-A)^{1/4}$. The quoted $T_{\mathrm{eq}}$ in the archive assumes $A = 0$.

### 1.4 A mass and a radius a person could stand on

$$
0.3 \le M_p \le 5.0\ M_\oplus,
\qquad R_p \le 1.8\ R_\oplus
$$

$M_p$ lower bound keeps a planet massive enough to hold an atmosphere over Gyr;
upper bound and the radius ceiling both exclude the sub-Neptunes that dominate the
$30$ ly sample. **Premise:** the radii are literature mass-radius inferences, not
measurements — none of these planets transits.

### 1.5 A star that lasts — and a multiplicity flag, not a filter

$$
T_\mathrm{eff} \le 6100\ \mathrm{K}
$$

$$
\text{FLAG (not an exclusion):}\qquad n_\mathrm{stars} > 1
$$

**This rule was wrong the first time and has been demoted rather than deleted.**
A close binary would eclipse the planet irregularly and wreck both climate
modelling and any transit follow-up — that part is right. But the archive stores
only a *count* (`sy_snum`) and never a separation, so a count cannot distinguish
Alpha Centauri from a $0.05$ AU pair. Used as a hard filter it deleted Proxima Cen
b, the nearest known planet to Earth, for the wrong reason. Section 3 gives the
evidence; **replacement rule: a separation test, once separations are fetched —
which no file in `exoplanets/data/` currently holds.**

---

## 2 · What survives

$$
n = 10 \quad \text{planets in} \quad 8 \quad \text{systems},
\qquad \text{of} \quad 102 \text{ planets within 30 ly}\;(9.8\%)
$$

| planet | ly | $S_{\mathrm{ins}}$ | $T_{\mathrm{eq}}$ K | $M_p/M_\oplus$ | $R_p/R_\oplus$ | $T_\star$ K | $P$ d | $a$ AU | $V$ |
|---|---|---|---|---|---|---|---|---|---|
| **Proxima Cen b** | **4.24** | 0.641 | 218.0 | 1.055 | 1.020 | 2900 | 11.185 | 0.048 | 11.01 |
| GJ 1061 d | 11.98 | 0.600 | 242.0 | 1.67 | 1.160 | 2953 | 13.066 | 0.054 | 12.70 |
| Teegarden's Star c | 12.49 | 0.350 | 209.0 | 1.05 | 1.020 | 3034 | 11.416 | 0.046 | 15.13 |
| Teegarden's Star b | 12.49 | 1.080 | 277.0 | 1.16 | 1.050 | 3034 | 4.906 | 0.026 | 15.13 |
| GJ 1002 b | 15.81 | 0.670 | 230.9 | 1.08 | 1.030 | 3024 | 10.347 | 0.046 | 13.76 |
| GJ 251 c | 18.20 | 0.404 | 216.0 | 3.88 | 1.800 | 3342 | 53.647 | 0.196 | 9.89 |
| GJ 273 b | 19.31 | 1.060 | 292.5 | 2.89 | 1.510 | 3382 | 18.650 | 0.091 | 9.84 |
| **Gl 725 B c** | **22.32** | 0.474 | 215.0 | 3.40 | 1.660 | 3379 | 37.900 | 0.139 | 9.70 |
| GJ 3378 b | 25.19 | 0.910 | 272.0 | 2.30 | 1.320 | 3340 | 21.450 | 0.097 | 12.37 |

The two in bold are in the list only because rule 1.5 stopped excluding them.

**Every one of the ten orbits an M dwarf with $T_\mathrm{eff} < 3400$ K.** That is
not a coincidence and it is not a discovery: the habitable zone of a 3000 K star
sits at $a \approx 0.05$ AU, which is exactly where a radial-velocity survey has the
sensitivity to find planets. The sample is selected by the same physics that would
later make these planets observable.

### 2.0 The files

One file per system, all data and all open questions:

| # | system | file |
|---|---|---|
| 01 | Alpha Centauri (Proxima Cen) | `settleable/01-alpha-centauri.md` |
| 02 | GJ 1061 | `settleable/02-gj-1061.md` |
| 03 | Teegarden's Star | `settleable/03-teegardens-star.md` |
| 04 | GJ 1002 | `settleable/04-gj-1002.md` |
| 05 | GJ 251 | `settleable/05-gj-251.md` |
| 06 | GJ 273 | `settleable/06-gj-273.md` |
| 07 | Gl 725 B | `settleable/07-gl-725-b.md` |
| 08 | GJ 3378 | `settleable/08-gj-3378.md` |

### 2.2 Eccentricity, and why it moves three of the nine

Insolation is not constant on an eccentric orbit. From

$$
S(\nu) = \frac{L_\star\left(1 + e\sin\nu\right)}{4\pi a^{2}\sqrt{1 - e^{2}}}
$$

the periapsis and apoapsis values are

$$
S_{\mathrm{peri}} = S_{\mathrm{mean}}\frac{1+e}{\sqrt{1-e^{2}}},
\qquad
S_{\mathrm{apo}} = S_{\mathrm{mean}}\frac{\sqrt{1-e^{2}}}{1+e}
$$

$$
\begin{array}{lrrcrrrl}
\text{planet} & e & \pm\sigma_e & S_{\mathrm{mean}} & S_{\mathrm{peri}} & S_{\mathrm{apo}} & \text{inside the band all orbit?} \\
\hline
\text{Proxima Cen b}      & 0.00 & \text{--}  & 0.641 & 0.641 & 0.641 & \text{yes} \\
\text{GJ 1061 d}          & 0.04 & 0.04     & 0.600 & 0.624 & 0.576 & \text{yes} \\
\text{Teegarden's Star b} & 0.03 & 0.04     & 1.080 & 1.113 & 1.048 & \textbf{no — periapsis above 1.11} \\
\text{Teegarden's Star c} & 0.04 & 0.07     & 0.350 & 0.364 & 0.336 & \textbf{no — apoapsis below 0.35} \\
\text{GJ 1002 b}          & \text{masked} & \text{--} & 0.670 & \text{--} & \text{--} & \text{unknown} \\
\text{GJ 251 c}           & 0.00 & \text{--}  & 0.404 & 0.404 & 0.404 & \text{yes} \\
\text{GJ 273 b}           & 0.10 & 0.09     & 1.060 & 1.172 & 0.959 & \textbf{no — periapsis above 1.11} \\
\text{Gl 725 B c}         & \text{masked} & \text{--} & 0.474 & \text{--} & \text{--} & \text{unknown} \\
\text{GJ 3378 b}          & 0.00 & \text{--}  & 0.910 & 0.910 & 0.910 & \text{yes}
\end{array}
$$

`derived` from the quoted $e$ and $S_{\mathrm{ins}}$. **Three of the nine cross a
band edge, and two have no published eccentricity at all.** Read strictly, the
survivor list that is defensible without an assumption is:

$$
\boxed{\text{Proxima Cen b, GJ 1061 d, GJ 251 c, GJ 3378 b}}
$$

— four planets, four systems, $e$ either exactly zero or small enough that the
apsidal range stays inside the band. GJ 1002 b and Gl 725 B c join them on an
assumed circular orbit; Teegarden's Star b and c and GJ 273 b are in the mean and
out at an apsis.


### 2.3 Settleability, derived

$$
g = \frac{G M_p}{R_p^{2}},
\qquad
t_{\mathrm{c}} = \frac{d}{c},
\qquad
T_{\mathrm{ship}} = \frac{d}{v}
$$

| planet | $d$ ly | $t_\mathrm{c}$ yr | $T$ at $0.1c$ yr | $T$ at $0.01c$ yr | $g$ m s$^{-2}$ | $g/g_\oplus$ | $P$ d |
|---|---|---|---|---|---|---|---|
| Proxima Cen b | 4.24 | 4.244 | 42.4 | 424.4 | 9.94 | 1.01 | 11.185 |
| GJ 1061 d | 11.98 | 11.980 | 119.8 | 1198.0 | 12.16 | 1.24 | 13.066 |
| Teegarden's Star c | 12.49 | 12.490 | 124.9 | 1249.0 | 9.89 | 1.01 | 11.416 |
| Teegarden's Star b | 12.49 | 12.490 | 124.9 | 1249.0 | 10.31 | 1.05 | 4.906 |
| GJ 1002 b | 15.81 | 15.810 | 158.1 | 1581.0 | 9.97 | 1.02 | 10.347 |
| GJ 251 c | 18.20 | 18.200 | 182.0 | 1820.0 | 11.73 | 1.20 | 53.647 |
| GJ 273 b | 19.31 | 19.310 | 193.1 | 1931.0 | 12.42 | 1.27 | 18.650 |
| Gl 725 B c | 22.32 | 22.320 | 223.2 | 2232.0 | 12.09 | 1.23 | 37.900 |
| GJ 3378 b | 25.19 | 25.190 | 251.9 | 2519.0 | 12.93 | 1.32 | 21.450 |

$c = 0.3066\ \mathrm{pc\,yr^{-1}} = 1\ \mathrm{ly\,yr^{-1}}$ exactly, both `quoted`
from `astropy.constants`, and $g_\oplus = 9.80665\ \mathrm{m\,s^{-2}}$.

**An earlier version of this table divided the parsec distance by the
$\mathrm{pc} \to \mathrm{ly}$ factor a second time**, so every $t_\mathrm{c}$
entry was low by $3.2616^2 = 10.64$ and Proxima b read as 0.399 yr and 4.0 yr
at $0.1c$ rather than 4.244 yr and 42.4 yr. The error was invisible in the
ratio between the columns — $t_\mathrm{c}$ and $T$ at $0.1c$ were consistent
with each other and both wrong — which is why it survived a file that
otherwise checks every number against its source. `c = 1 ly/yr` is exact, so
$t_\mathrm{c}$ in years is numerically the distance in light-years; a column
that does not read back as $d$ is wrong.

Gravity is the one number here that is **within reach of habitable**: all ten land
between $1.01$ and $1.32\,g_\oplus$. That is a genuine, cheap, defensible result.


---

## 3 · Proxima Cen b — the case that broke rule 1.5

Proxima Cen b, the nearest known planet to Earth, passed 1.2, 1.3 and 1.4 with room
to spare and was killed by `sy_snum = 3` alone. It is in the list above now because
the rule was demoted, not because the physics changed.

| quantity | value |
|---|---|
| distance | 4.24 ly |
| $S_{\mathrm{ins}}$ | 0.641 |
| $T_{\mathrm{eq}}$ | 218.0 K |
| $M_p$ | 1.055 $M_\oplus$ |
| $R_p$ | 1.02 $R_\oplus$ |
| $g$ | 9.94 m s$^{-2}$ = 1.01 $g_\oplus$ |
| travel at $0.1c$ | 42.4 yr |

**The travel time is 42.4 yr, and that number matters more than it looks.** An
earlier version of this table said 4.0 yr, having applied the
$\mathrm{pc} \to \mathrm{ly}$ factor twice to $t_\mathrm{c}$ in §2.3. At 42.4 yr
the geometric floor $d/(0.1c)$ sits exactly at the Newtonian speed ceiling the
solver enforces, which is why `notes/mission/orbiter-paper-report.md` §3.1
finds 42.00 yr and the 42.44 yr floor both *refused*. This file is a habitability
filter and does not model the transfer; it records the light-crossing time and
the two constant-speed travel times, and the mission file owns the trajectory.

The reason rule 1.5 could not be trusted with this target:

$$
\frac{a_\mathrm{companion}}{a_p} = \frac{8700\ \mathrm{AU}}{0.04848\ \mathrm{AU}}
\approx 1.8\times 10^{5}
$$

**That 8700 AU figure is a literature value and is NOT in any file in
`exoplanets/data/`.** It is written here as the reason the rule was demoted, and it
must be sourced from the Alpha Centauri triple paper before it is relied on. What
the workspace *does* hold is only `sy_snum = 3`, which is consistent with anything
from a $0.05$ AU pair to a $10\,000$ AU one. Fetching the separation is the
highest-value missing datum for both this entry and `settleable/01-alpha-centauri.md`.

**Fix, when this becomes code:** replace `sy_snum > 1` with a separation test. The
data to run it does not exist yet.

---

## 4 · Near misses, one criterion away

| planet | ly | $S_{\mathrm{ins}}$ | $T_{\mathrm{eq}}$ K | $M_p$ | $R_p$ | blocked by |
|---|---|---|---|---|---|---|
| Ross 128 b | 11.0 | 1.380 | 301 | 1.40 | 1.11 | flux |
| GJ 1061 c | 12.0 | 1.400 | 304 | 1.81 | 1.19 | flux |
| Wolf 1061 c | 14.0 | 1.300 | 299 | 3.41 | 1.66 | flux |
| GJ 3323 b | 17.5 | 2.580 | 290 | 2.02 | 1.23 | flux |
| Gl 725 B c | 22.3 | 0.474 | 215 | 3.40 | 1.66 | nothing — admitted after the 1.5 change |

Four fail on flux alone, and three of those sit just above the inner edge at
$S \approx 1.3$ — inside the *M-dwarf* runaway-greenhouse limit, which section 1.2
deliberately did not apply. They are excluded by a conservative premise, not by
physics. The fifth, Gl 725 B c, used to sit on this list and is now admitted.

---

## 5 · What this filter cannot tell you

1. **No atmospheres.** No file in `exoplanets/data/` carries one. A planet at
   $T_\mathrm{eq} = 209$ K may have none, and the quoted $T_\mathrm{eq}$ assumes $A = 0$
   — so a bright thin atmosphere would push it *hotter*, not cooler.
2. **No magnetic field, no tectonics, no water.** $M_p$ and $R_p$ constrain bulk
   density and nothing else.
3. **The radii are inferences.** Mass-radius relations at $M \approx 1$ $M_\oplus$
   are where they are least tested.
4. **Every one of the seven is likely tidally locked** — orbital periods of 4.9 to
   53.6 days at $0.03$ to $0.2$ AU. That is a physics expectation, not a measurement,
   and nothing in these files measures rotation.
5. **"Settleable" here means "not obviously impossible".** It is a filter on bulk
   properties, and bulk properties are the only ones available at 30 ly.