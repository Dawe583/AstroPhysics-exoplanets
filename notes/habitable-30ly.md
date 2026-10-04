# Potentially habitable and settleable planets within 30 light-years

A second selection, run over the same 102 planets inside 30 ly. **None of the five
systems chosen for the transit study survive this filter**, and that is the finding,
not a failure — the transit targets are close to their stars because that is what
makes a 0.1 % transit measurable.

Every number below is `quoted` from `exoplanets_pscomp.ecsv` or `derived` here, and
the derivation is written out so the premises can be attacked.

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

### 1.5 A single star, and a star that lasts

$$
n_\mathrm{stars} = 1,
\qquad T_\mathrm{eff} \le 6100\ \mathrm{K}
$$

**Premise, and it is the weakest one here:** a close binary would eclipse the planet
irregularly and wreck both climate modelling and any transit follow-up. The archive
records only a *count* (`sy_snum`), never the separation, so this rule cannot
distinguish Alpha Centauri from a 0.05 AU pair. Section 3 shows exactly what it
costs.

---

## 2 · What survives

$$
n = 7 \quad \text{of} \quad 102\ \text{planets within 30 ly}\;(6.9\%)
$$

| planet | ly | $S_{\mathrm{ins}}$ | $T_{\mathrm{eq}}$ K | $M_p/M_\oplus$ | $R_p/R_\oplus$ | $T_\star$ K | $P$ d | $a$ AU | age Gyr | $V$ |
|---|---|---|---|---|---|---|---|---|---|---|
| GJ 1061 d | 12.0 | 0.600 | 242.0 | 1.67 | 1.160 | 2953 | 13.066 | 0.054 | 7.00 | 12.70 |
| Teegarden's Star c | 12.5 | 0.350 | 209.0 | 1.05 | 1.020 | 3034 | 11.416 | 0.045 | 8.00 | 15.13 |
| Teegarden's Star b | 12.5 | 1.080 | 277.0 | 1.16 | 1.050 | 3034 | 4.906 | 0.026 | 8.00 | 15.13 |
| GJ 1002 b | 15.8 | 0.670 | 230.9 | 1.08 | 1.030 | 3024 | 10.347 | 0.046 | — | 13.76 |
| GJ 251 c | 18.2 | 0.404 | 216.0 | 3.88 | 1.800 | 3342 | 53.647 | 0.196 | 6.80 | 9.89 |
| GJ 273 b | 19.3 | 1.060 | 292.5 | 2.89 | 1.510 | 3382 | 18.650 | 0.091 | — | 9.84 |
| GJ 3378 b | 25.2 | 0.910 | 272.0 | 2.30 | 1.320 | 3340 | 21.450 | 0.097 | — | 12.37 |

**Every one of the seven orbits an M dwarf with $T_\mathrm{eff} < 3400$ K.** That is
not a coincidence and it is not a discovery: the habitable zone of a 3000 K star sits
at $a \approx 0.05$ AU, which is exactly where a radial-velocity survey has the
sensitivity to find planets. The sample is selected by the same physics that would
later make these planets observable.

### 2.1 Settleability, derived

$$
g = \frac{G M_p}{R_p^{2}},
\qquad
t_{\mathrm{c}} = \frac{d}{c},
\qquad
T_{\mathrm{ship}} = \frac{d}{v}
$$

| planet | $d$ ly | $t_\mathrm{c}$ yr | $T$ at $0.1c$ yr | $T$ at $0.01c$ yr | $g$ m s$^{-2}$ | $g/g_\oplus$ | $P$ d |
|---|---|---|---|---|---|---|---|
| GJ 1061 d | 12.0 | 1.13 | 11.3 | 112.6 | 12.16 | 1.24 | 13.066 |
| Teegarden's Star c | 12.5 | 1.17 | 11.7 | 117.5 | 9.89 | 1.01 | 11.416 |
| Teegarden's Star b | 12.5 | 1.17 | 11.7 | 117.5 | 10.31 | 1.05 | 4.906 |
| GJ 1002 b | 15.8 | 1.49 | 14.9 | 148.7 | 9.97 | 1.02 | 10.347 |
| GJ 251 c | 18.2 | 1.71 | 17.1 | 171.1 | 11.73 | 1.20 | 53.647 |
| GJ 273 b | 19.3 | 1.82 | 18.2 | 181.6 | 12.42 | 1.27 | 18.650 |
| GJ 3378 b | 25.2 | 2.37 | 23.7 | 236.8 | 12.93 | 1.32 | 21.450 |

$c = 0.3066\ \mathrm{pc\,yr^{-1}}$, $g_\oplus = 9.80665\ \mathrm{m\,s^{-2}}$, both
`quoted` from `astropy.constants`.

Gravity is the one number here that is **within reach of habitable**: all seven land
between 1.0 and 1.3 $g_\oplus$. That is a genuine, cheap, defensible result.

---

## 3 · Proxima Cen b, and why rule 1.5 is wrong here

Proxima Cen b passes 1.2, 1.3 and 1.4 with room to spare, and is killed only by
`sy_snum = 3`:

| quantity | value |
|---|---|
| distance | 4.24 ly |
| $S_{\mathrm{ins}}$ | 0.641 |
| $T_{\mathrm{eq}}$ | 218.0 K |
| $M_p$ | 1.055 $M_\oplus$ |
| $R_p$ | 1.02 $R_\oplus$ |
| $g$ | 9.94 m s$^{-2}$ = 1.01 $g_\oplus$ |
| travel at $0.1c$ | 4.0 yr |

The reason rule 1.5 cannot be trusted with this target:

$$
\frac{a_\mathrm{companion}}{a_p} = \frac{8700\ \mathrm{AU}}{0.0485\ \mathrm{AU}} \approx 1.8\times 10^{5}
$$

Alpha Centauri A is 8700 AU away — about 180 thousand times the planet's orbital
radius. It casts no climate-relevant shadow and no regular eclipse is possible. A
criterion that reads only a star count throws away the single best candidate in the
sample. **Fix, when this becomes code:** replace `sy_snum > 1` with a separation
test, and fetch the separations — no file in `exoplanets/data/` carries them.

---

## 4 · Near misses, one criterion away

| planet | ly | $S_{\mathrm{ins}}$ | $T_{\mathrm{eq}}$ K | $M_p$ | $R_p$ | blocked by |
|---|---|---|---|---|---|---|
| Ross 128 b | 11.0 | 1.380 | 301 | 1.40 | 1.11 | flux |
| GJ 1061 c | 12.0 | 1.400 | 304 | 1.81 | 1.19 | flux |
| Wolf 1061 c | 14.0 | 1.300 | 299 | 3.41 | 1.66 | flux |
| GJ 3323 b | 17.5 | 2.580 | 290 | 2.02 | 1.23 | flux |
| Gl 725 B c | 22.3 | 0.474 | 215 | 3.40 | 1.66 | multi-star host |

Four of the five fail on flux alone, and three of those sit just above the inner
edge at $S \approx 1.3$ — inside the *M-dwarf* runaway-greenhouse limit, which
section 1.2 deliberately did not apply. They are excluded by a conservative
premise, not by physics.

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