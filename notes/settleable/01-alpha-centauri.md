# Alpha Centauri

**4.24 light-years. The nearest known planet to Earth.** First of the settleable
systems, and the one the first-pass filter got wrong.

The NASA Exoplanet Archive row for this system is filed under the name
**`Proxima Cen`** with `sy_snum = 3` — Proxima is the M5.5 V member of the
Alpha Centauri triple. The archive has no row named "Alpha Centauri", so every
query in this workspace that filters on the string "Alpha Cen" returns nothing.

---

## 1 · Why the first pass missed it

The filter in `../habitable-30ly.md` §1.5 rejected any host with more than one
star. Proxima Cen b failed on that rule **and nothing else**:

| criterion | Proxima Cen b | verdict |
|---|---|---|
| distance ≤ 30 ly | 4.2439 ly | pass |
| $0.35 \le S_{\mathrm{ins}} \le 1.11$ | 0.641 | pass |
| $200 \le T_{\mathrm{eq}} \le 320$ K | 218.0 K | pass |
| $0.3 \le M_p \le 5.0\,M_\oplus$ | 1.055 | pass |
| $R_p \le 1.8\,R_\oplus$ | 1.020 | pass |
| $n_\mathrm{stars} = 1$ | 3 | **fail — the wrong reason** |

The star-count rule is a proxy for "will a close companion wreck the climate and
the transits". The archive stores only a count and never a separation, so the rule
cannot tell a $0.05$ AU binary from a $10\,000$ AU one. **In this filter the
count is now a flag, not an exclusion**, and §6 records what has to replace it.

---

## 2 · The system

| quantity | value | provenance |
|---|---|---|
| archive row name | `Proxima Cen` | quoted, `hostname` |
| component | third member of the Alpha Centauri triple | `derived` from `sy_snum` = 3 |
| spectral type | M5.5 V | quoted `st_spectype` |
| $T_\mathrm{eff}$ | 2900 K | quoted `st_teff` |
| $M_\star$ | 0.1221 $M_\odot$ | quoted `st_mass` |
| $R_\star$ | 0.141 $R_\odot$ | quoted `st_rad` |
| distance | 1.30119 pc = 4.2439 ly | quoted `sy_dist`; ly `derived` at 3.261563 ly/pc |
| parallax | 0.7685 mas | `derived`, $1/\mathrm{pc}$ |
| $V$, $K$, Gaia | 11.01, 4.384, 8.954 | quoted `sy_vmag`, `sy_kmag`, `sy_gaiamag` |
| number of stars | 3 | quoted `sy_snum` |
| $[\mathrm{Fe}/\mathrm{H}]$ | **masked** | `st_met` |
| age | **masked** | `st_age` |

$$\alpha\ (\mathrm{J2000}) = 217.3934657^\circ = \text{14h29m34.43s},\qquad
\delta\ (\mathrm{J2000}) = -62.6761821^\circ = \text{-62°40′34.26″}$$

$$
(l, b) = (313.9260,\ -1.9181)\ \mathrm{deg}
$$

`derived`, astropy `SkyCoord.galactic`, ICRS → galactic. $|b| < 2^\circ$: this
system sits essentially in the galactic plane, which is where a 4.2 ly M dwarf has
to be.

---

## 3 · The planets

$$
P^{2} = \frac{4\pi^{2} a^{3}}{G\!\left(M_\star + M_p\right)},\qquad
T_{\mathrm{eq}} = T_\star\left(\frac{R_\star}{2a}\right)^{\!1/2}\left(1-A\right)^{\!1/4},
\qquad
g = \frac{G M_p}{R_p^{2}}
$$

$$
\begin{array}{lrrrrrrr}
\text{planet} & P\;[\mathrm{d}] & a\;[\mathrm{AU}] & M_p\;[M_\oplus] & R_p\;[R_\oplus] &
S_{\mathrm{ins}} & T_{\mathrm{eq}}\;[\mathrm{K}] & g\;[\mathrm{m\,s^{-2}}] \\
\hline
\text{b} & 11.18465 & 0.04848 & 1.055 & 1.020 & 0.641 & 218.0 & 9.936 \\
\text{d} & 5.12338 & 0.02881 & 0.260 & 0.692 & 1.814 & 282.0 & 5.320
\end{array}
$$

$$
\begin{array}{lrr}
\text{planet} & g/g_\oplus & t_c = d/c\;[\mathrm{yr}] \\
\hline
\text{b} & 1.013 & 0.399 \\
\text{d} & 0.542 & 0.399
\end{array}
$$

`derived`, astropy `constants`: $M_\oplus = 5.9722\times10^{24}$ kg,
$R_\oplus = 6.371\times10^{6}$ m, $G = 6.67430\times10^{-11}$ m³ kg⁻¹ s⁻²,
$c = 0.3066$ pc/yr, $g_\oplus = 9.80665$ m s⁻².

**b is the one that matters**, and the margin is not large: $S = 0.641$ sits at
0.64 of Earth's flux and $g = 1.013\,g_\oplus$. Both are inside the habitable
margin on a first pass. The $A = 0$ premise both inherit is the archive's own
convention for `pl_eqt`, and §6.2 explains why it cannot be turned into an
albedo measurement here.

**d is too light and too hot.** $M = 0.26\,M_\oplus$ is below the mass that keeps
a thick atmosphere over Gyr, and $S = 1.814$ is 1.8 times Earth's flux. It fails
two criteria, so it is not coming back when the star-count rule is fixed.

---

## 4 · Transit prospects — `derived`, not observed

No transit for either planet exists in `data/transits/transiting_confirmed.ecsv`.
Both were found by radial velocity. That does not make them unobservable:

$$
\delta = \left(\frac{R_p}{R_\star}\right)^{2},
\qquad
R_\oplus = 0.009168\,R_\odot
$$

$$
T_{14} = \frac{P}{\pi}\,\frac{R_\star}{a}
$$

| planet | $R_p/R_\star$ | $\delta$ [%] | $T_{14}$ [h] |
|---|---|---|---|
| Proxima Cen b | 0.0663 | **0.440** | 1.156 |
| Proxima Cen d | 0.0450 | 0.202 | 0.891 |

**Central crossing, uniform brightness, circular orbit.** $T_{14}$ is the total
(first-to-fourth contact) duration; a grazing geometry gives both a shallower dip
and a shorter one. A 0.44 % signal on a $V = 11.01$ star is an ordinary TESS-class
measurement — and it has not been made from these files, so it is a prediction, not
a result.

---

## 5 · Primary sources

| what | citation | link |
|---|---|---|
| discovery of b | Anglada-Escudé et al. 2016 | https://ui.adsabs.harvard.edu/abs/2016Natur.536..437A/abstract |
| adopted parameters, b and d | Suárez Mascareño et al. 2025 | https://ui.adsabs.harvard.edu/abs/2025A&A...700A..11M/abstract |
| discovery of d | Suárez Mascareño et al. 2025 | https://ui.adsabs.harvard.edu/abs/2025A&A...700A..11M/abstract |
| discovery facility, b | European Southern Observatory | quoted `disc_facility` |
| discovery facility, d | La Silla Observatory | quoted `disc_facility` |

Both planets: `discoverymethod` = `Radial Velocity`. b in 2016, d in 2025.

---

## 6 · What is still unknown

1. **No transit timing.** No ephemeris epoch and no period uncertainty exist in
   these files, only `pl_orbper`. Any statement about *when* Proxima Cen b
   transits — and therefore whether it is observable from a given site — requires
   numbers this workspace does not hold.
2. **The albedo of b is not measurable from these files, and the reason is
   worth stating precisely.** $T_\mathrm{eq} = 218$ K against the bare
   $A = 0$ value computed from the quoted $T_\mathrm{eff}$, $R_\star$ and $a$:

   $$
   T_\star\sqrt{\frac{R_\star}{2a}} = 2900\sqrt{\frac{0.141\times0.0046505}{2\times0.04848}} = 238.48\ \mathrm{K}
   $$

   where $0.0046505\ \mathrm{AU} = 1\,R_\odot$. **An earlier version of this
   entry divided $R_\star$ in solar radii by $a$ in AU without converting, and
   reported 3 390 K** — high by 14.7×, which is exactly
   $1/\sqrt{R_\odot/\mathrm{AU}}$ — then concluded from that figure that 218 K
   lay "far below" a bare equilibrium value and implied a high albedo.

   The true ratio is 238.48/218.00 = 1.094, and the resulting 0.302 is **not**
   an atmospheric constraint. Proxima d, at 0.02881 AU and 2.83× b's received
   flux, yields 0.310; across the 636 stars in
   `data/transits/exoplanets_pscomp.ecsv` with two or more planets carrying
   these columns, the implied albedo is flat inside a star (median spread
   0.0035) and ranges from 0.000 to 0.90 between stars. A surface property
   does not behave that way. The discrepancy is between `pl_eqt` — derived by
   the archive from the discovery reference's $L_\star$ — and `st_teff`/`st_rad`
   from the host-star table, and it is absorbed by
   $R_\star = 0.1178\,R_\odot$ against the quoted $0.141 \pm 0.021$, or
   1.10 $\sigma$. `notes/mission/orbiter-paper-report.md` §3.7 works this
   through; `implied_albedo_is_per_star` in `src/trajectory/arrival.py` is the
   test.
3. **Eccentricity is adopted, not measured.** The archive's `ps` table *does* carry
   `pl_orbeccen`, and for Proxima Cen b it reads $e = 0.0$ **with no error bar**.
   An earlier version of this file claimed the column did not exist; that was true
   of the local PSCompPars snapshot and false of the archive. The honest statement
   is that circular is an assumption with no published uncertainty behind it.
4. **No stellar age, no metallicity.** Both masked. An M dwarf of unknown age and
   unknown $[\mathrm{Fe}/\mathrm{H}]$ is an unconstrained host for a biosignature
   argument.
5. **No radial-velocity time series.** `data/rv/` is empty. The mass $1.055\,M_\oplus$
   rests on a published semi-amplitude and a stellar mass that enters cubed.
6. **The separation that would rescue or condemn this system is not in any file
   here.** $n_\mathrm{stars} = 3$ says Proxima is part of a triple and nothing
   about how far the other members are. §1 used a literature figure for the
   companion separation; that figure is **not** in `exoplanets/data/` and must be
   sourced before it is relied on. Fetching it is the single highest-value missing
   datum in this file.
7. **Tidal locking is expected, not measured.** $P = 11.18$ d at $0.048$ AU means
   one face toward the star almost certainly. Nothing in these files measures
   rotation.
8. **No atmosphere, no magnetic field, no tectonics, no water.** At 4.24 ly the
   nearest planet is still a target, not a place.