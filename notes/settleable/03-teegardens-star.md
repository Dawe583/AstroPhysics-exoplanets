# Teegarden's Star

**12.49 light-years.** M7.0 V, the faintest star in this whole list at $V = 15.13$
and still the second-nearest. Three planets, **two** of which pass — the only
system in the settleable set with more than one survivor.

---

## 1 · The system

| quantity | value | provenance |
|---|---|---|
| spectral type | M7.0 V | quoted `st_spectype` |
| $T_\mathrm{eff}$ | 3034 K | quoted `st_teff` |
| $M_\star$ | 0.097 $M_\odot$ | quoted `st_mass` |
| $R_\star$ | 0.120 $R_\odot$ | quoted `st_rad` |
| distance | 3.83078 pc = 12.4943 ly | quoted `sy_dist`; ly `derived` at 3.261563 ly/pc |
| parallax | 0.2610 mas | `derived`, $1/\mathrm{pc}$ |
| $V$, $K$, Gaia | 15.13, 7.585, 12.275 | quoted `sy_vmag`, `sy_kmag`, `sy_gaiamag` |
| $[\mathrm{Fe}/\mathrm{H}]$ | −0.11 dex | quoted `st_met` |
| age | 8.0 Gyr | quoted `st_age` |
| number of stars | 1 | quoted `sy_snum` |

$$\alpha\ (\mathrm{J2000}) = 43.2691449^\circ = \text{02h53m04.59s},\qquad
\delta\ (\mathrm{J2000}) = 16.8649024^\circ = \text{+16°51′53.65″}$$

$$
(l, b) = (160.2901,\ -37.0313)\ \mathrm{deg}
$$

$M_\star = 0.097\,M_\odot$ is the lowest of the eight systems here, and with it goes
the longest main-sequence lifetime of the sample.

---

## 2 · The planets

$$
P^{2} = \frac{4\pi^{2} a^{3}}{G\!\left(M_\star + M_p\right)},\qquad
T_{\mathrm{eq}} = T_\star\left(\frac{R_\star}{2a}\right)^{\!1/2}\left(1-A\right)^{\!1/4},
\qquad
g = \frac{G M_p}{R_p^{2}}
$$

$$
\begin{array}{lrrrrrrr}
\text{planet} & P\;[\mathrm{d}] & a\;[\mathrm{AU}] & M_p\;[M_\oplus] & R_p\;[R_\oplus] &
S_{\mathrm{ins}} & T_{\mathrm{eq}}\;[\mathrm{K}] & g/g_\oplus \\
\hline
\text{b} & 4.90634 & 0.02590 & 1.16 & 1.050 & 1.080 & 277.0 & 1.051 \\
\text{c} & 11.41600 & 0.04550 & 1.05 & 1.020 & 0.350 & 209.0 & 1.008 \\
\text{d} & 26.13000 & 0.07910 & 0.82 & 0.954 & 0.120 & 159.0 & 0.900
\end{array}
$$

$$
\begin{array}{lrr}
\text{planet} & t_c = d/c\;[\mathrm{yr}] & \text{status} \\
\hline
\text{b} & 1.196 & \text{passes} \\
\text{c} & 1.196 & \text{passes, on the inner edge, } S = 0.350 \\
\text{d} & 1.196 & \text{fails on flux and temperature, } S = 0.120,\ T_{\mathrm{eq}} = 159\ \mathrm{K}
\end{array}
$$

`derived`, astropy `constants`. **c sits exactly on the conservative inner limit**
$S_\mathrm{in} = 0.35$ — it passes by the last digit printed. Any tightening of the
band removes it, and it is the coldest survivor in the sample.

---

## 3 · Transit prospects — `derived`, not observed

No transit exists for any of the three in `data/transits/transiting_confirmed.ecsv`.

$$
\delta = \left(\frac{R_p}{R_\star}\right)^{2},
\qquad
T_{14} = \frac{P}{\pi}\,\frac{R_\star}{a}
$$

| planet | $R_p/R_\star$ | $\delta$ [%] | $T_{14}$ [h] |
|---|---|---|---|
| Teegarden's Star b | 0.0802 | 0.644 | 0.808 |
| Teegarden's Star c | 0.0779 | 0.607 | 1.070 |
| Teegarden's Star d | 0.0729 | 0.531 | 1.408 |

Central crossing, uniform brightness, circular orbit. The small $R_\star$ makes the
ratio generous, and $V = 15.13$ makes it hard. Which effect wins is an empirical
question these files cannot answer.

---

## 4 · Primary sources

| what | citation | link |
|---|---|---|
| discovery of b, c | Zechmeister et al. 2019 | https://ui.adsabs.harvard.edu/abs/2019A&A...627A..49Z/abstract |
| adopted parameters, b and c | Dreizler et al. 2024 | https://ui.adsabs.harvard.edu/abs/2024A&A...684A.117D/abstract |
| discovery of d; adopted parameters | Dreizler et al. 2024 | https://ui.adsabs.harvard.edu/abs/2024A&A...684A.117D/abstract |
| discovery facility, b and c | Calar Alto Observatory | quoted `disc_facility` |
| discovery facility, d | Multiple Observatories | quoted `disc_facility` |

`discoverymethod` = `Radial Velocity`. b and c in 2019, d in 2024.

---

## 5 · What is still unknown

1. **No ephemeris** — `pl_orbper` alone, no epoch, no uncertainty.
2. **Eccentricity is adopted, and both survivors sit on the boundary because of
   it.** `ps` gives $e = 0.03 \pm 0.04$ for b ($\omega = 338^\circ$) and
   $e = 0.04 \pm 0.07$ for c ($\omega = 301^\circ$). The apsidal insolation range is
   $1.048$–$1.113$ for b and $0.336$–$0.364$ for c — **both cross the band edge**, so
   each planet spends part of every orbit just outside $0.35 \le S \le 1.11$.
3. **b and c pass by a thin margin.** b is at $S = 1.08$ against an outer limit of
   1.11; c is at $S = 0.350$ against an inner limit of 0.35. Both are one step from
   falling out, and the band itself is a conservative solar scaling rather than an
   M-dwarf one.
4. **$T_\mathrm{eq}$ assumes $A = 0$.** The bare values are 314.9, 237.6 and
   180.2 K for b, c and d against the quoted 277, 209 and 159 K — 13–14 % above
   each, not the "several hundred kelvin" an earlier version of this entry
   claimed. That claim came from dividing $R_\star$ in solar radii by $a$ in AU
   without converting, off by 14.7×. The corrected quotient is a uniform 0.40
   for all three planets of this star, which is the tell: an albedo belongs to a
   surface, and b at 0.026 AU and d at 0.079 AU receive fluxes differing by 2.8×
   yet return the same number. It is a stellar-parameter offset, not an
   atmosphere. See `notes/mission/orbiter-paper-report.md` §3.7.
5. **No radial-velocity time series.** `data/rv/` is empty.
6. **The radii are mass-radius inferences**; none of these planets transits.
7. **d is the coldest survivor rejected**: $T_\mathrm{eq} = 159$ K and $S = 0.120$,
   which is a plausible snowball-planet regime rather than a habitable one. Nothing
   in these files constrains its atmosphere.
8. **At $V = 15.13$ this is the faintest target in the set.** A $0.6\ \%$ transit
   there is a real instrumental question, and none of these files holds a noise
   estimate that would answer it.
9. **No atmosphere, magnetic field, tectonics or water** at 12.5 ly.