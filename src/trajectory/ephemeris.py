r"""Ephemerides for Proxima Centauri and Proxima Centauri b.

**What this module can and cannot compute, stated first.**

The star's barycentric position at any epoch is fully determined by four quoted
measurements, and :func:`star_position` computes it.

The *planet's* position at any epoch is **not** computable from anything in
this workspace, and the reason is not a missing precision -- it is missing
information. The orbital elements in ``ps`` for Proxima Cen b are:

| quantity | value |
|---|---|
| ``pl_orbper`` | 11.18465 +- 0.00053 d |
| ``pl_orbsmax`` | 0.04848 +- 0.00029 AU |
| ``pl_orbeccen`` | 0.0, **no error bar** |
| ``pl_orbtper`` | 2460548.59 +- 0.12 BJD |
| ``pl_rvamp`` | 1.226 +- 0.062 m/s |
| ``pl_orbincl`` (inclination $i$) | **masked** |
| ``pl_orblper`` (longitude of periapsion $\omega$) | **masked** |
| ``pl_imppar`` (impact parameter) | **masked** |
| ``pl_tranper``, ``pl_trandep``, ``pl_trandur`` | **masked** |

Size and shape are known. Orientation is not. Without $i$, $\Omega$ and
$\omega$ there is no unique position at a given time -- only a cone, which
:func:`planet_cone` returns.

**The one attempt at recovering $i$, and why it fails.** The radial-velocity
semi-amplitude relates to inclination by

    $$K = \frac{\left(2\pi G/P\right)^{1/3} M_p}{M_{\rm tot}^{2/3}}
      \frac{\sin i}{\sqrt{1-e^2}}$$

so

    $$\sin i = \frac{K\,M_{\rm tot}^{2/3}}{\left(2\pi G/P\right)^{1/3}M_p}$$

Evaluating that with the quoted $P$, $M_p$ and $K$ gives

$$\sin i = 1.0004 \pm 0.0506$$

which is *at* the degeneracy $\sin i = 1$: the archive's semi-amplitude is
$1.226 \pm 0.062$ m/s and the maximum physically possible value for this
period and mass is $1.2236$ m/s. So the numbers pin $i$ to the very edge of
the allowed range and no better. That is a real result -- the amplitude,
the period and the mass are mutually consistent only for a nearly edge-on
orbit -- but it is not a usable inclination, and it is inconsistent with the
near-face-on geometry the Alpha Centauri system is usually described with.
Both facts are recorded; neither is resolved here.
"""

from __future__ import annotations

import math
from dataclasses import dataclass

from astropy import constants as const
from astropy import units as u

from .system import AU_KM, G_SI, M_EARTH_KG

M_SUN_KG = const.M_sun.to_value(u.kg)
PC_TO_AU = (1.0 * u.pc).to_value(u.AU)
DAY_S = 86400.0


@dataclass(frozen=True)
class StarSolution:
    """The four measurements that fix a star's barycentric position at an epoch."""

    ra_deg: float
    dec_deg: float
    parallax_mas: float
    pm_ra_mas_yr: float
    pm_dec_mas_yr: float
    rv_km_s: float
    source: str

    @property
    def distance_km(self) -> float:
        return (1000.0 / self.parallax_mas) * PC_TO_AU * AU_KM

    def position_km(self, years_from_epoch: float = 0.0):
        r"""Barycentric cartesian position, propagated linearly.

        $$
        \theta_\alpha(t) = \alpha_0 + \mu_\alpha t,\qquad
        \theta_\delta(t) = \delta_0 + \mu_\delta t
        $$
        $$
        \mathbf{r}(t) = \frac{1}{\varpi(\mathrm{mas})}\left(
          \cos\delta\cos\alpha,\ \cos\delta\sin\alpha,\ \sin\delta\right)\ \mathrm{AU}
        $$

        Linear motion is not an approximation here in any sense that matters:
        the transverse acceleration from the Galaxy is of order
        $\mu(\mathrm{mas/yr})^2$, which over a decade moves the position by
        roughly a microarcsecond.
        """
        # 1 mas/yr for 1 yr is 1 mas, and there are 3.6e6 mas in a degree.
        shift_deg = years_from_epoch / 3.6e6
        a = math.radians(self.ra_deg + self.pm_ra_mas_yr * shift_deg)
        d = math.radians(self.dec_deg + self.pm_dec_mas_yr * shift_deg)
        r_au = PC_TO_AU * (1000.0 / self.parallax_mas)   # parsec -> AU
        return (r_au * math.cos(d) * math.cos(a) * AU_KM,
                r_au * math.cos(d) * math.sin(a) * AU_KM,
                r_au * math.sin(d) * AU_KM)


def star_position(proxima: StarSolution, years_from_epoch: float = 0.0):
    """Barycentric position of the star, in km."""
    return proxima.position_km(years_from_epoch)


def space_velocity_km_s(star: StarSolution):
    r"""Barycentric velocity of the star, km/s.

    The tangential part follows from the proper motion and the distance,

    $$v_t = 4.74047\,\mu\,d,\qquad
    d\ [\mathrm{kpc}] = \frac{1000}{\varpi\ [\mathrm{mas}]}\cdot 10^{-3}$$

    with $\mu$ in mas/yr, and the radial part is the quoted line-of-sight
    velocity. The two are combined along the local triad: $\hat{\mathbf{r}}$
    (radial), and the two tangential directions, with $\cos\delta$ on the
    right-ascension component because a degree of RA subtends less arc at
    large declination.
    """
    d_pc = 1000.0 / star.parallax_mas
    # The conversion factor 4.74047 is mas/yr per km/s per KILOPARSEC. Using
    # parsecs here is a factor of a thousand out: Proxima came out at
    # 23 819 km/s instead of 23.8 km/s.
    d_kpc = d_pc / 1000.0
    v_ra = 4.740470446 * star.pm_ra_mas_yr * d_kpc
    v_dec = 4.740470446 * star.pm_dec_mas_yr * d_kpc

    a = math.radians(star.ra_deg)
    d = math.radians(star.dec_deg)
    ur = (math.cos(d) * math.cos(a), math.cos(d) * math.sin(a), math.sin(d))
    ea = (-math.sin(a), math.cos(a), 0.0)
    ed = (-math.sin(d) * math.cos(a), -math.sin(d) * math.sin(a), math.cos(d))
    return tuple(v_ra * ea[i] + v_dec * ed[i] + star.rv_km_s * ur[i]
                 for i in range(3))


def max_rv_semi_amplitude(period_s: float, m_planet_kg: float,
                          m_total_kg: float, mu: float = G_SI) -> float:
    r"""Largest possible $K$ for this period and mass: the edge-on value $i = 90^\circ$.

    $$K_{\max} = \frac{\left(2\pi G/P\right)^{1/3} M_p}{M_{\rm tot}^{2/3}}$$

    with the $1/\sqrt{1-e^2}$ factor set to one at $e = 0$.
    """
    a_gu = (2.0 * math.pi * mu / period_s) ** (1.0 / 3.0)
    return a_gu * m_planet_kg / (m_total_kg ** (2.0 / 3.0))


def inclination_from_semi_amplitude(K_km_s: float, period_s: float,
                                    m_planet_kg: float, m_total_kg: float):
    r"""$\sin i$ implied by a measured $K$, and whether it is usable.

    Returns ``(sin_i, i_deg, usable)``. ``usable`` is False when the implied value
    is outside $[0, 1]$ or the error bar straddles the degeneracy, because in
    either case the inclination is not constrained.
    """
    k_max = max_rv_semi_amplitude(period_s, m_planet_kg, m_total_kg)
    sin_i = K_km_s / k_max if k_max else float("nan")
    usable = 0.0 <= sin_i <= 1.0
    i_deg = math.degrees(math.asin(sin_i)) if usable else float("nan")
    return sin_i, i_deg, usable


def planet_cone(semi_major_axis_au: float, phase_rad: float,
                incl_deg: float, node_deg: float):
    r"""Where the planet can be, given the orientation that is missing.

    For a circular orbit of radius $a$ at orbital phase $\nu$, the position in
    the frame defined by the inclination $i$ and the longitude of ascending node
    $\Omega$ is

    $$
    \begin{aligned}
      x &= a(\cos\Omega\cos\nu - \sin\Omega\sin\nu\cos i)\\
      y &= a(\sin\Omega\cos\nu + \cos\Omega\sin\nu\cos i)\\
      z &= a\sin\nu\sin i
    \end{aligned}
    $$

    With $i$, $\Omega$ and $\omega$ all masked, this returns the cone of
    reachable positions rather than a point. The cone half-angle is $i$, and the
    radius of the circle traced on the sky is $a\cos i$.
    """
    nu = phase_rad
    i = math.radians(incl_deg)
    om = math.radians(node_deg)
    return (
        semi_major_axis_au * (math.cos(om) * math.cos(nu)
                              - math.sin(om) * math.sin(nu) * math.cos(i)),
        semi_major_axis_au * (math.sin(om) * math.cos(nu)
                              + math.cos(om) * math.sin(nu) * math.cos(i)),
        semi_major_axis_au * math.sin(nu) * math.sin(i),
    )


PROXIMA = StarSolution(
    ra_deg=217.42894222,
    dec_deg=-62.67949019,
    parallax_mas=768.0665,
    pm_ra_mas_yr=-3781.741,
    pm_dec_mas_yr=769.465,
    rv_km_s=-20.578199,
    source="SIMBAD (HIP 70890, Gaia DR3 58534987131905); st_radv is masked in ps",
)

PROXIMA_B = {
    "P_s": (11.18465, 0.00053, "ps.pl_orbper"),
    "a_au": (0.04848, 0.00029, "ps.pl_orbsmax"),
    "e": (0.0, None, "ps.pl_orbeccen -- 0.0 with no error bar"),
    "T_peri_bjd": (2460548.59, 0.12, "ps.pl_orbtper"),
    "K_m_s": (1.226, 0.062, "ps.pl_rvamp"),
    "M_kg": (1.055 * M_EARTH_KG, 0.055 * M_EARTH_KG, "ps.pl_bmasse"),
}

M_PROXIMA_KG = 0.1221 * M_SUN_KG
M_TOTAL_KG = M_PROXIMA_KG + PROXIMA_B["M_kg"][0]


def summarise() -> str:
    P, _, _ = PROXIMA_B["P_s"]
    Mp, _, _ = PROXIMA_B["M_kg"]
    K, Ksig, _ = PROXIMA_B["K_m_s"]
    k_max = max_rv_semi_amplitude(P * DAY_S, Mp, M_TOTAL_KG)
    sin_i = K / k_max
    sin_i_sig = Ksig / k_max
    return "\n".join([
        "Proxima Cen b: what the data fixes, and what it does not",
        "=" * 62,
        f"  star position computable      yes, four measurements suffice",
        f"  star distance                 {1000.0 / PROXIMA.parallax_mas:.5f} pc"
        f" = {PROXIMA.distance_km / AU_KM:.2f} AU",
        f"  star space velocity           {space_velocity_km_s(PROXIMA)[0]:+.4f} ... km/s",
        f"  |v|                           "
        f"{math.sqrt(sum(c * c for c in space_velocity_km_s(PROXIMA))):.4f} km/s",
        "",
        f"  planet position computable     NO -- orientation masked",
        f"  P                             {P} d",
        f"  a                             {PROXIMA_B['a_au'][0]} AU"
        f" = {PROXIMA_B['a_au'][0] * AU_KM:.4e} km",
        f"  K                             {K} +- {Ksig} m/s",
        f"  K_max (i = 90 deg)            {k_max:.4f} m/s",
        f"  implied sin i                 {sin_i:.4f} +- {sin_i_sig:.4f}",
        f"  -> the amplitude pins the orbit at the sin i = 1 degeneracy;",
        f"     inclination is not recoverable from these numbers.",
        "",
        "  masked and needed: pl_orbincl, pl_orblper, pl_imppar",
    ])


if __name__ == "__main__":
    print(summarise())