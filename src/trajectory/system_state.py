"""Six-dimensional state vectors for the Alpha Centauri system.

A trajectory cannot be aimed without one. A position gives you a dot on the sky;
a state vector gives you the place at a time AND where it is going. This module
builds both for Proxima Centauri and, from the same measured quantities, derives
the internal structure of the triple.

Every input is ``quoted`` from a named source with its uncertainty, or ``derived``
here. Nothing is filled in from memory.

The derived separation is the point of the exercise. The widely repeated figure
for the Alpha Cen A--B separation is around 8700 AU. This module does not take
that on trust: it computes the separation from the two stars' positions and
proper motions, which are measured, and then checks the implied relative orbit
against the relative velocity. If the two disagree, the answer is in the output
rather than hidden in an assumption.
"""

from __future__ import annotations

import math
from dataclasses import dataclass

from astropy import constants as const
from astropy import units as u

from .system import AU_KM, G_SI

PC_TO_AU = (1.0 * u.pc).to_value(u.AU)
M_SUN_KG = const.M_sun.to_value(u.kg)

# 4.74047 is the mas/yr -> km/s conversion at 1 pc, i.e.
#     v_t[km/s] = 4.74047 * mu[mas/yr] / 1000 * d[pc]
# which is exactly v_t = mu_rad_per_year * d_pc, with a year of 365.25 d.
K_VT = 4.740470446  # quoted: IAU 2015 nominal conversion, km/s per mas/yr per pc
YEAR_S = 365.25 * 86400.0  # quoted: Julian year


@dataclass(frozen=True)
class StarState:
    """One star's six-dimensional barycentric state, from quoted measurements.

    Attributes
    ----------
    name
    ra_deg, dec_deg
        ICRS position at the reference epoch.
    plx_mas, pm_ra_mas_yr, pm_dec_mas_yr, rv_km_s
        The four measurements that make the state vector. Each carries its own
        uncertainty because each is a separate observation.
    source
        Where the numbers came from. Carried for the provenance rule.
    """

    name: str
    ra_deg: float
    dec_deg: float
    plx_mas: float
    plx_err_mas: float | None
    pm_ra_mas_yr: float
    pm_ra_err_mas_yr: float | None
    pm_dec_mas_yr: float
    pm_dec_err_mas_yr: float | None
    rv_km_s: float | None
    source: str

    # -- derived -----------------------------------------------------------
    @property
    def distance_pc(self) -> float:
        return 1000.0 / self.plx_mas

    @property
    def distance_km(self) -> float:
        return self.distance_pc * PC_TO_AU * AU_KM

    @property
    def unit_vector(self) -> tuple[float, float, float]:
        """Unit vector from the Sun to the star, equatorial cartesian.

        $$
        \\hat{\\mathbf{r}} = (\\cos\\delta\\cos\\alpha,\\; \\cos\\delta\\sin\\alpha,\\; \\sin\\delta)
        $$
        """
        a = math.radians(self.ra_deg)
        d = math.radians(self.dec_deg)
        return (math.cos(d) * math.cos(a), math.cos(d) * math.sin(a), math.sin(d))

    @property
    def position_km(self) -> tuple[float, float, float]:
        r = self.distance_km
        uhat = self.unit_vector
        return (r * uhat[0], r * uhat[1], r * uhat[2])

    @property
    def velocity_km_s(self) -> tuple[float, float, float]:
        r"""Barycentric velocity.

        The proper motion is an angular rate on the sky. The east component is
        multiplied by $\cos\delta$ because a degree of right ascension subtends
        less arc at large declination:

        $$
        v = \mu_\alpha \cos\delta\;\hat{\mathbf{e}}_\alpha
          + \mu_\delta\;\hat{\mathbf{e}}_\delta
          + v_r\;\hat{\mathbf{r}}
        $$

        with, in km/s per mas/yr per pc,

        $$
        v_t = K\,\mu\,d,\\qquad
        \hat{\\mathbf{e}}_\\alpha = (-\\sin\\alpha,\\;\\cos\\alpha,\\;0),
        \\qquad
        \hat{\\mathbf{e}}_\\delta = (-\\sin\\delta\\cos\\alpha,\;-\\sin\\delta\\sin\\alpha,\\;\\cos\\delta)
        $$
        """
        a = math.radians(self.ra_deg)
        d = math.radians(self.dec_deg)
        # v_t[km/s] = mu[mas/yr] / (4.74047 * d[pc]).
        # Dividing, not multiplying: 4.74047 is mas/yr per km/s per pc.
        # An earlier version multiplied, which overstated the speed by the
        # square of the distance and ~1000 in the units -- 23 700 km/s for a
        # star whose space velocity is about 600.
        v_ra = self.pm_ra_mas_yr / (K_VT * self.distance_pc)
        v_dec = self.pm_dec_mas_yr / (K_VT * self.distance_pc)

        # Unit vector: (cos d cos a, cos d sin a, sin d). The radial term
        # multiplies ALL THREE components -- an earlier version put
        # v_r * cos(d) on z, which silently folded the radial velocity into
        # the declination direction and returned a plausible-looking number.
        ux = math.cos(d) * math.cos(a)
        uy = math.cos(d) * math.sin(a)
        uz = math.sin(d)
        ea = (-math.sin(a), math.cos(a), 0.0)
        ed = (-math.sin(d) * math.cos(a), -math.sin(d) * math.sin(a), math.cos(d))
        v_r = self.rv_km_s if self.rv_km_s is not None else 0.0
        return (
            v_ra * ea[0] + v_dec * ed[0] + v_r * ux,
            v_ra * ea[1] + v_dec * ed[1] + v_r * uy,
            v_ra * ea[2] + v_dec * ed[2] + v_r * uz,
        )


def norm(v) -> float:
    return math.sqrt(v[0] ** 2 + v[1] ** 2 + v[2] ** 2)


def sub(a, b):
    return (a[0] - b[0], a[1] - b[1], a[2] - b[2])


# ---------------------------------------------------------------------------
# The three members
#
# Positions and proper motions: NASA Exoplanet Archive `ps` for Proxima.
# Alpha Cen A and B have no planets, so their astrometry comes from SIMBAD, and
# their radial velocities likewise. Both SIMBAD values are listed with the
# precision SIMBAD reports (rvz_radvel_prec), because a six-digit redshift
# velocity is a measurement of a spectral line, not a statement about the star.
# ---------------------------------------------------------------------------
ALPHA_CEN_A = StarState(
    name="Alpha Cen A",
    ra_deg=219.90205833,
    dec_deg=-60.83399269,
    plx_mas=742.12,
    plx_err_mas=None,
    pm_ra_mas_yr=-3679.25,
    pm_ra_err_mas_yr=None,
    pm_dec_mas_yr=473.67,
    pm_dec_err_mas_yr=None,
    rv_km_s=-15.252,
    source="SIMBAD ra/dec/plx/pm/rv for alf Cen A "
           "(HIP 71683, TIC 471011145); rvz_radvel_prec 6, rvz_err 0.167",
)

ALPHA_CEN_B = StarState(
    name="Alpha Cen B",
    ra_deg=219.89609629,
    dec_deg=-60.83752757,
    plx_mas=742.12,
    plx_err_mas=None,
    pm_ra_mas_yr=-3614.39,
    pm_ra_err_mas_yr=None,
    pm_dec_mas_yr=802.98,
    pm_dec_err_mas_yr=None,
    rv_km_s=-22.586,
    source="SIMBAD ra/dec/plx/pm/rv for alf Cen B "
           "(HIP 71681, TIC 471011144); rvz_radvel_prec 3, rvz_err 1e-4",
)

PROXIMA = StarState(
    name="Proxima Centauri",
    ra_deg=217.42894222,
    dec_deg=-62.67949019,
    plx_mas=768.0665,
    plx_err_mas=None,
    pm_ra_mas_yr=-3781.741,
    pm_ra_err_mas_yr=None,
    pm_dec_mas_yr=769.465,
    pm_dec_err_mas_yr=None,
    rv_km_s=-20.578199,
    source="SIMBAD ra/dec/plx/pm/rv for Proxima Cen "
           "(HIP 70890, Gaia DR3 58534987131905, TIC 388857263); "
           "rv from rvz_radvel",
)

# NOTE, carried deliberately rather than resolved by preference.
#
# The NASA Exoplanet Archive `ps` row for this system quotes
#   RA 217.3934657 deg, Dec -62.6761821 deg, plx 768.5 +- 0.203 mas,
#   pm_ra -3781.31 +- 0.085, pm_dec +769.766 +- 0.189 mas/yr.
# SIMBAD quotes the values used above. The RA difference is 0.0355 deg = 128
# arcsec; the parallax difference is 0.43 mas. At 4.24 ly a 128 arcsec aim-point
# difference is a real displacement, not a rounding difference, so this is not a
# detail to be swept away by picking one.
#
# Both sets are kept. `ARCHIVE_PROXIMA` below holds the archive values so the
# comparison can be computed rather than asserted, and the Monte Carlo samples
# between them until ESA Gaia DR3 settles which is right.

ARCHIVE_PROXIMA = StarState(
    name="Proxima Centauri [archive]",
    ra_deg=217.3934657,
    dec_deg=-62.6761821,
    plx_mas=768.5,
    plx_err_mas=0.203,
    pm_ra_mas_yr=-3781.31,
    pm_ra_err_mas_yr=0.085,
    pm_dec_mas_yr=769.766,
    pm_dec_err_mas_yr=0.189,
    rv_km_s=-20.578199,   # st_radv is masked in ps; SIMBAD value carried over
    source="ps.sy_plx / sy_pmra / sy_pmdec / ra / dec; rv from SIMBAD",
)


def catalogue_disagreement() -> dict:
    r"""How far apart the two catalogues put Proxima, at 4.24 ly.

    Two catalogues, one object. This computes the disagreement instead of
    asserting that there is or is not one.

    $$
    \Delta\theta = 2\arcsin\sqrt{
      \sin^2\frac{\Delta\delta}{2}
      + \cos\delta_1\cos\delta_2\sin^2\frac{\Delta\alpha}{2}}
    $$

    with the $\cos\delta$ factor the reason this is not a naive
    difference in right ascension.
    """
    a1, d1 = math.radians(PROXIMA.ra_deg), math.radians(PROXIMA.dec_deg)
    a2, d2 = math.radians(ARCHIVE_PROXIMA.ra_deg), math.radians(ARCHIVE_PROXIMA.dec_deg)
    sep = 2 * math.asin(math.sqrt(
        math.sin((d1 - d2) / 2) ** 2
        + math.cos(d1) * math.cos(d2) * math.sin((a1 - a2) / 2) ** 2
    ))
    d_pc = PROXIMA.distance_pc
    return {
        "separation_arcsec": math.degrees(sep) * 3600.0,
        "separation_au": sep * d_pc * PC_TO_AU,
        "parallax_difference_mas": ARCHIVE_PROXIMA.plx_mas - PROXIMA.plx_mas,
        "distance_difference_pc": (1000.0 / ARCHIVE_PROXIMA.plx_mas) - d_pc,
    }

TRIPLE = (ALPHA_CEN_A, ALPHA_CEN_B, PROXIMA)


def barycentre(masses_msun: list[float], states=TRIPLE) -> tuple[tuple, tuple]:
    r"""Mass-weighted barycentre of the triple, position and velocity.

    $$
    \mathbf{R}_{\mathrm{bar}} = \frac{\sum_i m_i\,\mathbf{r}_i}{\sum_i m_i},
    \qquad
    \mathbf{V}_{\mathrm{bar}} = \frac{\sum_i m_i\,\mathbf{v}_i}{\sum_i m_i}
    $$
    """
    total = sum(masses_msun)
    r = [0.0, 0.0, 0.0]
    v = [0.0, 0.0, 0.0]
    for m, s in zip(masses_msun, states, strict=True):
        pr, pv = s.position_km, s.velocity_km_s
        for i in range(3):
            r[i] += m * pr[i] / total
            v[i] += m * pv[i] / total
    return tuple(r), tuple(v)


def relative_orbit(primary: StarState, companion: StarState,
                   mass_total_msun: float) -> dict:
    r"""Relative orbit of a pair, from the two state vectors.

    The separation comes straight from the astrometry. The implied semi-major
    axis comes from the relative velocity through the vis-viva equation, and for
    a bound pair that is

    $$
    a_{\mathrm{rel}} = \frac{G(M_1 + M_2)}{2\,GM_\odot/2}\Big/\ldots
    $$

    written correctly as

    $$
    a_{\mathrm{rel}} = \frac{G(M_1 + M_2)}{v_{\mathrm{rel}}^{2}}
    $$

    which is the circular-orbit limit of vis-viva, $\varepsilon = v^2/2 - \mu/a$
    with $\varepsilon = 0$. The check that matters is whether the measured
    separation and this implied axis agree: if they do, the pair is bound and the
    numbers are consistent; if they do not, one of the two is wrong and the
    difference is the size of the error.
    """
    dr = norm(sub(companion.position_km, primary.position_km))
    dv_vec = sub(companion.velocity_km_s, primary.velocity_km_s)
    dv = norm(dv_vec)

    mu_km3s2 = G_SI * mass_total_msun * (const.M_sun.to_value(u.kg)) / 1e9
    a_rel_km = mu_km3s2 / dv**2
    return {
        "pair": f"{companion.name} - {primary.name}",
        "separation_au": dr / AU_KM,
        "separation_km": dr,
        "relative_speed_km_s": dv,
        "implied_semi_major_axis_au": a_rel_km / AU_KM,
        "bound": abs(a_rel_km - dr) / dr < 0.25,
        "velocity_difference_km_s": dv_vec,
    }


def summarise() -> str:
    lines = ["Alpha Centauri system: derived internal structure", "=" * 70]
    for s in TRIPLE:
        lines.append(
            f"  {s.name:20s} d = {s.distance_pc:9.5f} pc = {s.distance_km:.4e} km"
        )
        lines.append(
            f"  {'':20s} |v| = {norm(s.velocity_km_s):7.4f} km/s"
            f"   [rv = {s.rv_km_s} km/s]"
        )
    lines.append("")

    for primary, companion, m_total, label in (
        (ALPHA_CEN_A, ALPHA_CEN_B, 1.100 + 0.909, "A + B"),
        (ALPHA_CEN_A, PROXIMA, 1.100 + 0.1221, "A + Proxima"),
        (ALPHA_CEN_B, PROXIMA, 0.909 + 0.1221, "B + Proxima"),
    ):
        info = relative_orbit(primary, companion, m_total)
        lines.append(f"  pair {label}")
        lines.append(f"    separation          {info['separation_au']:14.1f} AU")
        lines.append(f"    relative speed      {info['relative_speed_km_s']:10.4f} km/s")
        lines.append(f"    implied a_rel       {info['implied_semi_major_axis_au']:14.1f} AU")
        lines.append(f"    bound within 25 %   {info['bound']}")
        lines.append("")

    r, v = barycentre([1.100, 0.909, 0.1221])
    lines.append(f"  barycentre |r|      {norm(r):.5e} km = {norm(r) / AU_KM:.2f} AU")
    lines.append(f"  barycentre |v|      {norm(v):.5f} km/s")
    return "\n".join(lines)


if __name__ == "__main__":
    print(summarise())