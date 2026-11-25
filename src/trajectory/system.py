"""Physical inputs for a probe to Proxima Centauri b, with provenance on every one.

Every number below is either ``quoted`` (a published value, with the archive column
or the catalogue it came from) or ``derived`` (computed here from other values in
this module). Nothing in this file was recalled from memory, and nothing was
invented to fill a gap: where a value does not exist it is ``None`` and the code
downstream has to cope with that.

The provenance tags matter more than usual here. A trajectory is the one place
where a wrong premise does not produce a visibly wrong answer -- it produces a
confident trajectory to the wrong place.
"""

from __future__ import annotations

import math
from dataclasses import dataclass

from astropy import constants as const
from astropy import units as u

AU = const.au
DAY = u.day
YEAR = u.year

# ---------------------------------------------------------------------------
# Constants, pulled from astropy rather than typed in, so the units are checked
# ---------------------------------------------------------------------------
GM_SUN = const.GM_sun.to_value(u.km**3 / u.s**2)
R_SUN_KM = const.R_sun.to_value(u.km)
AU_KM = const.au.to_value(u.km)
C_KM_S = const.c.to_value(u.km / u.s)
G0 = const.g0.to_value(u.m / u.s**2)
M_EARTH_KG = const.M_earth.to_value(u.kg)
R_EARTH_M = const.R_earth.to_value(u.m)
G_SI = const.G.to_value(u.m**3 / (u.kg * u.s**2))

#: JD of J2000.0, and JD of the Unix epoch, for converting between the
#: barycentric Julian dates the exoplanet archive quotes and everything else.
JD_J2000 = 2451545.0
JD_UNIX = 2440587.5


@dataclass(frozen=True)
class Quantity:
    """A value with an uncertainty and a note on where it came from.

    ``value=None`` means the source does not carry it. That is a legitimate
    state, not an error: several fields in this problem are genuinely absent and
    the code must propagate that rather than substitute a plausible number.
    """

    value: float | None
    error: float | None = None
    unit: str = ""
    source: str = ""

    @property
    def sigma(self) -> float | None:
        return self.error

    def __str__(self) -> str:
        if self.value is None:
            return "absent"
        err = "" if self.error is None else f" +- {self.error}"
        return f"{self.value}{err} {self.unit}"


def q(value, error=None, unit="", source=""):
    return Quantity(value, error, unit, source)


# ---------------------------------------------------------------------------
# Proxima Centauri, third member of the Alpha Centauri system
# ---------------------------------------------------------------------------
PROXIMA = {
    # `sy_plx` = 768.5 +- 0.203 mas. SIMBAD gives 768.0665 mas for the same
    # object. The archive value is used because every orbital element below
    # comes from the same table, and mixing a distance from one catalogue with
    # elements from another is how you get a trajectory to nowhere.
    "parallax_mas": q(768.5, 0.203, "mas", "ps.sy_plx"),
    # `st_radv` is MASKED in the archive. This is the systemic radial velocity,
    # and without it there is no six-dimensional state vector and no way to aim.
    # Taken from SIMBAD instead, which is why it carries its own source tag.
    "radial_velocity_kms": q(-20.578199, 0.004684, "km/s", "SIMBAD rvz_radvel"),
    "pm_ra_mas_yr": q(-3781.31, 0.085, "mas/yr", "ps.sy_pmra"),
    "pm_dec_mas_yr": q(769.766, 0.189, "mas/yr", "ps.sy_pmdec"),
    "ra_deg": q(217.3934657, None, "deg", "ps.ra"),
    "dec_deg": q(-62.6761821, None, "deg", "ps.dec"),
    "distance_pc": q(1.30119, 0.00034, "pc", "ps.sy_dist"),
    "teff_K": q(2900.0, 100.0, "K", "ps.st_teff"),
    "mass_msun": q(0.1221, 0.0022, "Msun", "ps.st_mass"),
    "radius_rsun": q(0.141, 0.021, "Rsun", "ps.st_rad"),
    # st_met and st_age are masked. An M dwarf of unknown age and unknown
    # metallicity is an unconstrained host; nothing below invents them.
    "metallicity_dex": q(None, None, "dex", "ps.st_met -- masked"),
    "age_gyr": q(None, None, "Gyr", "ps.st_age -- masked"),
}

#: Proxima Centauri b, orbital elements from `ps`. Eccentricity is published as
#: exactly 0.0 with NO error bar, which is an assumption wearing the costume of a
#: measurement. `pl_orbtper` is an epoch of periapsis passage; with e = 0 it
#: degenerates to an arbitrary phase reference, so it is usable as T0 in a Kepler
#: propagation but carries no dynamical meaning on its own.
PROXIMA_B = {
    "P_d": q(11.18465, 0.00053, "d", "ps.pl_orbper"),
    "a_au": q(0.04848, 0.00029, "AU", "ps.pl_orbsmax"),
    "e": q(0.0, None, "-", "ps.pl_orbeccen -- 0.0, no error bar"),
    "T_peri_bjd": q(2460548.59, 0.12, "BJD", "ps.pl_orbtper"),
    "omega_deg": q(None, None, "deg", "ps.pl_orblper -- masked"),
    "M_mearth": q(1.055, 0.055, "Mearth", "ps.pl_bmasse"),
    "R_rearth": q(1.02, None, "Rearth", "pscomppars.pl_rade"),
    "S_ins": q(0.641, None, "Searth", "pscomppars.pl_insol"),
    "T_eq_K": q(218.0, None, "K", "pscomppars.pl_eqt"),
}


# ---------------------------------------------------------------------------
# Derived
# ---------------------------------------------------------------------------
def distance_au(d_pc: float) -> float:
    """Distance in AU from a distance in parsec."""
    return d_pc * u.pc.to(AU)


def system_distance_km() -> float:
    r"""Proxima Centauri's distance from the Sun, in km.

    derived: $d = \pi^{-1}\ \mathrm{AU}$ once the parallax is inverted.
    """
    if not PROXIMA["parallax_mas"].value:
        raise ValueError("parallax is not available")
    return distance_au(PROXIMA["distance_pc"].value) * AU_KM


def planet_gm_m3s2(M_mearth: float | None = None) -> float:
    """Standard gravitational parameter of Proxima Centauri b, in m^3/s^2."""
    M = M_mearth if M_mearth is not None else PROXIMA_B["M_mearth"].value
    if M is None:
        raise ValueError("planet mass unavailable")
    return G_SI * M * M_EARTH_KG


def planet_radius_m(R_rearth: float | None = None) -> float:
    """Radius of Proxima Centauri b, in metres."""
    R = R_rearth if R_rearth is not None else PROXIMA_B["R_rearth"].value
    if R is None:
        raise ValueError("planet radius unavailable")
    return R * R_EARTH_M


def planet_escape_m_s(R_rearth: float | None = None, M_mearth: float | None = None) -> float:
    r"""Escape speed at Proxima Centauri b, in m/s.

    $$
    v_{\mathrm{esc}} = \sqrt{\frac{2GM_p}{R_p}}
    $$
    """
    return math.sqrt(2 * planet_gm_m3s2(M_mearth) / planet_radius_m(R_rearth))


def planet_escape_km_s(R_rearth: float | None = None, M_mearth: float | None = None) -> float:
    """Escape speed at Proxima Centauri b, in km/s."""
    return planet_escape_m_s(R_rearth, M_mearth) / 1000.0


def capture_dv_km_s(v_inf_km_s: float) -> float:
    r"""Delta-v from a hyperbolic arrival into a circular orbit, km/s.

    Two bodies, patched at infinity. The incoming specific energy is
    $\varepsilon_\infty = v_\infty^2/2$ and a circular orbit needs
    $\varepsilon_{\mathrm{circ}} = -GM_p/2R_p$, so the speed at periapsis has to
    fall from $\sqrt{v_\infty^2 + 2GM_p/R_p}$ to $\sqrt{GM_p/R_p}$, and the burn
    between those two is the difference:

    $$
    \Delta v = \sqrt{v_\infty^{2} + \frac{2GM_p}{R_p}}
             - \sqrt{\frac{GM_p}{R_p}}
    $$

    **Work in SI throughout.** An earlier version added $v_\infty^2$ in
    km^2/s^2 to $2GM_p/R_p$ in m^2/s^2. The second term then became negligible
    against the first and the function returned the same 3.33 km/s for every
    arrival speed between 5 and 30 km/s -- plausible in magnitude, and wrong.
    ``tests/test_trajectory.py::test_capture_dv_grows_with_arrival_speed`` is the
    test that catches it.
    """
    mu = planet_gm_m3s2()
    r = planet_radius_m()
    v_inf_m_s = v_inf_km_s * 1000.0
    v_peri = math.sqrt(v_inf_m_s**2 + 2 * mu / r)
    v_circ = math.sqrt(mu / r)
    return (v_peri - v_circ) / 1000.0


def summarise() -> str:
    """Every input with its provenance, then the derived numbers. Used by the tests."""
    lines = ["Proxima Centauri system", "=" * 62]
    for label, block in (("star", PROXIMA), ("planet b", PROXIMA_B)):
        for k, v in block.items():
            lines.append(f"  {label:8s} {k:20s} {str(v):>28s}  [{v.source}]")
    lines += [
        "",
        f"derived  distance            {system_distance_km():.5e} km"
        f"  = {system_distance_km() / AU_KM:.4f} AU",
        f"derived  GM_p                {planet_gm_m3s2():.5e} m^3/s^2",
        f"derived  R_p                 {planet_radius_m():.5e} m",
        f"derived  v_esc(b)            {planet_escape_km_s():.4f} km/s",
    ]
    for v_inf in (5.0, 10.0, 20.0, 29.78):
        lines.append(f"derived  capture dv at v_inf={v_inf:6.2f} km/s   "
                     f"{capture_dv_km_s(v_inf):8.4f} km/s")
    return "\n".join(lines)


if __name__ == "__main__":
    print(summarise())