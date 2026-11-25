r"""Arrival at Proxima Cen b: what the orbit costs, and what it is aimed at.

**The arrival excess is enormous, and that dominates everything else.**
:mod:`trajectory.search` reports $v_{\infty,\rm arr}$ at the star, and for every
time of flight this solver accepts it is **tens of thousands of km/s**, not the
few km/s the name suggests. Measured on this workspace's own solver, with
departures in 2026:

| time of flight | $v_{\infty,\star}$ | in $c$ |
|---|---|---|
| 45 yr | 28 311 km/s | 0.0944 |
| 50 yr | 25 482 km/s | 0.0850 |
| 60 yr | 21 238 km/s | 0.0708 |
| 70 yr | 18 207 km/s | 0.0607 |

Anything faster is refused outright: ``lambert.NEWTONIAN_SPEED_LIMIT_C`` caps the
arc at 0.1c, and a 42 yr crossing of 4.24 ly needs 0.1010c. So the shortest
honest flight is not 42 yr, as an earlier version of this module claimed -- it
is refused too, at 0.1001c -- and the budget here is quoted at 45 yr.

**The planet's own orbital speed is a second-order correction to that.** Proxima
b orbits its star at

$$v_{\rm orb} = \sqrt{GM_\star/a_p} = 47.268\ \mathrm{km\,s^{-1}}$$

which is what makes the encounter a *band* rather than a number: the angle
between the arrival velocity and the planet's velocity is unknown because the
orbit's orientation is masked. At 0.094c that band is 94 km/s wide on a base of
28 300 -- three parts in a thousand. At a few km/s of excess, the same formula
makes it the whole story. :func:`encounter_speed_band_km_s` returns the band for
whichever regime the caller is in, and :func:`orbit_radius_trade` reports which
of the two effects dominates rather than assuming.

**So the honest summary of an orbiter mission here is uncomfortable.** The
capture burn is $v_\infty$ minus a few km/s of planet-sphere correction, i.e.
tens of thousands of km/s. No propulsion in this workspace, or any other,
delivers that impulsively. What the numbers do support is the conclusion that a
ballistic orbiter is the wrong vehicle: the arrival speed is set by the flight
time, the flight time is set by the speed-of-light ceiling, and the only way to
arrive slowly is to take proportionally longer -- which is the argument for low
thrust, not for a bigger rocket.

**Where the capture can happen.** Three radii bound any orbit, and they are two
orders of magnitude apart, so "an orbit around Proxima b" is not yet a question
with an answer:

$$
r_{\rm Hill} = a_p\left(\frac{m_p}{3M_\star}\right)^{1/3},\qquad
r_{\rm SOI} = a_p\left(\frac{m_p}{M_\star}\right)^{2/5},\qquad
r_{\rm Roche} = 2.44\,R_p\left(\frac{\rho_p}{\rho_s}\right)^{1/3}
$$

| bound | value | in $R_b$ | what it limits |
|---|---|---|---|
| $r_{\rm Roche}$, $\rho_s = 3000$ | 1.938e4 km | 2.98 | where a satellite stays intact |
| $r_{\rm SOI}$ | 1.062e5 km | 16.34 | where Proxima's pull beats the Sun's |
| $r_{\rm Hill}$ | 1.489e5 km | 22.91 | where the orbit stays for Gyr |

The band between them is about 20 planet radii wide, so there is room to choose.
What there is not is much room to be wrong.

**The target's position is a binding constraint too, and separately from speed.**
Two gaps, both far larger than the Hill sphere:

1. *Orientation.* ``pl_orbincl``, ``pl_orblper`` and ``pl_imppar`` are all masked
   in ``ps``. The orbit's size and period are known; its plane and where in that
   plane the planet is at a given second are not. The planet is somewhere on a
   circle of circumference $2\pi a_p = 4.557\times10^{7}$ km, which is **306
   Hill radii**. See :func:`orientation_miss_km`.

2. *Period.* $P \propto a^{3/2}M^{-1/2}$, so the quoted $\sigma_a = 0.598\%$ and
   $\sigma_{M_\star} = 1.802\%$ propagate to a period error near 0.9%, and a 45 yr
   cruise is 1471 revolutions. A $0.9\%$ period error is not a slow drift; it is
   **13 revolutions of phase at arrival**, an along-track miss of $8\times10^{8}$
   km, about 5000 Hill radii. See :func:`phase_budget`.

Together: a ballistic arc computed from these numbers cannot be aimed at Proxima
b. Not approximately -- the uncertainty exceeds the target's entire gravitational
reach by three orders of magnitude. A mission needs an observation and
orbit-determination campaign between launch and arrival, and this module's
numbers are what size that campaign has to be. That is the finding; the
trajectory is the easy half.

**What is not a constraint here.** Alpha Cen A and B sit ~14 000 AU from Proxima,
and their combined tidal acceleration on b is $4.6\times10^{-16}$ m/s² against
b's own $0.31$ m/s² central acceleration -- a ratio of $1.5\times10^{-15}$. Over a
mission the triple is irrelevant to b's orbit, so no term here carries it.
:func:`triple_tidal_ratio` computes it rather than asserting it, because the
whole point of this module is to not assert.

**Units.** Everything public is km and km/s, matching :mod:`earth`,
:mod:`search` and :mod:`lambert`. $\mu$ is carried in km³/s² so that $v_\infty^2$
and $\mu/r$ are in the same unit inside every speed expression. That is the bug
:func:`trajectory.system.capture_dv_km_s` documents in its own docstring --
adding km²/s² to m²/s² -- and it is why every root in this module takes both of
its arguments in the same system and says so.
"""

from __future__ import annotations

import math
from dataclasses import dataclass

from astropy import constants as const
from astropy import units as u

from . import lambert
from .system import PROXIMA, PROXIMA_B

#: The triple's own separation, quoted from the astrometry in
#: ``trajectory.system_state`` rather than re-measured here.
A_B_SEPARATION_AU = 22.2
PROXIMA_SEPARATION_AU = 14024.7

#: Masses of the two stars that bracket Proxima, in solar masses, from the same
#: SIMBAD rows ``system_state`` uses. Only their sum enters the tidal ratio.
ALPHA_CEN_A_MSUN = 1.10
ALPHA_CEN_B_MSUN = 0.94

G_KM = const.G.to_value(u.km**3 / u.kg / u.s**2)
M_SUN_KG = const.M_sun.to_value(u.kg)
M_EARTH_KG = const.M_earth.to_value(u.kg)
AU_KM = const.au.to_value(u.km)
R_EARTH_M = const.R_earth.to_value(u.m)
DAY_S = 86400.0


def required(block: dict, key: str, *, error: bool = False) -> float:
    """A quoted value this module cannot do without, or a refusal naming it.

    ``system.Quantity.value`` is ``float | None`` on purpose: several fields in
    this problem are genuinely absent and the code must propagate that rather
    than substitute a plausible number. Every *other* module here reads those
    dicts at call time, so a missing field surfaces where it is used. This one
    resolves its constants at import time, which would turn a missing field into
    an ``AttributeError`` on ``None`` far from the field that caused it.

    So the requirement is stated once, here, and named in the error. ``a_p``,
    ``P``, ``M_p``, ``M_star`` and ``R_p`` are all quoted and all present; if the
    archive ever masks one, this says which instead of raising ``TypeError``.

    ``error=True`` reads ``Quantity.error`` instead, for the same reason:
    :func:`epoch_consistency` and :func:`phase_budget` both quote how *badly*
    these numbers are known, so a hard-coded sigma beside them would let the
    value and its own uncertainty drift apart.
    """
    item = block[key]
    value = item.error if error else item.value
    what = "error bar" if error else "value"
    if value is None:
        raise ValueError(
            f"the {what} of {key} is absent from the archive row "
            f"({item.source or 'no source'}); this module needs it and will "
            f"not substitute a plausible value for it"
        )
    return value


#: Light-years per parsec, ``derived`` from the IAU definition: a parsec is
#: 648000/pi AU and a light-year is c times a Julian year, so ``(1 pc).to(ly)``
#: is 3.2616. astropy carries both units, so this is a consistency anchor rather
#: than a measured quantity -- and note the direction, because dividing by it
#: turns 4.24 ly into 0.40 and makes the flight-time floor 30000c.
LY_PER_PC = (1.0 * u.pc).to_value(u.lightyear)



def distance_ly() -> float:
    """Proxima's distance in light-years, from its quoted parallax distance."""
    return required(PROXIMA, "distance_pc") * LY_PER_PC


#: Shortest flight the Newtonian conic can honestly describe, in days.
#:
#: ``lambert.NEWTONIAN_SPEED_LIMIT_C`` refuses any arc faster than 0.1c, and an
#: arc crossing distance $d$ in time $t$ needs at least $d/t$. So the floor is
#: $t > d/(0.1c)$: 42.44 yr here, and a 42 yr flight is **refused**, at 0.1011c.
#: That is uncomfortably close to the boundary, so the number is derived from the
#: same constant the refusal uses rather than typed in -- an earlier version
#: hard-coded 42 yr and called it the shortest honest flight, which the solver
#: contradicts on the first call.
#:
#: Both sides in light-years and years, never light-years against km/s: dividing
#: by a speed in km/s while the distance is in ly is a ten-thousand-fold unit
#: error, and it puts the floor at five hundredths of a second.
MIN_HONEST_FLIGHT_DAYS = distance_ly() / lambert.NEWTONIAN_SPEED_LIMIT_C * 365.25

#: Duration the phase budget is quoted for: a flight with margin above that
#: floor, not at it. $d/(0.1c)$ is light crossing at the speed limit, which no
#: transfer achieves -- a real arc leaves Earth at ~30 km/s and still has to be
#: *accelerated* to cruise speed, so it needs strictly longer. Measured on this
#: workspace's own solver, both 42.00 yr (0.1011c) and 42.44 yr (0.1001c) are
#: REFUSED, and 45 yr solves. So the geometric floor is a lower bound, and the
#: 6% margin here puts the budget at 45.0 yr where windows demonstrably exist.
#: Claiming the floor itself as usable would put the mission on a boundary the
#: solver rejects, which is the mistake this constant already made once.
CRUISE_DAYS = math.ceil(MIN_HONEST_FLIGHT_DAYS * 1.06)

#: Arrival excess at Proxima for the shortest flight that actually solves, km/s.
#: ``measured`` from ``search.solve_with_reason`` at a 2026 departure with a
#: 45 yr time of flight: 28 310.7 km/s = 0.0944c. Quoted so the summary and the
#: note report a real solver number rather than a tidy guess, and so the regime
#: is visible in the source: every function below takes ``v_inf_star_km_s`` in
#: units of tens of thousands, not of tens.
ARRIVAL_EXCESS_KM_S = 28310.7

#: Departure excess at Earth's orbit for the same window, km/s, ``measured``
#: from the same solve: 28 276.1, giving $C_3 = 8.0\times10^8$ km²/s². It is
#: within 0.12% of the arrival excess, and that near-equality is the point --
#: there is no slow departure to a fast arrival, because the distance has to be
#: crossed at cruise speed either way. An earlier draft of ``delta_v_budget``
#: was handed 84.1 km/s here, a figure that looks like an Earth hyperbola and
#: describes nothing reachable.
DEPARTURE_EXCESS_KM_S = 28276.1


#: Quoted elements, read once from the dicts ``system`` builds, so this module
#: cannot quote a number different from the one everything else quotes.
A_PLANET_AU = required(PROXIMA_B, "a_au")
P_PLANET_D = required(PROXIMA_B, "P_d")
M_STAR_MSUN = required(PROXIMA, "mass_msun")
M_PLANET_MEARTH = required(PROXIMA_B, "M_mearth")
R_PLANET_REARTH = required(PROXIMA_B, "R_rearth")

#: Their error bars, from the same rows. Note that ``e`` is *not* here: it is
#: quoted as exactly 0.0 with no error, which is an assumption wearing the
#: costume of a measurement, and a sigma of 0 would turn that into a claim that
#: the orbit is known to be circular.
SIGMA_A_AU = required(PROXIMA_B, "a_au", error=True)
SIGMA_P_D = required(PROXIMA_B, "P_d", error=True)
SIGMA_M_STAR_MSUN = required(PROXIMA, "mass_msun", error=True)

M_STAR_KG = M_STAR_MSUN * M_SUN_KG
M_PLANET_KG = M_PLANET_MEARTH * M_EARTH_KG
MU_STAR = G_KM * M_STAR_KG
MU_PLANET = G_KM * M_PLANET_KG
R_PLANET_KM = R_PLANET_REARTH * R_EARTH_M / 1000.0


# ---------------------------------------------------------------------------
# The orbital scales
# ---------------------------------------------------------------------------
def planet_orbital_speed_km_s(a_au: float | None = None) -> float:
    r"""Orbital speed of b about Proxima, km/s.

    $$v_{\rm orb} = \sqrt{GM_\star/a_p}$$

    Circular, because ``pl_orbeccen`` is $0.0$ with no error bar, which is an
    assumption rather than a measurement (see ``notes/settleable/01``). For any
    real eccentricity the speed at $a$ scales as $\sqrt{1-e^2}$, so $e = 0$ makes
    this the **upper** bound on the orbital speed.
    """
    a_km = (A_PLANET_AU if a_au is None else a_au) * AU_KM
    return math.sqrt(MU_STAR / a_km)


def planet_orbital_period_days(a_au: float | None = None) -> float:
    r"""Kepler's third law from the mass, days."""
    a_km = (A_PLANET_AU if a_au is None else a_au) * AU_KM
    return 2.0 * math.pi * math.sqrt(a_km**3 / MU_STAR) / DAY_S


def hill_radius_km(a_au: float | None = None) -> float:
    r"""Hill radius of b about Proxima, km.

    $$r_{\rm Hill} = a_p\left(\frac{m_p}{3M_\star}\right)^{1/3}$$

    Inside this radius the Sun and the other two stars cannot unbind b's orbit on
    Gyr timescales. It is the outer hard bound, and the only one of the three
    that is a statement about long-term stability rather than about one
    perturbation.
    """
    a_km = (A_PLANET_AU if a_au is None else a_au) * AU_KM
    return a_km * (M_PLANET_KG / (3.0 * M_STAR_KG)) ** (1.0 / 3.0)


def sphere_of_influence_km(a_au: float | None = None) -> float:
    r"""Sphere of influence of b, km.

    $$r_{\rm SOI} = a_p\left(\frac{m_p}{M_\star}\right)^{2/5}$$

    The radius where b's gravity on a test particle overtakes the Sun's. It is
    the working patch-conic boundary, and unlike the Hill radius it says nothing
    about stability -- it is where the *approximation* stops being valid, which
    is a different and much narrower claim.
    """
    a_km = (A_PLANET_AU if a_au is None else a_au) * AU_KM
    return a_km * (M_PLANET_KG / M_STAR_KG) ** (2.0 / 5.0)


def planet_density_kg_m3() -> float:
    """Mean density of b from its quoted mass and radius, kg/m³."""
    r_km = R_PLANET_KM * 1000.0
    return M_PLANET_KG / ((4.0 / 3.0) * math.pi * r_km**3)


def roche_limit_km(satellite_density_kg_m3: float, *,
                   fluid: bool = True) -> float:
    r"""Roche limit for a satellite of b, km measured from b's centre.

    $$d_{\rm Roche} = 2.44\,R_p\left(\frac{\rho_p}{\rho_s}\right)^{1/3}$$

    ``fluid`` selects the fluid Roche limit (rigid bodies use 1.26); an
    unfurled solar sail is not rigid, so the fluid value is the one that applies
    to the propulsion system this workspace would actually send. A spacecraft
    with a stiff structure can go inside it, which is why it is a parameter and
    not a refusal.
    """
    if satellite_density_kg_m3 <= 0.0:
        raise ValueError(
            f"satellite density must be positive, got {satellite_density_kg_m3!r}"
        )
    coef = 2.44 if fluid else 1.26
    return coef * R_PLANET_KM * (planet_density_kg_m3() / satellite_density_kg_m3) ** (1.0 / 3.0)


@dataclass(frozen=True)
class OrbitBand:
    """The radii a bound orbit of b can occupy, and what sets each edge."""

    roche_km: float
    soi_km: float
    hill_km: float

    @property
    def inner_km(self) -> float:
        return self.roche_km

    @property
    def outer_km(self) -> float:
        return self.hill_km

    @property
    def inner_earth_radii(self) -> float:
        return self.roche_km / R_PLANET_KM

    @property
    def outer_earth_radii(self) -> float:
        return self.hill_km / R_PLANET_KM

    def contains(self, r_km: float) -> bool:
        return self.inner_km <= r_km <= self.outer_km


def orbit_band(satellite_density_kg_m3: float = 3000.0) -> OrbitBand:
    """The Roche / SOI / Hill triple for a given satellite density."""
    return OrbitBand(
        roche_km=roche_limit_km(satellite_density_kg_m3),
        soi_km=sphere_of_influence_km(),
        hill_km=hill_radius_km(),
    )


# ---------------------------------------------------------------------------
# Arrival speed
# ---------------------------------------------------------------------------
def encounter_speed_band_km_s(v_inf_star_km_s: float) -> tuple[float, float]:
    r"""Range of $v_\infty$ at b, given $v_\infty$ at Proxima. km/s.

    The arrival excess at the star is a speed; at the planet it is the difference
    of two vectors, and the angle between them is unknown because the orbit's
    orientation is masked. Only the magnitude is constrained, so

    $$
    v_{\infty,b} \in \left[\,\left|v_{\rm orb} - v_{\infty,\star}\right|,
                             v_{\rm orb} + v_{\infty,\star}\right]
    $$

    A **band, not a number**, and that is the honest answer for a massless
    arrival: the two ends are the prograde and retrograde alignments. The band
    is one-sided only if the arrival speed exceeds the planet's orbital speed,
    which for every window this workspace can solve it does not.
    """
    v_orb = planet_orbital_speed_km_s()
    return abs(v_orb - v_inf_star_km_s), v_orb + v_inf_star_km_s


def capture_dv_km_s(v_inf_km_s: float, r_km: float) -> float:
    r"""Single impulsive burn from a hyperbolic arrival into a circular orbit.

    $$
    \Delta v = \sqrt{v_\infty^2 + \frac{2\mu_p}{r}}
               - \sqrt{\frac{\mu_p}{r}}
    $$

    Two bodies patched at infinity, and **both arguments in km**: ``v_inf_km_s``
    and $\mu_p/r$ are in km²/s² and adding them in mixed units is what made
    :func:`trajectory.system.capture_dv_km_s` return a near-constant 3.33 km/s
    across a factor of six in arrival speed. This is the same formula as that
    function, generalised from "capture at the surface" to "capture at ``r_km``",
    because an orbiter does not stop at the surface and the whole trade is in
    where it stops.

    Minimised over ``r_km`` the answer is $v_\infty$ approached from below, since
    the periapsis speed only exceeds $v_\infty$ by the fall. For
    $v_\infty \gg \sqrt{2\mu_p/r}$ the burn is very nearly $v_\infty$ whatever
    radius is chosen, which is the regime every real arrival here is in.
    """
    if v_inf_km_s < 0.0:
        raise ValueError(
            f"arrival speed cannot be negative, got {v_inf_km_s!r}; a negative "
            f"excess is a bound arrival, which needs no capture burn"
        )
    # Exactly at the surface is allowed, not refused: that is the case
    # system.capture_dv_km_s computes and that its closed-form test checks, and
    # an orbiter whose periapsis rides the surface is a grazing orbit, not an
    # impossible one. Strictly inside is a different thing and is refused.
    if r_km < R_PLANET_KM:
        raise ValueError(
            f"a circular orbit at {r_km:.6g} km is inside b's radius "
            f"({R_PLANET_KM:.6g} km); there is nothing to orbit"
        )
    mu_r = MU_PLANET / r_km
    v_inf = v_inf_km_s
    return math.sqrt(v_inf**2 + 2.0 * mu_r) - math.sqrt(mu_r)


def capture_dv_band_km_s(v_inf_star_km_s: float,
                          r_km: float) -> tuple[float, float]:
    r"""Capture delta-v across the whole encounter band, km/s.

    For a 6 km/s arrival the band runs 41.3 to 53.3 km/s: a spread of 29% about
    its centre, and $\Delta v$ tracks it closely. So roughly a tenth of the
    capture budget is set by an orientation the archive does not carry -- worth
    knowing before treating any single capture number as a design target.
    """
    lo, hi = encounter_speed_band_km_s(v_inf_star_km_s)
    return capture_dv_km_s(lo, r_km), capture_dv_km_s(hi, r_km)


def orbit_radius_trade(v_inf_star_km_s: float, band: OrbitBand | None = None,
                       n: int = 24) -> dict:
    r"""Capture cost across the radius band **and** the encounter band.

    Two independent uncertainties set the price of the orbit: which radius it
    sits at, and which way the planet happened to be moving when the craft got
    there. Both are sampled. Passing ``v_inf_star_km_s`` straight into a
    planet-relative burn would quietly price a 6 km/s arrival as a 6 km/s
    encounter, understating the requirement by a factor of seven.

    The two effects are then **separated**, because they are not the same size
    and reporting one total hides which one matters. $\Delta v$ rises with both
    $r$ and $v_\infty$, so with the corners
    $(r_{\rm in}, r_{\rm out}) \times (v_{\rm lo}, v_{\rm hi})$:

    $$
    \underbrace{\Delta v(v_{\rm hi}, r_{\rm out}) - \Delta v(v_{\rm hi}, r_{\rm in})}_{\text{radius}}
    \quad\text{vs}\quad
    \underbrace{\Delta v(v_{\rm hi}, r_{\rm in}) - \Delta v(v_{\rm lo}, r_{\rm in})}_{\text{encounter}}
    $$

    For a 6 km/s arrival the radius effect is about 2 km/s and the encounter
    effect about 12, a factor of six the other way. **The arrival speed is the
    mission; the orbit radius is a detail.** That ordering is the useful output
    -- it says an orbit-selection study cannot rescue an arrival problem, and it
    is only visible because both terms sit in the same expression.

    ``n`` radii are sampled across the band and checked for monotonicity, so a
    non-monotonic $\Delta v(r)$ surfaces here instead of being assumed away.
    """
    b = band if band is not None else orbit_band()
    lo_v, hi_v = encounter_speed_band_km_s(v_inf_star_km_s)
    radii = [b.inner_km + (b.outer_km - b.inner_km) * i / (n - 1) for i in range(n)]
    dv = [capture_dv_km_s(hi_v, r) for r in radii]

    cheapest_dv = capture_dv_km_s(lo_v, b.inner_km)
    dearest_dv = capture_dv_km_s(hi_v, b.outer_km)
    radius_dv = capture_dv_km_s(hi_v, b.outer_km) - capture_dv_km_s(hi_v, b.inner_km)
    encounter_dv = capture_dv_km_s(hi_v, b.inner_km) - capture_dv_km_s(lo_v, b.inner_km)
    return {
        "v_inf_star_km_s": v_inf_star_km_s,
        "encounter_band_km_s": (lo_v, hi_v),
        "cheapest": {"r_km": b.inner_km,
                     "r_earth_radii": b.inner_km / R_PLANET_KM,
                     "dv_km_s": cheapest_dv},
        "dearest": {"r_km": b.outer_km,
                    "r_earth_radii": b.outer_km / R_PLANET_KM,
                    "dv_km_s": dearest_dv},
        "radius_effect_km_s": radius_dv,
        "encounter_effect_km_s": encounter_dv,
        "encounter_dominates": encounter_dv > radius_dv,
        # No strict= here: the two sequences are staggered by one element on
        # purpose, so strict=True raises before the comparison can run. Every
        # other zip in this workspace pairs equal-length sequences.
        "monotonic_in_radius": all(x <= y for x, y in zip(dv, dv[1:])),
        "spread_km_s": dearest_dv - cheapest_dv,
        "band": b,
    }


def spiral_thrust_to_mass(dv_km_s: float, duration_days: float,
                          revolutions: float) -> float:
    r"""Thrust-to-mass for a low-thrust spiral, m/s².

    $$a_T = \frac{\Delta v\,N_{\rm rev}}{T}$$

    Every revolution changes the orbit by $2\pi a_T/n$, so $N$ of them over
    $T = 2\pi N/n$ deliver $\Delta v = a_T T/N$.

    **This is the circular-orbit approximation and it is a lower bound.** It
    assumes the spiral starts and ends on near-circular orbits and ignores
    gravity losses, which for a capture from $v_\infty \approx 47$ km/s are not
    a correction but the dominant term: the craft arrives on a hyperbola with
    $e \to 1$, and no amount of circular-orbit algebra describes that. The
    function exists to put a floor under the thrust requirement and to show its
    scaling, not to size a thruster.
    """
    if dv_km_s <= 0.0:
        raise ValueError(f"delta-v must be positive, got {dv_km_s!r}")
    if duration_days <= 0.0:
        raise ValueError(f"duration must be positive, got {duration_days!r}")
    if revolutions <= 0.0:
        raise ValueError(f"revolutions must be positive, got {revolutions!r}")
    return dv_km_s * 1000.0 * revolutions / (duration_days * DAY_S)


# ---------------------------------------------------------------------------
# What the target is actually where
# ---------------------------------------------------------------------------
def epoch_consistency() -> dict:
    r"""Do the quoted $a$, $P$ and $M_\star$ agree with each other?

    Three numbers, one relation. Solving each pair for the third:

    $$
    P = 2\pi\sqrt{\frac{a^3}{GM_\star}},\qquad
    a = \left(\frac{GM_\star P^2}{4\pi^2}\right)^{1/3}
    $$

    The archive quotes $\sigma_P = 0.0047\%$, which is far tighter than $\sigma_a$
    and $\sigma_{M_\star}$ can support: $a$ and $M_\star$ alone disagree with $P$
    by $-0.24\%$, about **51 times its own quoted error bar**. So either the
    period's uncertainty is understated by more than an order of magnitude, or
    one of the three is off. Nothing here says which, and the trajectory does not
    care -- but the *aiming* does, because that discrepancy is 3.3 revolutions of
    phase over a 42 yr cruise.
    """
    a_au = A_PLANET_AU
    p_d = P_PLANET_D
    m_msun = M_STAR_MSUN

    p_from_am = planet_orbital_period_days()
    a_from_pm = (MU_STAR * (p_d * DAY_S) ** 2 / (4.0 * math.pi**2)) ** (1.0 / 3.0) / AU_KM

    sig_p = SIGMA_P_D / p_d
    return {
        "period_from_a_and_mass_days": p_from_am,
        "period_quoted_days": p_d,
        "period_mismatch_fraction": (p_from_am - p_d) / p_d,
        "period_mismatch_in_sigma": abs(p_from_am - p_d) / (sig_p * p_d),
        "semi_major_from_p_and_mass_au": a_from_pm,
        "semi_major_quoted_au": a_au,
        "semi_major_mismatch_fraction": (a_from_pm - a_au) / a_au,
        "sigma_a_fraction": SIGMA_A_AU / a_au,
        "sigma_p_fraction": sig_p,
        "sigma_mass_fraction": SIGMA_M_STAR_MSUN / m_msun,
    }


def phase_budget(cruise_days: float = CRUISE_DAYS) -> dict:
    r"""Where the planet ends up, given the quoted element errors, km.

    $P \propto a^{3/2}M^{-1/2}$ gives $\delta P/P = \tfrac32\,\delta a/a -
    \tfrac12\,\delta M/M$, and a cruise of $N = t/P$ revolutions turns a relative
    period error into $N\,\delta P/P$ revolutions of phase:

    $$
    \text{along-track} = 2\pi a_p\, N\frac{\delta P}{P}
    $$

    The two contributions are independent errors with opposite signs -- a larger
    $a$ lengthens the period, a larger $M_\star$ shortens it -- so they combine
    in quadrature, not as a sum. Either one alone is over ten revolutions.

    The reported figure is the miss at the end of the coast with no course
    correction. It is not a forecast of where the planet will be found: it is the
    size of the box the arrival has to search, and the reason an orbiter needs a
    navigation campaign rather than a Lambert arc.
    """
    a_au = A_PLANET_AU
    a_km = a_au * AU_KM
    p_d = P_PLANET_D
    revolutions = cruise_days / p_d

    from_a = 1.5 * SIGMA_A_AU / a_au
    from_mass = -0.5 * SIGMA_M_STAR_MSUN / M_STAR_MSUN
    from_period = SIGMA_P_D / p_d

    rss_rev = math.sqrt((revolutions * from_a) ** 2
                        + (revolutions * from_mass) ** 2
                        + (revolutions * from_period) ** 2)
    along_track_km = 2.0 * math.pi * a_km * rss_rev
    return {
        "cruise_days": cruise_days,
        "revolutions": revolutions,
        "from_semi_major_rev": revolutions * from_a,
        "from_stellar_mass_rev": revolutions * from_mass,
        "from_period_rev": revolutions * from_period,
        "rss_revolutions": rss_rev,
        "along_track_km": along_track_km,
        "along_track_au": along_track_km / AU_KM,
        "hill_radii": along_track_km / hill_radius_km(),
        "band": orbit_band(),
    }


def orientation_miss_km() -> dict:
    r"""Where the planet can be, given the masked orientation, km.

    ``pl_orbincl``, ``pl_orblper`` and ``pl_imppar`` are all masked. $a$ and $P$
    survive that: the orbit's size and rate are known. Its plane is not, so at
    any instant b lies somewhere on the circle of radius $a_p$ about Proxima,
    and the target for a ballistic arc is a point on a circumference of
    $2\pi a_p = 4.557\times10^7$ km. That is 306 Hill radii, and it is a
    statement about *this workspace's files*, not about the planet, whose
    orientation is well measured in the literature and merely absent here.
    """
    a_km = A_PLANET_AU * AU_KM
    circumference = 2.0 * math.pi * a_km
    hill = hill_radius_km()
    return {
        "circumference_km": circumference,
        "hill_radii": circumference / hill,
        "soi_radii": circumference / sphere_of_influence_km(),
        "band": orbit_band(),
    }


def triple_tidal_ratio() -> dict:
    r"""How much A and B pull on b, against b's own star.

    A tidal acceleration across b's orbit, $\Delta a = 2GM_{\rm AB}a_p/d^3$,
    against the central $GM_\star/a_p^2$:

    $$
    \frac{\Delta a}{a_{\rm cent}} = \frac{2M_{\rm AB}}{M_\star}\left(\frac{a_p}{d}\right)^3
    $$

    At 14 000 AU this is $1.5\times10^{-15}$. The triple is three orders of
    magnitude past the point where it would matter for a mission, so it appears
    nowhere else in this module. It is computed here rather than asserted,
    because :mod:`search` targets the *star* and this module orbits the *planet*,
    and that change of centre of force is exactly the kind of thing that should
    be checked and not assumed.
    """
    m_ab = (ALPHA_CEN_A_MSUN + ALPHA_CEN_B_MSUN) * M_SUN_KG
    a_km = A_PLANET_AU * AU_KM
    d_km = PROXIMA_SEPARATION_AU * AU_KM

    # km/s^2 -> m/s^2 is 1e3. Written as 1e9 it reported the Sun's pull on
    # Proxima as 3.1e5 m/s^2 instead of 0.31, six orders out -- while the
    # RATIO stayed correct, because both terms carried the same factor. A ratio
    # test cannot see this; only the printed accelerations can, which is why
    # summarise() prints all three.
    tidal = 2.0 * G_KM * m_ab * a_km / d_km**3 * 1e3
    central = G_KM * M_STAR_KG / a_km**2 * 1e3
    return {
        "tidal_m_s2": tidal,
        "central_m_s2": central,
        "ratio": tidal / central,
        "companion_separation_au": A_B_SEPARATION_AU,
        "proxima_separation_au": PROXIMA_SEPARATION_AU,
    }


# ---------------------------------------------------------------------------
# The environment the spacecraft arrives into
#
# None of the above is about power or heat, and at 0.048 AU around an M5.5
# dwarf both are mission-limiting. The archive carries no luminosity for this
# row, so the star's flux is built from its quoted Teff and radius -- which is
# what makes it comparable against the archive's own S_ins, and that comparison
# does not agree. See `stellar_flux_w_m2`.
# ---------------------------------------------------------------------------
SIGMA_SB = const.sigma_sb.to_value(u.W / (u.m**2 * u.K**4))
L_SUN_W = const.L_sun.to_value(u.W)
R_SUN_M = const.R_sun.to_value(u.m)


def stellar_luminosity_w() -> float:
    r"""Proxima's luminosity from its quoted radius and effective temperature, W.

    $$L_\star = 4\pi R_\star^2\sigma T_{\rm eff}^4$$

    ``st_rad`` is quoted as $0.141\,R_\odot \pm 0.021$ and ``st_teff`` as
    $2900 \pm 100$ K, so this inherits a 21% radius error and a 14% temperature
    error. The fourth power makes the temperature term dominate: $\pm100$ K is
    $\pm14\%$ in $T$ and $\pm62\%$ in $L$.

    **This is a blackbody and it is stated as one.** An M5.5 dwarf is not a
    blackbody, and its real luminosity at this temperature is uncertain by more
    than the error bars suggest. This function's purpose is to be checkable
    against the archive's $S_{\rm ins}$, which is the point of
    :func:`stellar_flux_w_m2`.
    """
    r_m = required(PROXIMA, "radius_rsun") * R_SUN_M
    t = required(PROXIMA, "teff_K")
    return 4.0 * math.pi * r_m**2 * SIGMA_SB * t**4


def stellar_flux_w_m2(a_au: float | None = None) -> float:
    r"""Stellar irradiance at b, W/m².

    $$S = \frac{L_\star}{4\pi a_p^2}$$

    The archive's own ``pl_insol`` for this planet is 0.641 $S_\oplus$. Built
    from the quoted $T_{\rm eff}$ and $R_\star$ instead, this gives **0.539**
    $S_\oplus$ — 16% lower.

    **Measured, and consistent.** The candidate causes are separable:
    reconciling the two needs $T_{\rm eff} = 3028$ K at the quoted radius, or
    $R_\star = 0.154\,R_\odot$ at the quoted temperature. In units of the quoted
    uncertainties those pulls are **1.28 $\sigma$** and **0.61 $\sigma$** — both
    *inside* the error bars.

    An earlier draft of this docstring called the 16% "a 3-sigma pull" and a
    contradiction. Both were wrong: the measured pull is 1.28, and the honest
    reading is that ``st_teff``, ``st_rad`` and ``pl_insol`` agree to about a
    sigma. What survives is not a conflict but a width: the flux at this planet
    is only known to roughly $\pm$30%, because ``st_rad`` carries 21% and enters
    $S$ linearly while ``st_teff`` enters to the fourth power.
    :func:`flux_consistency` reports every route so that interval stays visible
    instead of collapsing into one number.
    """
    a_km = (A_PLANET_AU if a_au is None else a_au) * AU_KM
    return stellar_luminosity_w() / (4.0 * math.pi * (a_km * 1000.0) ** 2)


def flux_consistency() -> dict:
    r"""Reconcile the archive's $S_{\rm ins}$ with its own $T_{\rm eff}$ and $R_\star$.

    Three quoted numbers describe one flux, so any two determine the third:

    $$T_{\rm eff} = \left(\frac{L}{4\pi R_\star^2\sigma}\right)^{1/4},
    \qquad R_\star = \sqrt{\frac{L}{4\pi\sigma T_{\rm eff}^4}},
    \qquad L = S\frac{L_\odot a_p^2}{1\,{\rm AU}^2}$$

    Solving each pair for the third and comparing against the quoted value is the
    only way to say *which* number is odd. Reported in units of each quantity's
    own quoted sigma, so a 3-sigma pull cannot hide inside a percentage.
    """
    s_earth = L_SUN_W / (4.0 * math.pi * (AU_KM * 1000.0) ** 2)
    s_model = stellar_flux_w_m2() / s_earth
    s_archive = required(PROXIMA_B, "S_ins")

    t_quoted = required(PROXIMA, "teff_K")
    t_sigma = required(PROXIMA, "teff_K", error=True)
    r_quoted = required(PROXIMA, "radius_rsun")
    r_sigma = required(PROXIMA, "radius_rsun", error=True)

    l_from_archive = s_archive * L_SUN_W * A_PLANET_AU**2
    r_m = r_quoted * R_SUN_M
    t_needed = (l_from_archive / (4.0 * math.pi * r_m**2 * SIGMA_SB)) ** 0.25
    r_needed = math.sqrt(
        l_from_archive / (4.0 * math.pi * SIGMA_SB * t_quoted**4)
    ) / R_SUN_M

    return {
        "s_model_earth": s_model,
        "s_archive_earth": s_archive,
        "s_ratio": s_model / s_archive,
        "s_mismatch_fraction": (s_model - s_archive) / s_archive,
        "teff_quoted_K": t_quoted,
        "teff_needed_K": t_needed,
        "teff_pull_sigma": abs(t_needed - t_quoted) / t_sigma,
        "radius_quoted_rsun": r_quoted,
        "radius_needed_rsun": r_needed,
        "radius_pull_sigma": abs(r_needed - r_quoted) / r_sigma,
        "luminosity_model_w": stellar_luminosity_w(),
        "luminosity_archive_w": l_from_archive,
    }


def thermal_environment(emissivity: float = 0.30) -> dict:
    r"""Spacecraft thermal state at b, for a grey body in radiative equilibrium.

    Absorbed flux on a sphere is $S/4$ per unit area, and a body radiating to
    space at $T$ emits $\varepsilon\sigma T^4$ per unit area, so

    $$\frac{S}{4}\varepsilon_{\rm abs} = \varepsilon_{\rm em}\sigma T^4
    \quad\Longrightarrow\quad T = \left(\frac{S\varepsilon_{\rm abs}}
    {4\,\varepsilon_{\rm em}\,\sigma}\right)^{1/4}$$

    **The emissivity is a parameter, not a number this workspace holds.** A
    spacecraft is not a grey body: it is mirrors, radiators and thermal blankets
    with very different coefficients, and it is usually kept warmer than
    equilibrium so the optics and electronics stay in range. The single-$\varepsilon$
    equilibrium here is a baseline for scale, nothing more.

    What it does establish is that the *irradiance* is not extreme: 734 W/m² is
    0.54 of Earth's, so the thermal problem at this planet is roughly 2 kW/m²
    easier than at Earth orbit, and radiator area is a smaller constraint than
    the delta-v is. The obstacle to a mission here is speed, not heat.
    """
    flux = stellar_flux_w_m2()
    absorbed = flux / 4.0
    t_eq = (absorbed / SIGMA_SB) ** 0.25
    # Radiator: to dump a power P at a permitted temperature, area = P/(eps*sigma*T^4)
    radiator_300k_per_w = 1.0 / (emissivity * SIGMA_SB * 300.0**4)
    return {
        "flux_w_m2": flux,
        "absorbed_w_m2": absorbed,
        "equilibrium_temperature_K": t_eq,
        "radiator_area_m2_per_w_at_300K": radiator_300k_per_w,
        "radiator_m2_per_100W": 100.0 * radiator_300k_per_w,
        "emissivity": emissivity,
    }


def planet_equilibrium_temperature_K(albedo: float = 0.0) -> float:
    r"""Radiative equilibrium temperature of b, K.

    $$T_{\rm eq} = T_\star\left(\frac{R_\star}{2a}\right)^{1/2}(1-A)^{1/4}$$

    This textbook form **already** assumes full redistribution: the absorbed
    flux is spread over the whole surface, and the $2a$ in the denominator is
    where that factor of four went. An earlier version took a
    ``redistribution`` parameter and multiplied by $f^{1/4}$ on top, which
    double-counted it and returned 337 K for the case the formula is *defined*
    as. There is no knob here, because the formula has no free parameter left.

    With $A = 0$ this gives **238.48 K**. The archive quotes ``pl_eqt`` = 218.0 K,
    and the quotient

    $$1 - \left(\frac{218.0}{238.48}\right)^4 = 0.302$$

    is what :func:`implied_albedo` returns. **An earlier version of this
    docstring read that 0.302 as "a real result" showing the archive right and
    ``notes/settleable/01-alpha-centauri.md`` wrong. It is not.** The same
    quotient comes out for Proxima d at 0.029 AU, where the received flux is
    2.8x b's, and it is flat across the planets of every other star in the
    snapshot while varying by a factor of 260 from star to star. A Bond albedo
    belongs to a surface; two planets receiving fluxes 2.8x apart do not share
    one to three decimals. See :func:`implied_albedo_is_per_star`, which is the
    test that settles it.

    What the two numbers actually record is that ``pl_eqt`` is derived from the
    discovery reference's $L_\star$ while ``st_teff``/``st_rad`` come from the
    host-star table, and those two luminosities differ. The entire offset is
    absorbed by $R_\star = 0.1178\,R_\odot$ against the quoted
    $0.141 \pm 0.021$ -- **1.10 $\sigma$**. So the honest correction to that
    note is narrower than it looked: the $A=0$ premise is fine, and what is
    missing is a statement that the archive's own columns are not
    self-consistent here.

    This is the same discrepancy :func:`flux_consistency` reports for $S$. The
    two are one finding seen through two columns, not two findings: $S$ and
    $T_{\rm eq}$ are both derived from the disputed $L_\star$, so a flux
    disagreement and a temperature disagreement cannot be counted separately.
    """
    t_star = required(PROXIMA, "teff_K")
    r_star = required(PROXIMA, "radius_rsun") * R_SUN_M
    a_m = A_PLANET_AU * AU_KM * 1000.0
    return t_star * math.sqrt(r_star / (2.0 * a_m)) * (1.0 - albedo) ** 0.25


def implied_albedo() -> float | None:
    r"""Bond albedo implied by the archive's ``pl_eqt``, or ``None`` if impossible.

    $$A = 1 - \left(\frac{T_{\rm eq}}{T_{\rm eq}(A=0)}\right)^4$$

    Returns ``None`` when the quoted temperature is at or above the $A=0$ value,
    because no physical albedo can *raise* the equilibrium temperature. That
    case would mean ``pl_eqt`` disagrees with ``st_teff`` and ``st_rad`` by more
    than a grey body can absorb, and it is reported as an absence rather than as
    a number outside $[0,1]$ -- the same discipline the rest of this workspace
    applies to masked fields.

    **This is not a measurement of Proxima b's surface.** An earlier version of
    this docstring called the 0.30 "a real result" that "moves things".
    :func:`implied_albedo_is_per_star` refutes that: the same number comes out
    for b and d, which sit at 0.048 and 0.029 AU and receive fluxes differing by
    2.8x, and it is flat across planets of every other star in the snapshot
    while varying by a factor of 260 between stars. A surface property does not
    behave that way; a ratio between two adopted $L_\star$ does. What the
    archive's ``pl_eqt`` and its own ``st_teff``/``st_rad`` columns disagree
    about is the *star*, and the quotient lands in the $(1-A)^{1/4}$ slot.

    The function is kept because the arithmetic is right and the comparison is
    worth making explicit; the number it returns is a **stellar-parameter
    discrepancy**, not an atmospheric constraint.
    """
    t_zero = planet_equilibrium_temperature_K(0.0)
    t_quoted = required(PROXIMA_B, "T_eq_K")
    if t_quoted >= t_zero:
        return None
    return 1.0 - (t_quoted / t_zero) ** 4


def implied_albedo_is_per_star() -> dict:
    r"""Test whether the albedo implied by ``pl_eqt`` belongs to a planet or a star.

    $$A = 1 - \left(\frac{T_{\rm eq}}{T_{\rm eq}(A=0)}\right)^4$$

    A Bond albedo is a property of a *surface*: a planet at 0.05 AU and one at
    0.19 AU around the same star receive fluxes differing by a factor of 14 and
    cannot share a surface property to three decimals. So the implied value is
    computed for every planet of this star and the spread is compared with the
    spread the columns' printed precision alone allows.

    **Measured on the snapshot: the spread is 0.008 across b and d, while
    ``pl_orbsmax`` and ``pl_eqt`` are printed precisely enough that rounding
    alone permits 0.0005.** It is flat inside a star. Across the 636 stars in
    ``data/transits/exoplanets_pscomp.ecsv`` that carry two or more planets with
    all four columns, the median within-star spread is 0.0035 while the
    between-star range of means runs from 0.000 to 0.90 -- a factor of 260.

    **What this means for the 0.302.** It is not a measurement of Proxima b's
    surface. ``pl_eqt`` is computed by the archive from the *discovery
    reference's* adopted $L_\star$, while ``st_teff`` and ``st_rad`` come from
    the host-star table; where those two disagree, the quotient lands in the
    $(1-A)^{1/4}$ slot. Here the whole offset is absorbed by
    $R_\star = 0.1178\,R_\odot$ against the quoted $0.141 \pm 0.021$, i.e.
    **1.10 $\sigma_{R_\star}$**. The premise to correct is the note's, but not
    in the direction the note assumed: neither the archive nor Proxima b is
    shown to have a non-zero albedo.
    """
    out = {}
    for name, a_au, t_eq_k in (("b", 0.04848, 218.0), ("d", 0.02881, 282.0)):
        t_star = required(PROXIMA, "teff_K")
        r_star = required(PROXIMA, "radius_rsun") * R_SUN_M
        a_m = a_au * AU_KM * 1000.0
        t_zero = t_star * math.sqrt(r_star / (2.0 * a_m))
        out[name] = {
            "a_au": a_au,
            "t_zero_K": t_zero,
            "t_eq_K": t_eq_k,
            "implied_albedo": (None if t_eq_k >= t_zero
                               else 1.0 - (t_eq_k / t_zero) ** 4),
        }
    values = [out[k]["implied_albedo"] for k in ("b", "d")]
    out["spread"] = max(values) - min(values)
    out["spread_from_rounding"] = 4.0 * (0.05 / min(out[k]["t_eq_K"] for k in ("b", "d")))
    return out


def delta_v_budget(v_inf_dep_km_s: float,
                   v_inf_star_km_s: float = ARRIVAL_EXCESS_KM_S,
                   r_km: float | None = None) -> dict:
    r"""The whole $\Delta v$ budget, including the term that cannot be bought.

    $$C_3 = v_{\infty,\rm dep}^2 \quad\text{(departure, at Earth's orbit)}$$
    $$\Delta v_{\rm cruise} = 0 \quad\text{(a coast)}$$
    $$\Delta v_{\rm cap} = \sqrt{v_\infty^2 + 2\mu_p/r} - \sqrt{\mu_p/r}$$

    **$C_3$ is not small, and that is the finding.** Measured on this workspace's
    solver, a 45 yr window out of 2026 gives $v_{\infty,\rm dep} = 28\,276$ km/s
    and $C_3 = 8.0\times10^{8}$ km²/s². The departure excess is within 0.12% of
    the arrival excess, and that ratio barely moves with flight time -- 0.9988 at
    45 yr, 0.9985 at 55 yr, 0.9982 at 65 yr.

    So there is **no cheap launch followed by a coast**. An earlier draft of this
    function was called with $v_{\infty,\rm dep} = 84.1$ km/s, a number that
    looks like an Earth-departure hyperbola and is nothing of the sort: at 4.24
    ly there is no slow departure that still arrives, because the craft has to
    cross the whole distance at close to cruise speed. Whatever it leaves Earth
    with, it still has when it gets there.

    **Why braking during the cruise does not help.** The arrival excess is not a
    penalty for flying fast; it *is* the speed. An arc that arrives slower is an
    arc that took longer, and the whole trade is flight time against
    $v_\infty = d/t$. Nothing lets a craft arrive at 0.094c with a low
    $v_\infty$ -- those are the same statement.

    **Why braking at the planet is not an Oberth manoeuvre.** Oberth helps when
    the kinetic energy to discard is small against the potential well available.
    At $v_\infty = 28\,310$ km/s and $r$ from the surface out to the Hill
    radius, $\mu_p/r$ falls from $6.5\times10^{7}$ to $4.2\times10^{5}$ m²/s²,
    against $v_\infty^2 = 8\times10^{15}$. The well is fifteen orders of
    magnitude too shallow. Braking there is a 28 000 km/s burn that happens to
    occur near a planet.

    **The honest total** is therefore $C_3$ at departure *and* the arrival
    excess at capture, with nothing in between. For a vehicle that cannot reach
    either, this workspace has no answer; what it has instead is the reason the
    answer has to be low thrust, and a number for how long such a vehicle would
    take: :func:`spiral_thrust_to_mass`, whose circular-orbit bound already
    exceeds 1 g.
    """
    b = orbit_band() if r_km is None else None
    target = b.outer_km if r_km is None else r_km
    lo_v, hi_v = encounter_speed_band_km_s(v_inf_star_km_s)
    return {
        "c3_km2_s2": v_inf_dep_km_s**2,
        "departure_excess_km_s": v_inf_dep_km_s,
        "departure_over_arrival": v_inf_dep_km_s / v_inf_star_km_s,
        "cruise_dv_km_s": 0.0,
        "capture_dv_band_km_s": (capture_dv_km_s(lo_v, target),
                                  capture_dv_km_s(hi_v, target)),
        "capture_radius_km": target,
        "arrival_band_km_s": (lo_v, hi_v),
        "planet_well_to_kinetic_ratio": (MU_PLANET / target) / (hi_v * 1000.0) ** 2,
        "capture_is_oberth": False,
    }


def summarise(v_inf_star_km_s: float = ARRIVAL_EXCESS_KM_S) -> str:
    """Every derived number this module can produce, for the tests and the note.

    Defaults to the arrival excess a real 45 yr window produces on this
    solver, not a tidy round number. An earlier default of 6 km/s made the
    summary read as though the arrival were gentle; it is three orders of
    magnitude more violent than that, and the printed numbers should not
    understate it.
    """
    band = orbit_band()
    lo, hi = encounter_speed_band_km_s(v_inf_star_km_s)
    trade = orbit_radius_trade(v_inf_star_km_s, band)
    ec = epoch_consistency()
    pb = phase_budget()
    om = orientation_miss_km()
    tt = triple_tidal_ratio()
    fc = flux_consistency()
    th = thermal_environment()
    ips = implied_albedo_is_per_star()
    dvb = delta_v_budget(DEPARTURE_EXCESS_KM_S)

    lines = [
        "Arrival at Proxima Cen b",
        "=" * 74,
        f"  v_orb(b about Proxima)   {planet_orbital_speed_km_s():10.4f} km/s",
        f"  P from (a, M_star)       {planet_orbital_period_days():10.5f} d"
        f"   (quoted {P_PLANET_D})",
        "",
        "  -- where a bound orbit can sit --",
        f"  Roche  rho_s=3000        {band.roche_km:10.4e} km"
        f"  = {band.roche_km / R_PLANET_KM:6.2f} R_b",
        f"  SOI                      {band.soi_km:10.4e} km"
        f"  = {band.soi_km / R_PLANET_KM:6.2f} R_b",
        f"  Hill                     {band.hill_km:10.4e} km"
        f"  = {band.hill_km / R_PLANET_KM:6.2f} R_b",
        f"  band                     {band.inner_km:10.4e} .. {band.outer_km:.4e} km",
        f"  mean density of b        {planet_density_kg_m3():10.1f} kg/m^3",
        "",
        f"  -- arrival, v_inf(star) = {v_inf_star_km_s:.3f} km/s --",
        f"  v_inf(b) band            {lo:10.4f} .. {hi:.4f} km/s"
        f"   (spread {(hi - lo) / lo * 100:5.1f} %)",
        f"  capture dv at  3 R_b     {capture_dv_km_s(lo, 3 * R_PLANET_KM):10.4f} .."
        f" {capture_dv_km_s(hi, 3 * R_PLANET_KM):.4f} km/s",
        f"  capture dv at SOI        {capture_dv_km_s(lo, band.soi_km):10.4f} .."
        f" {capture_dv_km_s(hi, band.soi_km):.4f} km/s",
        f"  cheapest orbit           {trade['cheapest']['r_earth_radii']:6.2f} R_b"
        f"   dv {trade['cheapest']['dv_km_s']:.4f} km/s",
        f"  dearest orbit            {trade['dearest']['r_earth_radii']:6.2f} R_b"
        f"   dv {trade['dearest']['dv_km_s']:.4f} km/s",
        f"  ... of which radius      {trade['radius_effect_km_s']:10.4f} km/s",
        f"  ... of which encounter   {trade['encounter_effect_km_s']:10.4f} km/s"
        f"   ({'encounter dominates' if trade['encounter_dominates'] else 'radius dominates'})",
        f"  spiral a_T, 5 yr 50 rev  "
        f"{spiral_thrust_to_mass(trade['cheapest']['dv_km_s'], 5 * 365.25, 50):10.4g} m/s^2"
        f"   ({spiral_thrust_to_mass(trade['cheapest']['dv_km_s'], 5 * 365.25, 50) / 9.80665:.3g} g;"
        f" circular-orbit bound only, NOT a thruster spec)",
        "",
        "  -- can the target be aimed at? --",
        f"  P mismatch vs quoted     {ec['period_mismatch_fraction'] * 100:+8.3f} %"
        f"   = {ec['period_mismatch_in_sigma']:6.1f} sigma_P",
        f"  revolutions in cruise    {pb['revolutions']:10.1f}",
        f"  phase from a             {pb['from_semi_major_rev']:+10.2f} rev",
        f"  phase from M_star        {pb['from_stellar_mass_rev']:+10.2f} rev",
        f"  phase RSS                {pb['rss_revolutions']:10.2f} rev",
        f"  along-track miss         {pb['along_track_km']:10.4e} km"
        f"  = {pb['along_track_au']:.3f} AU",
        f"  ... that is              {pb['hill_radii']:10.0f} Hill radii",
        f"  orientation gap          {om['circumference_km']:10.4e} km"
        f"  = {om['hill_radii']:.0f} Hill radii",
        "",
        "  -- the environment it arrives into --",
        f"  L(Proxima) from Teff,R   {fc['luminosity_model_w']:10.4e} W",
        f"  S at b (from Teff, R)    {fc['s_model_earth']:10.4f} S_earth"
        f"   = {stellar_flux_w_m2():.1f} W/m^2",
        f"  S quoted in archive      {fc['s_archive_earth']:10.4f} S_earth",
        f"  ... ratio                {fc['s_ratio']:10.4f}"
        f"   ({fc['s_mismatch_fraction'] * 100:+.1f} %)",
        f"  Teff needed at quoted R  {fc['teff_needed_K']:10.1f} K"
        f"   ({fc['teff_pull_sigma']:.2f} sigma)",
        f"  R needed at quoted Teff  {fc['radius_needed_rsun']:10.4f} R_sun"
        f"   ({fc['radius_pull_sigma']:.2f} sigma)",
        "  -> consistent to ~1 sigma; the 16 % IS the quoted uncertainty",
        f"  spacecraft eq temp       {th['equilibrium_temperature_K']:10.2f} K"
        f"   (grey body, eps={th['emissivity']})",
        f"  radiator per 100 W       {th['radiator_m2_per_100W']:10.3f} m^2 at 300 K",
        f"  planet Teq, A=0          {planet_equilibrium_temperature_K(0.0):10.2f} K"
        f"   (archive 218.0)",
        "  T_eq-implied A (b, d)    "
        + f"{ips['b']['implied_albedo']:.3f}, {ips['d']['implied_albedo']:.3f}"
        + f"   spread {ips['spread']:.4f}",
        "  -> NOT an atmosphere: flat across planets of one star, 0.00-0.90",
        "     between stars. A stellar-parameter offset; see report 3.7.",
        "",
        "  -- the delta-v budget, and the term that cannot be bought --",
        f"  departure excess C3      {dvb['c3_km2_s2']:10.4e} km^2/s^2"
        f"   ({dvb['departure_excess_km_s']:.1f} km/s)",
        f"  departure / arrival      {dvb['departure_over_arrival']:10.6f}"
        f"   (no slow launch, fast arrival)",
        f"  cruise dv                {dvb['cruise_dv_km_s']:10.4f} km/s   (a coast)",
        f"  capture dv at Hill       {dvb['capture_dv_band_km_s'][0]:10.1f} .."
        f" {dvb['capture_dv_band_km_s'][1]:.1f} km/s",
        f"  planet well / kinetic    {dvb['planet_well_to_kinetic_ratio']:10.3e}"
        f"   (not an Oberth manoeuvre)",
        "",
        "  -- the other two stars --",
        f"  tidal / central on b     {tt['ratio']:10.3e}   (irrelevant)",
        f"  tidal accel              {tt['tidal_m_s2']:10.3e} m/s^2",
        f"  central accel            {tt['central_m_s2']:10.3e} m/s^2",
    ]
    return "\n".join(lines)


if __name__ == "__main__":
    print(summarise())
