r"""Launch windows from Earth to the Proxima Centauri system.

The target here is the STAR, not the planet. That is a deliberate limit, and it
is the point of this module: the star's position is fixed by four astrometric
measurements and is computable, while the planet's orientation is masked and is
not. A window search that quietly assumed an inclination would be the same
mistake as writing ``F = m a^2`` and checking it against itself.

What is searched:

For a grid of departure dates and times of flight, solve Lambert's problem from
Earth's position at departure to Proxima's position at arrival. Two numbers
decide whether a window is worth anything:

$$
C_3 = \lVert \mathbf{v}_{\rm dep} - \mathbf{v}_\oplus \rVert^2,
\qquad
v_{\infty,\rm arr} = \lVert \mathbf{v}_{\rm arr} - \mathbf{v}_\star \rVert
$$

$C_3$ is the hyperbolic excess energy the launch must supply at Earth's orbit.
$v_\infty$ at arrival is the speed left over after the fall into the system's
well, and it is what the capture burn has to remove.

The cheapest departure is the date where Earth's heliocentric velocity points as
directly as possible AWAY from the line of sight back along the target direction,
since that is where ``|v_dep - v_earth|`` is largest for the least thrust. The
phase angle between them screens the dates cheaply; Lambert decides.
"""

from __future__ import annotations

import math
from dataclasses import dataclass

import numpy as np
from astropy import constants as const
from astropy import units as u
from astropy.time import Time

from . import earth, lambert
from .ephemeris import DAY_S, PROXIMA, star_position, space_velocity_km_s

AU_KM = const.au.to_value(u.km)
G_KM = const.G.to_value(u.km**3 / u.kg / u.s**2)
M_SUN_KG = const.M_sun.to_value(u.kg)
MU_SUN = G_KM * M_SUN_KG

#: Proxima's astrometric epoch, the t = 0 for proper-motion propagation.
EPOCH_JD = 2460000.5


def _years_since_epoch(jd: float) -> float:
    return (jd - EPOCH_JD) / 365.25


def target_sun_relative_km(jd: float):
    """Proxima's position relative to the SUN, km.

    This is what the astrometric solution actually gives: a direction and a
    parallax distance, propagated along the proper motion.
    """
    return star_position(PROXIMA, _years_since_epoch(jd))


def sun_barycentric_km(jd: float):
    """The Sun's barycentric position, km, from the Horizons table already cached.

    Goes through ``earth._interp`` rather than calling ``np.interp`` directly,
    because ``np.interp`` clamps outside its table: it returns the last row
    frozen for any later epoch instead of failing. Asking for a 2086 arrival
    from a table ending in 2046 would then quietly target the Sun's position as
    it was on the final cached day, and the resulting window would carry a C3
    computed against that fiction.
    """
    sun_au = earth._interp(earth._table(), jd, ("sun_x", "sun_y", "sun_z"))[0]
    return [float(c) * AU_KM for c in sun_au]


def target_barycentric_km(jd: float):
    r"""Proxima's position relative to the solar system barycentre, km.

    The astrometric solution is relative to the Sun; Horizons already supplies the
    Sun relative to the barycentre at the same epochs. Adding them puts the target
    in the same frame as Earth's, so the transfer needs no later conversion.
    """
    sun = sun_barycentric_km(jd)
    star = target_sun_relative_km(jd)
    return tuple(sun[i] + star[i] for i in range(3))


def target_barycentric_km_s(jd: float):
    """Proxima's barycentric velocity, km/s."""
    return space_velocity_km_s(PROXIMA)


def departure_phase_rad(launch_jd: float, arrival_jd: float) -> float:
    r"""Angle between Earth's heliocentric velocity and the Sun-to-target vector.

    Zero means Earth's velocity points straight at the target, which is the worst
    possible departure direction for a hyperbolic excess. This is only a screen;
    Lambert decides.
    """
    v_e = earth.velocity_au_per_day(launch_jd)
    r_t = [c / AU_KM for c in target_sun_relative_km(arrival_jd)]
    v_dot_r = sum(a * b for a, b in zip(v_e, r_t, strict=True))
    nv = math.sqrt(sum(a * a for a in v_e))
    nr = math.sqrt(sum(b * b for b in r_t))
    return math.acos(max(-1.0, min(1.0, v_dot_r / (nv * nr))))


class Window:
    """One departure / time-of-flight pair, solved and checked."""

    __slots__ = ("launch_jd", "arrival_jd", "tof_days", "c3_km2_s2",
                 "v_inf_dep_km_s", "v_inf_arr_km_s", "phase_rad",
                 "transfer_angle_rad", "land_error_km", "iterations")

    def __init__(self, **kw):
        for key in self.__slots__:
            setattr(self, key, kw.get(key))

    def __repr__(self) -> str:
        return (f"Window(launch={self.launch_jd:.1f}, tof={self.tof_days:.2f} yr, "
                f"C3={self.c3_km2_s2:.3f} km2/s2, "
                f"v_inf_arr={self.v_inf_arr_km_s:.3f} km/s)")

    @property
    def launch_iso(self) -> str:
        return Time(self.launch_jd, format="jd").isot[:10]

    @property
    def arrival_iso(self) -> str:
        return Time(self.arrival_jd, format="jd").isot[:10]


def solve_with_reason(launch_jd: float, tof_days: float, *,
                      long_way: bool = False):
    """Solve one pair and say why it failed, not just that it did.

    ``None`` alone throws away the distinction the solver draws on purpose. A
    time of flight shorter than the geometry's shortest arc has no solution at
    all; one that needs a relativistic arc has a solution this model cannot
    represent. Collapsing both to ``None`` makes a window scan look identical to
    a model that simply has nothing to say.
    """
    arrival_jd = launch_jd + tof_days
    # Only the four table reads sit under the epoch handler. The cached Horizons
    # table bounds both epochs, and an arrival outside it is a missing epoch
    # rather than a missing solution. lambert() is deliberately outside: its own
    # ValueErrors are solver facts (a collapsed y, a collinear pair, a negative
    # time of flight), and renaming them "epoch not covered" would report a bug
    # as a data gap.
    try:
        r1 = earth.position_km(launch_jd)
        r2 = target_barycentric_km(arrival_jd)
        v_e = earth.velocity_km_s(launch_jd)
        v_t = target_barycentric_km_s(arrival_jd)
    except ValueError as exc:
        return None, f"epoch not covered by the cached ephemeris: {exc}"
    try:
        sol = lambert.lambert(r1, r2, tof_days * DAY_S, MU_SUN,
                              long_way=long_way)
    except lambert.UnreachableTransfer as exc:
        return None, f"unreachable: {exc}"
    except lambert.RelativisticArc as exc:
        return None, f"too fast for a Newtonian arc: {exc}"
    err = lambert.land_error(r1, sol.v1, tof_days * DAY_S, MU_SUN, r2)
    d_dep = math.sqrt(sum((sol.v1[i] - v_e[i]) ** 2 for i in range(3)))
    d_arr = math.sqrt(sum((sol.v2[i] - v_t[i]) ** 2 for i in range(3)))
    return Window(
        launch_jd=launch_jd, arrival_jd=arrival_jd, tof_days=tof_days,
        c3_km2_s2=d_dep * d_dep, v_inf_dep_km_s=d_dep, v_inf_arr_km_s=d_arr,
        phase_rad=departure_phase_rad(launch_jd, arrival_jd),
        transfer_angle_rad=sol.transfer_angle_rad, land_error_km=err,
        iterations=sol.iterations,
    ), None


def solve(launch_jd: float, tof_days: float, *,
          long_way: bool = False) -> Window | None:
    r"""Solve one departure/arrival pair, or return ``None`` if unreachable.

    ``None`` is a real answer, not a failure: the sub-revolution branch cannot
    reach every time of flight for every geometry, the Newtonian model cannot
    represent the fast ones, and the caller needs to see the gap rather than a
    silent fallback onto some other arc. Use ``solve_with_reason`` to tell those
    two apart.
    """
    return solve_with_reason(launch_jd, tof_days, long_way=long_way)[0]


@dataclass(frozen=True)
class ScanResult:
    """What a sweep found, and what it could not solve.

    ``windows`` are the solved pairs, in grid order. ``no_window`` counts cells
    where ``solve()`` returned ``None``: a real answer, the geometry or the
    model having nothing to say. ``solver_errors`` counts cells where the solver
    raised instead.

    The two counts must not be summed. One is a fact about the trip, the other
    is a fact about this code. A sweep that quietly turned a bug into a missing
    window is precisely the failure this suite exists to catch, so the count
    travels with the result rather than living in a module global that a later
    run would overwrite.
    """

    windows: list[Window]
    no_window: int
    solver_errors: int

    def __len__(self) -> int:
        return len(self.windows)

    def __iter__(self):
        return iter(self.windows)


def scan(launch_jds, tof_days, *, long_way: bool = False) -> ScanResult:
    """Solve a whole grid, dropping the pairs that have no short-way solution.

    A sweep has to survive the whole grid. ``lambert`` raises ``ValueError`` on
    a genuinely degenerate cell -- Earth, the Sun and Proxima collinear, which a
    real launch-date grid hits as the transfer angle sweeps through 0 and 180
    degrees -- and one such cell must not end the run and throw away every
    window found so far. Those cells are counted in ``solver_errors`` rather
    than dropped silently, so a sweep that hit them is visible.

    ``solve() is None`` cells are still dropped, as before: those are real
    answers, not failures.
    """
    out: list[Window] = []
    no_window = 0
    solver_errors = 0
    for launch in launch_jds:
        for tof in tof_days:
            try:
                w = solve(float(launch), float(tof), long_way=long_way)
            except ValueError:
                solver_errors += 1
                continue
            if w is None:
                no_window += 1
            else:
                out.append(w)
    return ScanResult(out, no_window, solver_errors)