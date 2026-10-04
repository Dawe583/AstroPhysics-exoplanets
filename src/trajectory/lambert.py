r"""Lambert's problem: the conic joining two positions in a given time.

Given two position vectors $\mathbf{r}_1$, $\mathbf{r}_2$ and a time of flight
$\Delta t$, find the velocity vectors that connect them under a two-body
attractive inverse-square field. Universal-variable formulation in Vallado's
convention, where the solved variable is the **dimensionless** $z$:

    $$\Delta\theta = \arccos\!\left(\frac{\mathbf{r}_1\cdot\mathbf{r}_2}{r_1 r_2}\right),
      \qquad A = \sin\Delta\theta\sqrt{\frac{r_1 r_2}{1-\cos\Delta\theta}}$$
    $$y(z) = r_1 + r_2 + \frac{A\left(z\,C_3(z) - 1\right)}{\sqrt{C_2(z)}},
      \qquad x = \sqrt{\frac{y}{C_2(z)}}$$
    $$\Delta t = \frac{x^{3}\,C_3(z) + A\sqrt{y}}{\sqrt{\mu}}$$
    $$f = 1 - \frac{y}{r_1},\qquad g = \frac{A\sqrt{y}}{\sqrt{\mu}},\qquad
      \dot g = 1 - \frac{y}{r_2}$$
    $$\mathbf{v}_1 = \frac{\mathbf{r}_2 - f\,\mathbf{r}_1}{g},\qquad
      \mathbf{v}_2 = \frac{\dot g\,\mathbf{r}_2 - \mathbf{r}_1}{g}$$

The cubic term is **$(y/C_2)^{3/2}$, not $y^{3/2}$**. Writing $y^{3/2}$ produces a
solver that satisfies its own time equation to $10^{-8}$ s and still lands
$2.5$ AU from the target when the returned velocities are propagated.

**Bugs this file records**, each of which produced plausible output first:

1. The $y^{3/2}$ above -- the one that matters.
2. Escaping an out-of-range $z$ by doubling it walks into $\cosh$ overflow on the
   negative side. $z = -4\pi^2$ is the physical floor and is held fixed;
   out-of-range evaluations read as $-\infty$ for bracketing.
3. A NaN at the midpoint was answered by re-centring without shrinking the
   bracket, so the same point was re-evaluated forever and the answer stayed
   outside the physical region.
4. The "secant" step was not the secant through the bracket endpoints. It walked
   $z$ out to $10^{32}$. Pure bisection replaces it: it cannot fail that way, needs
   no derivative of the time equation to be correct, and costs about fifty cheap
   evaluations at this tolerance.

Scope: transfers with fewer than one revolution. Multi-revolution transfers need
a different bracket and raise rather than returning something plausible.
"""

from __future__ import annotations

import math
from dataclasses import dataclass

#: Physical range of the dimensionless universal variable. The upper end is
#: held just below $4\pi^2$ because $C_2 = (1-\cos\sqrt{z})/z$ vanishes exactly
#: there, and the time of flight grows without bound as $z \to 4\pi^2$ from
#: below -- so every reachable time has a root on this interval. The lower end
#: is where $y$ first becomes positive; below it the arc has no solution and the
#: function reads as $-\infty$, which is what the bisection needs.
Z_CEILING = 4.0 * math.pi ** 2 - 1e-6
Z_FLOOR = -4.0 * math.pi ** 2

#: A full turn. ``transfer_angle`` needs it to fold a short-way angle into its
#: long-way partner, and its absence made ``long_way=True`` raise ``NameError``
#: at the one line that uses it -- so the entire long-way branch of this module
#: had never executed. See ``LongWayUnsupported``.
TWO_PI = 2.0 * math.pi

_STUMPFF_SERIES_LIMIT = 1.0
_STUMPFF_SERIES_TERMS = 60
_STUMPFF_CONVERGED = 1e-18

_SIN_TINY = 1e-14
_STEP_TINY = 1e-14

#: Below this fraction of the smaller endpoint radius the returned arc dives
#: inside the departure body rather than leaving it, and ``y`` collapses toward
#: zero. That is the degenerate "fly straight into the focus and out again"
#: family, and it is not a transfer. See ``_physical_floor``.
#:
#: This constant does NOT encode a speed limit, and it cannot. The departure
#: speed grows as $1/\sqrt{f}$, so relaxing it by a decade buys a speed up by
#: $\sqrt{10}$ -- past the speed of light within two decades, and relativistic
#: well before that. It only marks how far into the degenerate family the solver
#: is willing to follow the root; the physically meaningful ceiling is
#: ``NEWTONIAN_SPEED_LIMIT_C``.
Y_FLOOR_FRACTION = 0.01

#: Speed of light, km/s. Exact by the SI definition of the metre, so it is a
#: constant rather than a catalogue value and needs no provenance.
C_KM_S = 299792.458

#: Refuse to return an arc faster than this fraction of light speed. The Kepler
#: conic this module solves is a Newtonian two-body model, and it is only good
#: while the arc is slow compared to $c$: at $0.1c$, $\gamma - 1 = 5\times10^{-3}$,
#: so time dilation stretches the flight time by about half a percent and the
#: arc's shape is good to the same order. Beyond that the answer is not a slow
#: correction, it is the wrong model.
#:
#: This is the honest barrier for a ballistic Earth-to-Proxima arc. Earth to
#: 4.24 ly in a Newtonian two-body model needs $0.1c$ and 42 years, or $0.01c$
#: and 424 years; at $0.42c$ -- which the ``y`` threshold above happens to
#: produce -- the flight time is really about 11 years, not 10, and the arc
#: itself is not the one Newton would draw. There is no flight time that is both
#: useful and Newtonian here, which is why the mission needs continuous thrust
#: rather than a launch window.
NEWTONIAN_SPEED_LIMIT_C = 0.1

#: Hard stop for the downward walk, set well before ``cosh`` overflows. The
#: hyperbolic Stumpff forms evaluate ``cosh(sqrt(-z))``, and IEEE-754 doubles give
#: out at ``s ~ 710``, i.e. ``z ~ -5e5``. ``-1e5`` leaves a factor of five of
#: headroom; nothing physical needs the rest, since ``y`` has usually gone
#: negative long before.
Z_HARD_FLOOR = -1e5
_DEFAULT_MAX_ITER = 300

#: Longest step ``land_error``'s reference integrator is allowed to take, in km.
#: Chosen from measurement, not taste: on this solver's own arcs a step length of
#: 4e7 km gives 8.5e-9 relative landing error at 45 yr and 2.0e-8 at 60 yr, and
#: tightening it to 1.6e7 km buys only a factor of two because float
#: accumulation -- not truncation -- is the limit there. See ``land_error``.
MAX_STEP_KM = 4.0e7

#: Floor on the reference integrator's step count. Short transfers are cheap,
#: and 40000 steps was already sub-kilometre for them; keeping it as a floor
#: means nothing about a hundreds-of-days transfer changes.
MIN_LAND_ERROR_STEPS = 40000

#: Ceiling on it. Beyond this the flight is one this check cannot honestly
#: measure, and it says so instead of returning a truncation-limited number.
MAX_LAND_ERROR_STEPS = 4_000_000


class UnreachableTransfer(ValueError):
    """No arc of this geometry flies in the requested time.

    Distinct from the ordinary ``ValueError`` so a caller scanning a grid can tell
    "this pairing has no answer" from "this pairing is malformed" -- the search
    needs the first as data and must not swallow the second.
    """


class RelativisticArc(ValueError):
    """The requested arc needs a speed this Newtonian solver may not claim.

    Distinct from ``UnreachableTransfer``: the transfer exists and the solver
    finds it, but the arc it describes needs special relativity to be right, so
    returning it as a Newtonian conic would be a silent model error rather than
    a missing answer.
    """


class LongWayUnsupported(ValueError):
    """The long-way branch needs a different bracket, so this solver refuses it.

    Not an oversight left for later: the branch is unsolvable on the bracket
    this module carries, and the way it failed was the worst kind. Defining the
    missing ``TWO_PI`` alone turns ``NameError`` into a solver that bisects
    ``dt(z)`` where ``dt`` is neither monotone nor single-valued, and returns
    velocities of $10^{23}c$. See ``lambert``.
    """


class StepBudgetRefused(ValueError):
    """The landing check cannot measure this flight at any honest step size.

    Raised by :func:`land_error` rather than returning a number, because the
    number it would return is a property of the step size rather than of the
    arc. A caller that catches this knows its miss distance is unknown, not
    small.
    """


def stumpff_c2(z: float) -> float:
    r"""$C_2(z) = \frac{1 - \cos\sqrt{z}}{z}$, hyperbolic below zero."""
    if z > _STUMPFF_SERIES_LIMIT:
        s = math.sqrt(z)
        return (1.0 - math.cos(s)) / z
    if z < -_STUMPFF_SERIES_LIMIT:
        s = math.sqrt(-z)
        return (math.cosh(s) - 1.0) / (-z)
    term, total = 0.5, 0.5
    for n in range(1, _STUMPFF_SERIES_TERMS):
        term *= -z / ((2 * n + 1) * (2 * n + 2))
        total += term
        if abs(term) < _STUMPFF_CONVERGED * abs(total):
            break
    return total


def stumpff_c3(z: float) -> float:
    r"""$C_3(z) = \frac{\sqrt{z} - \sin\sqrt{z}}{z^{3/2}}$, hyperbolic below zero."""
    if z > _STUMPFF_SERIES_LIMIT:
        s = math.sqrt(z)
        return (s - math.sin(s)) / (s ** 3)
    if z < -_STUMPFF_SERIES_LIMIT:
        s = math.sqrt(-z)
        return (math.sinh(s) - s) / (s ** 3)
    term, total = 1.0 / 6.0, 1.0 / 6.0
    for n in range(1, _STUMPFF_SERIES_TERMS):
        term *= -z / ((2 * n + 2) * (2 * n + 3))
        total += term
        if abs(term) < _STUMPFF_CONVERGED * abs(total):
            break
    return total


@dataclass(frozen=True)
class LambertSolution:
    """One solution branch: the two end velocities, and how it was found."""

    v1: tuple[float, float, float]
    v2: tuple[float, float, float]
    transfer_angle_rad: float
    z: float
    iterations: int
    time_residual_s: float

    @property
    def v1_mag(self) -> float:
        return math.sqrt(sum(c * c for c in self.v1))

    @property
    def v2_mag(self) -> float:
        return math.sqrt(sum(c * c for c in self.v2))


def transfer_angle(r1, r2, long_way: bool = False) -> float:
    r"""Angle swept between the two positions, in $[0, 2\pi)$."""
    dot = sum(a * b for a, b in zip(r1, r2, strict=True))
    n1 = math.sqrt(sum(a * a for a in r1))
    n2 = math.sqrt(sum(b * b for b in r2))
    cos = max(-1.0, min(1.0, dot / (n1 * n2)))
    theta = math.acos(cos)
    return TWO_PI - theta if long_way else theta


def _y_of_z(z: float, r1m: float, r2m: float, A: float) -> float:
    c2, c3 = stumpff_c2(z), stumpff_c3(z)
    if c2 <= 0.0:
        return math.nan
    return r1m + r2m + A * (z * c3 - 1.0) / math.sqrt(c2)


def _dt_of_z(z: float, r1m: float, r2m: float, A: float, root_mu: float) -> float:
    r"""$\Delta t = \big[(y/C_2)^{3/2}C_3(z) + A\sqrt{y}\big]/\sqrt{\mu}$."""
    y = _y_of_z(z, r1m, r2m, A)
    c2 = stumpff_c2(z)
    if math.isnan(y) or y < 0.0 or c2 <= 0.0:
        return math.nan
    return (((y / c2) ** 1.5) * stumpff_c3(z) + A * math.sqrt(y)) / root_mu


def _physical_floor(r1m: float, r2m: float, A: float, root_mu: float):
    r"""Most negative ``z`` carrying a usable arc, and the flight time it reaches.

    ``Z_FLOOR`` is a bracket convention, not a wall, and this records where the
    real wall is. Walking ``z`` down, ``y = r_1 + r_2 + A(zC_3 - 1)/\sqrt{C_2}``
    falls, crosses zero, and turns negative. The solver then reads NaN and, being
    handed a one-sided function, collapses the bracket onto that NaN and returns
    velocities landing $4\times10^{13}$ km from the target while reporting a
    confident-looking $C_3$. That is the failure this function exists to stop.

    The floor sits at ``y = Y_FLOOR_FRACTION * min(r1, r2)`` rather than at
    ``y = 0``, because ``y \to 0`` is reachable and is not a transfer: it is the
    radial degenerate arc straight through the focus, with its periapsis inside
    the departure body. Earth to Proxima runs into exactly this -- a 10-year
    request solves only at ``y ~ 1.5 km**2`` against ``r1 ~ 1.5e8 km``. The
    shortest arc that stays outside the departure orbit is of order $10^4$ years;
    everything faster has no answer in the Sun's field at all.
    The floor is found by bisecting ``y`` over ``[Z_HARD_FLOOR, 0]``, not by
    walking down from ``Z_FLOOR``, and the direction matters. ``y(z)`` rises with
    ``z`` on the hyperbolic side, so for a wide transfer the crossing can sit
    *above* ``Z_FLOOR``: at $r_1 = r_2 = 1$ AU and $\Delta\theta = 170^\circ$,
    $A = 1.84\times10^7$ km gives $y(Z_{\text{FLOOR}}) = -3.0\times10^6$ km,
    already below the threshold. A downward-only walk would exit on its first
    iteration with no time at all, and the caller would then compare a finite
    ``dt_s`` against infinity and refuse every transfer -- including the valid
    ones. Bisecting on ``y`` finds the crossing from whichever side it lies.

    The bisection is bounded because ``Z_HARD_FLOOR`` is, not because of an
    iteration count. A fixed count would run ``z`` to $-10^{40}$ for a narrow
    geometry such as LEO to GEO where ``y`` never crosses at all, hand ``cosh``
    a ``sqrt`` of $10^{20}$, and raise ``OverflowError`` out of a perfectly valid
    transfer. ``math.cosh`` raises; it does not return infinity. An evaluation
    that raises or comes back NaN is treated as "below the threshold" and the
    search contracts towards it, which is the right answer in both directions.

    :param r1m: magnitude of the departure radius
    :param r2m: magnitude of the arrival radius
    :param A: Lambert's $A$ for the transfer angle
    :param root_mu: $\sqrt{\mu}$
    :returns: ``(z_floor, dt_min)`` -- the most negative usable ``z`` and the
        shortest time of flight it reaches. ``dt_min`` is infinite only when no
        ``z`` in range yields a non-degenerate arc, which the caller reports as
        unreachable rather than proceeding.
    """
    target_y = Y_FLOOR_FRACTION * min(r1m, r2m)

    def y_at(z: float) -> float:
        try:
            y = _y_of_z(z, r1m, r2m, A)
        except (OverflowError, ValueError):
            return -math.inf
        return -math.inf if math.isnan(y) else y

    lo, hi = Z_HARD_FLOOR, 0.0
    if y_at(lo) > target_y:
        # y never recovers within range; the whole hyperbolic side is degenerate.
        return lo, math.inf
    for _ in range(80):
        mid = 0.5 * (lo + hi)
        if y_at(mid) < target_y:
            lo = mid
        else:
            hi = mid
        if hi - lo < _STEP_TINY * max(1.0, abs(hi)):
            break
    dt = _dt_of_z(hi, r1m, r2m, A, root_mu)
    # Infinite means "no floor inside range", not "nothing is reachable": a
    # narrow geometry such as LEO to GEO never pushes y below the threshold, and
    # the whole hyperbolic side is usable there. The caller reads it as a lower
    # bound only when it is finite, so this must not be silently dropped.
    return hi, (dt if not math.isnan(dt) else math.inf)


def _solve_z(r1m: float, r2m: float, A: float, mu: float,
             dt_s: float, tol_s: float, max_iter: int):
    """Locate the dimensionless universal variable reproducing ``dt_s``."""
    root_mu = math.sqrt(mu)

    def signed(z: float) -> float:
        t = _dt_of_z(z, r1m, r2m, A, root_mu)
        return -math.inf if math.isnan(t) else t

    z_lo, dt_floor = _physical_floor(r1m, r2m, A, root_mu)
    lo, hi = z_lo, Z_CEILING
    if math.isfinite(dt_floor) and dt_s < dt_floor:
        raise UnreachableTransfer(
            f"time of flight {dt_s:.6g} s is below the shortest arc this geometry "
            f"has, {dt_floor:.6g} s "
            f"({dt_floor / 86400.0 / 365.25:.4g} yr); the faster arcs need "
            f"y < {Y_FLOOR_FRACTION:g} * min(r1, r2), where the conic dives "
            f"through the focus instead of leaving the departure body"
        )
    t_hi = signed(hi)
    if t_hi < dt_s:
        raise UnreachableTransfer(
            f"time of flight {dt_s:g} s exceeds what a sub-revolution transfer "
            f"from this geometry allows (max {t_hi:.6g} s); this solver does not "
            f"do multi-revolution branches"
        )

    z = 0.5 * (lo + hi)
    iterations = 0
    for iterations in range(1, max_iter + 1):
        t_mid = _dt_of_z(z, r1m, r2m, A, root_mu)
        if math.isnan(t_mid):
            # Out of range: this z is too small. Shrink the bracket AND advance
            # z. Leaving z where it was re-evaluates the same point until
            # max_iter runs out, and the answer stays outside the physical
            # region -- which is exactly what happened at dt = 60 d.
            lo = z
            z = 0.5 * (lo + hi)
            continue
        if abs(t_mid - dt_s) < tol_s:
            break
        if t_mid < dt_s:
            lo = z
        else:
            hi = z
        nxt = 0.5 * (lo + hi)
        converged = abs(nxt - z) < _STEP_TINY * max(1.0, abs(nxt))
        z = nxt
        if converged:
            break

    return z, _dt_of_z(z, r1m, r2m, A, root_mu), iterations


def lambert(r1, r2, dt_s: float, mu: float, *,
            long_way: bool = False,
            retrograde: bool = False,
            max_iter: int = _DEFAULT_MAX_ITER,
            tol_s: float = 1e-6) -> LambertSolution:
    r"""Solve Lambert's problem.

    Parameters
    ----------
    r1, r2
        Position vectors in any consistent unit; `mu` must match.
    dt_s
        Time of flight in seconds, strictly positive.
    mu
        Gravitational parameter.
    long_way, retrograde
        Branch selection. `long_way` sweeps more than $\pi$; `retrograde` negates
        $\mathbf{r}_2$ and takes the long-way angle. **Both raise
        :class:`LongWayUnsupported`** -- see below.

    Raises
    ------
    LongWayUnsupported
        For ``long_way=True``, and for ``retrograde=True`` (which selects the
        long way). This is a refusal, not a missing feature quietly tolerated:
        the long-way branch has no solution on the bracket this module carries.

        The long way has $A < 0$, and with $A$ negative the time equation
        $\Delta t(z)$ is neither monotone increasing nor single-valued on
        $[z_{\text{floor}}, 4\pi^2)$, which is exactly what :func:`_solve_z`
        assumes. Measured on a 1 AU to 1.2 AU geometry, $\Delta t$ runs 5.1e3 s
        at $z = -10^3$, 6.5e6 s at $z = 0$, and $4.2\times10^{29}$ s just below
        $4\pi^2$ -- so a bisection that only knows "too small, go right" walks
        off the end of the interval. It used to do exactly that: with
        ``TWO_PI`` defined it returned $|v_1| = 5.9\times10^{29}$ km/s, which is
        $2\times10^{24}c$. Before ``TWO_PI`` existed it raised ``NameError``
        here, so this branch had never run in this codebase at all.

        A real long-way arc does exist -- the same geometry bisected above
        $4\pi^2$ gives $|v_1| = 38.8$ km/s at 259 d -- but finding it needs a
        different bracket, and the poles of $C_2$ at every $4n^2\pi^2$ make
        $\Delta t(z)$ multi-valued there. Shipping the one-line fix would ship a
        branch returning $10^{23}c$, so the branch is refused by name instead.
    ValueError
        Non-positive time of flight, collinear positions, or a time outside what
        the sub-revolution branch can reach.
    RelativisticArc
        The arc exists but needs a speed this Newtonian model may not claim.
    """
    if dt_s <= 0:
        raise ValueError(f"time of flight must be positive, got {dt_s}")

    if long_way or retrograde:
        raise LongWayUnsupported(
            f"the long-way branch ({'retrograde' if retrograde else 'long_way'}"
            f"=True, transfer angle > 180 deg) is not solved by this module: it "
            f"needs a bracket on which dt(z) is monotone, and this one is not. "
            f"Short-way only; ask for the short way and check whether it "
            f"reaches, rather than receiving a long-way answer."
        )

    theta = transfer_angle(r1, r2, long_way)
    r1m = math.sqrt(sum(a * a for a in r1))
    r2m = math.sqrt(sum(b * b for b in r2))
    sin_t, cos_t = math.sin(theta), math.cos(theta)
    if abs(sin_t) < _SIN_TINY:
        raise ValueError("degenerate transfer: the two positions are collinear")
    A = sin_t * math.sqrt(r1m * r2m / (1.0 - cos_t))

    z, t_res, iterations = _solve_z(r1m, r2m, A, mu, dt_s, tol_s, max_iter)

    y = _y_of_z(z, r1m, r2m, A)
    if math.isnan(y) or y <= 0.0:
        raise ValueError(
            f"solver landed at z={z!r}, outside the physical region (y={y!r})"
        )
    root_y = math.sqrt(y)
    f = 1.0 - y / r1m
    g = A * root_y / math.sqrt(mu)
    gdot = 1.0 - y / r2m

    sol = LambertSolution(
        v1=tuple((r2[i] - f * r1[i]) / g for i in range(3)),
        v2=tuple((gdot * r2[i] - r1[i]) / g for i in range(3)),
        transfer_angle_rad=theta,
        z=z,
        iterations=iterations,
        time_residual_s=math.inf if math.isnan(t_res) else abs(t_res - dt_s),
    )
    fastest = max(sol.v1_mag, sol.v2_mag)
    limit = NEWTONIAN_SPEED_LIMIT_C * C_KM_S
    if fastest > limit:
        raise RelativisticArc(
            f"the arc solving this time of flight needs {fastest / C_KM_S:.4g}c "
            f"({fastest:.6g} km/s), above the {NEWTONIAN_SPEED_LIMIT_C:g}c that a "
            f"Newtonian two-body conic can represent; the transfer exists but "
            f"this model is not the one that describes it"
        )
    return sol


def land_error(r1, v1, dt_s: float, mu: float, r2_expected) -> float:
    r"""How far the returned arc actually lands from $\mathbf{r}_2$.

    The check that matters. A solver satisfying its own equations can still be
    wrong; what counts is whether propagating the velocities it returns for
    $\Delta t$ puts the spacecraft on the target. Uses the independent
    velocity-Verlet integrator in :mod:`.kepler`.

    The step count scales with $\Delta t$ so the step LENGTH stays bounded:

    .. math:: h = \frac{\Delta t}{n}, \qquad h|\mathbf{v}_1| \le
              \mathtt{MAX\_STEP\_KM}

    A fixed 40000 steps looked harmless because it was tuned against flights
    of a few hundred days, where it buys sub-kilometre accuracy. It never
    adapts, so $h|\mathbf{v}|$ came out at $10^9$ km -- a fixed $10^9$ km
    coarseness laid over a $4\times10^{13}$ km path -- and the truncation error
    grew linearly with $\Delta t$. Measured on this solver's own arcs: 2.7e-6
    relative at 45 yr, rising to 1.4e-5 at 1000 yr, for a solver that was
    correct throughout. Holding the step length fixed instead gives 8.5e-9 at
    45 yr and 2.0e-8 at 60 yr; below about $1.6\times10^7$ km the answer stops
    improving because float accumulation, not truncation, is then the limit.

    :data:`MAX_STEP_KM` is $4\times10^7$ km for that reason: it is within a
    factor of two of the roundoff floor at a third of the cost. A
    fourth-order Yoshida composition of the same integrator was measured
    against these arcs and is WORSE than Verlet here (5.2e-6 against 8.5e-9
    relative at 45 yr), so the second-order scheme is kept and the step, not
    the order, is what is fixed.

    Short flights keep the old 40000 steps as a floor
    (:data:`MIN_LAND_ERROR_STEPS`), so nothing about a hundreds-of-days
    transfer changes. A pathological $\Delta t$ would demand a step count with
    no useful answer, and that is refused by name rather than silently
    truncated back to something cheap.
    """
    v_mag = math.sqrt(sum(c * c for c in v1))
    n_steps = int(math.ceil(dt_s * v_mag / MAX_STEP_KM))
    n_steps = max(MIN_LAND_ERROR_STEPS, min(n_steps, MAX_LAND_ERROR_STEPS))
    if n_steps == MAX_LAND_ERROR_STEPS and dt_s * v_mag / MAX_STEP_KM > MAX_LAND_ERROR_STEPS:
        raise StepBudgetRefused(
            f"verifying a {dt_s / 86400.0:.4g} d flight at |v| = {v_mag:.6g} km/s "
            f"would need {dt_s * v_mag / MAX_STEP_KM:.3e} steps to hold the step "
            f"length under {MAX_STEP_KM:.3g} km, above the {MAX_LAND_ERROR_STEPS} "
            f"this check is allowed to run. Refusing rather than reporting a "
            f"truncation-limited number as the arc's miss distance."
        )
    from .kepler import propagate_two_body_numeric

    r_end, _ = propagate_two_body_numeric(r1, v1, dt_s, mu, n_steps=n_steps)
    return math.sqrt(sum((a - b) ** 2
                         for a, b in zip(r_end, r2_expected, strict=True)))