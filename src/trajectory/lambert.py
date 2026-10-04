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

_STUMPFF_SERIES_LIMIT = 1.0
_STUMPFF_SERIES_TERMS = 60
_STUMPFF_CONVERGED = 1e-18

_SIN_TINY = 1e-14
_STEP_TINY = 1e-14
_DEFAULT_MAX_ITER = 300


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


def _solve_z(r1m: float, r2m: float, A: float, mu: float,
             dt_s: float, tol_s: float, max_iter: int):
    """Locate the dimensionless universal variable reproducing ``dt_s``."""
    root_mu = math.sqrt(mu)

    def signed(z: float) -> float:
        t = _dt_of_z(z, r1m, r2m, A, root_mu)
        return -math.inf if math.isnan(t) else t

    lo, hi = Z_FLOOR, Z_CEILING
    t_hi = signed(hi)
    if t_hi < dt_s:
        raise ValueError(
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
        $\mathbf{r}_2$ and takes the long-way angle.

    Raises
    ------
    ValueError
        Non-positive time of flight, collinear positions, or a time outside what
        the sub-revolution branch can reach.
    """
    if dt_s <= 0:
        raise ValueError(f"time of flight must be positive, got {dt_s}")

    if retrograde:
        r2 = (-r2[0], -r2[1], -r2[2])
        long_way = not long_way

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

    return LambertSolution(
        v1=tuple((r2[i] - f * r1[i]) / g for i in range(3)),
        v2=tuple((gdot * r2[i] - r1[i]) / g for i in range(3)),
        transfer_angle_rad=theta,
        z=z,
        iterations=iterations,
        time_residual_s=math.inf if math.isnan(t_res) else abs(t_res - dt_s),
    )


def land_error(r1, v1, dt_s: float, mu: float, r2_expected) -> float:
    r"""How far the returned arc actually lands from $\mathbf{r}_2$.

    The check that matters. A solver satisfying its own equations can still be
    wrong; what counts is whether propagating the velocities it returns for
    $\Delta t$ puts the spacecraft on the target. Uses the independent
    velocity-Verlet integrator in :mod:`.kepler`.
    """
    from .kepler import propagate_two_body_numeric

    r_end, _ = propagate_two_body_numeric(r1, v1, dt_s, mu, n_steps=40000)
    return math.sqrt(sum((a - b) ** 2
                         for a, b in zip(r_end, r2_expected, strict=True)))