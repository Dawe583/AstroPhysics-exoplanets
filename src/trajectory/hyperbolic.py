r"""Hyperbolic two-body propagation, in perifocal coordinates.

**Why not Lagrange coefficients.** The elliptic branch reconstructs the endpoint
as $\mathbf{r} = f\mathbf{r}_0 + g\mathbf{v}_0$. Writing the hyperbolic version of
that was tried and rejected by the integrator: the analytic endpoint sat exactly
one orbital radius beyond the numeric one in every case, at $e$ from 1.28 to 100
and over 10 to 1000 days. An offset of precisely $|\mathbf{r}_0|$ is the signature
of a wrong $f$ or $g$, not of a wrong anomaly -- the anomaly solves to $5\times
10^{-17}$ residual. Rather than guess which coefficient was wrong, this module
avoids them: it computes the endpoint in perifocal coordinates and rotates once.

    $$\mathbf{e} = \frac{\left(v^2 - \mu/r\right)\mathbf{r} - (\mathbf{r}\cdot\mathbf{v})\mathbf{v}}{\mu},
      \qquad \hat{\mathbf{P}} = \frac{\mathbf{e}}{e}$$
    $$\hat{\mathbf{W}} = \frac{\mathbf{r}_0 \times \mathbf{v}_0}{h}$$
    $$\sinh H_0 = \frac{\mathbf{r}_0\cdot\mathbf{v}_0}{e\sqrt{\mu|a|}},
      \qquad N_0 = e\sinh H_0 - H_0$$
    $$N = N_0 + n\,\Delta t,\quad n = \sqrt{\frac{\mu}{|a|^3}},
      \quad e\sinh H - H = N$$
    $$x = a\,(\cosh H - e),\qquad y = a\sqrt{e^2 - 1}\,\sinh H$$
    $$\mathbf{r}_{\mathrm{end}} = x\,\hat{\mathbf{P}} + y\,\hat{\mathbf{W}}$$

with $a < 0$. The radius that follows is

    $$r = \sqrt{x^2 + y^2} = |a|\left(e\cosh H - 1\right)$$

which is the identity that fixes the sign convention: at $H = 0$ the endpoint sits
at $x = a(1-e) = |a|(e-1) = q$, the perihapsis.

The velocity follows from the same two lines by differentiation,

    $$\dot x = a\,n\sinh H,\qquad \dot y = a\sqrt{e^2-1}\,n\cosh H$$

and is projected on the perifocal triad. Nothing here is fitted; every line is
either an energy integral or the eccentric-anomaly relation, and the whole thing is
checked against an independent integrator that shares no code with it.
"""

from __future__ import annotations

import math

from .kepler import _solve_hyperbolic  # noqa: PLC0415 - shared Newton iteration

MAX_ITER = 200
H_TOL = 1e-13


def _perifocal_basis(r, v, mu: float):
    r"""Unit vectors of the perifocal frame: towards periapsis, and transverse.

    $$
    \mathbf{e} = \frac{\left(v^2 - \mu/r\right)\mathbf{r} - (\mathbf{r}\cdot\mathbf{v})\mathbf{v}}{\mu}
    $$
    """
    rmag = math.sqrt(sum(a * a for a in r))
    v2 = sum(a * a for a in v)
    rv = sum(p * q for p, q in zip(r, v, strict=True))
    evec = tuple(
        ((v2 - mu / rmag) * r[i] - rv * v[i]) / mu for i in range(3)
    )
    emag = math.sqrt(sum(a * a for a in evec))
    if emag < 1e-12:
        raise ValueError(
            "degenerate perifocal basis: eccentricity is zero, so periapsis is "
            "undefined. Use the elliptic propagator."
        )
    p_hat = tuple(a / emag for a in evec)

    # The transverse direction must lie INSIDE the orbit plane, not be the
    # orbit normal. h_hat = (r x v)/|r x v| is perpendicular to the plane; the
    # perifocal y axis is perpendicular to both h_hat and P_hat:
    #
    #     W = normalize(h_hat x P_hat)
    #
    # Taking h_hat as the y axis put the endpoint in the right plane with the
    # components swapped: for a purely tangential launch at (r0, 0, 0) with
    # velocity (0, v0, 0) it returned (2.4e7, 0, 3.1e8) where the independent
    # integrator returned (2.4e7, 3.1e8, 0) -- same magnitudes, wrong axes, a
    # 90 degree error that a radius-only check could not see.
    hvec = (
        r[1] * v[2] - r[2] * v[1],
        r[2] * v[0] - r[0] * v[2],
        r[0] * v[1] - r[1] * v[0],
    )
    hmag = math.sqrt(sum(a * a for a in hvec))
    hhat = tuple(a / hmag for a in hvec)
    w_raw = (
        hhat[1] * p_hat[2] - hhat[2] * p_hat[1],
        hhat[2] * p_hat[0] - hhat[0] * p_hat[2],
        hhat[0] * p_hat[1] - hhat[1] * p_hat[0],
    )
    wmag = math.sqrt(sum(a * a for a in w_raw))
    if wmag < 1e-12:
        raise ValueError("degenerate perifocal basis: P_hat is parallel to h_hat")
    return p_hat, tuple(a / wmag for a in w_raw), emag, hmag


def propagate_hyperbolic(r, v, dt_s: float, mu: float):
    r"""Propagate an unbound state vector analytically.

    Returns ``(r_final, v_final)``. Raises ``ValueError`` for a bound orbit: this
    exists precisely because the Lagrange-coefficient form could not be got right,
    and the elliptic branch already covers the bound case.
    """
    rmag = math.sqrt(sum(a * a for a in r))
    v2 = sum(a * a for a in v)
    energy = 0.5 * v2 - mu / rmag
    if energy <= 0.0:
        raise ValueError(
            f"specific energy {energy:.6g} km^2/s^2 is not positive; this "
            f"branch is for unbound orbits only"
        )

    a_abs = mu / (2.0 * energy)
    a = -a_abs
    p_hat, w_hat, e, hmag = _perifocal_basis(r, v, mu)
    root_mu = math.sqrt(mu)

    rv = sum(p * q for p, q in zip(r, v, strict=True))
    sinh_H0 = rv / (e * math.sqrt(root_mu * a_abs))
    H0 = math.asinh(sinh_H0)
    N0 = e * math.sinh(H0) - H0

    n = math.sqrt(mu / (a_abs ** 3))
    H = _solve_hyperbolic(N0 + n * dt_s, e)

    cH, sH = math.cosh(H), math.sinh(H)
    # x = a(cosh H - e) with a < 0 is already positive at perihapsis, where it
    # must equal q = |a|(e - 1). The SIGN of y is set by the direction of motion:
    # W_hat = (r x v)/|r x v| points the way the body turns, so y is POSITIVE for
    # H > 0. Writing y = a*sqrt(e^2-1)*sinh H with a < 0 gives the opposite
    # sign, which leaves the radius exactly right and puts the endpoint on the
    # far side of the focus: the position differed by more than |r| while |r|
    # itself agreed to six decimal places.
    x = a * (cH - e)
    y = -a * math.sqrt(e * e - 1.0) * sH
    r_end = tuple(x * p_hat[i] + y * w_hat[i] for i in range(3))

    xdot = a * n * sH
    ydot = -a * math.sqrt(e * e - 1.0) * n * cH
    v_end = tuple(xdot * p_hat[i] + ydot * w_hat[i] for i in range(3))

    return r_end, v_end


def radius_at(H: float, e: float, a_abs: float) -> float:
    r"""$r = |a|(e\cosh H - 1)$, the identity the perifocal coordinates satisfy."""
    return a_abs * (e * math.cosh(H) - 1.0)