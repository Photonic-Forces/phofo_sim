r"""The method of moving asymptotes (MMA) and its globally convergent version (GCMMA), after Svanberg.

MMA is from Svanberg, IJNME 24, 359 (1987), GCMMA from Svanberg, SIAM J. Optim. 12, 555 (2002), both in the form
of Svanberg's 2007 notes "MMA and GCMMA - two methods for nonlinear optimization": the subproblem and its
primal-dual interior-point solver. Both solve

.. math::

    \min_{x, y, z} \; f_0(x) + a_0 z + \sum_i \left(c_i y_i + \tfrac{1}{2} d_i y_i^2\right)
    \quad \text{s.t.} \quad f_i(x) - a_i z - y_i \le 0, \quad x_\min \le x \le x_\max, \quad y, z \ge 0,

which with a0 = 1, a = 0, d = 1 and large c is the problem min f0 s.t. f_i <= 0, the y_i relaxing constraints that
cannot be met yet.

MMA: one call of `MMA.step` per iteration, with the gradients at the current x, and one evaluation::

    opt = MMA(n, m, xmin=0.0, xmax=1.0, move=0.05)
    for it in range(iterations):
        f0, df0, g, dg = evaluate(x)          # objective, its gradient (n), constraints g <= 0 (m), (m, n)
        x = opt.step(x, df0, g, dg)

GCMMA: the same outer iteration, but a step is taken only when its approximations of f0 and of every f_i lie
above the true values at the new point (they are conservative there). Until they do, the approximations are made
more convex (their parameters rho grow) and the subproblem is solved again. These inner iterations need the
values at each trial point, not the gradients::

    opt = GCMMA(n, m, xmin=0.0, xmax=1.0, move=0.05)
    for it in range(iterations):
        f0, df0, g, dg = evaluate(x)
        x = opt.step(x, f0, df0, g, dg, values)   # values(trial) -> (f0, g) at a trial point
        # opt.inner: the inner iterations of this step; opt.conservative: whether its last trial was

Each inner iteration costs one evaluation without gradients. GCMMA converges to a KKT point of a smooth problem
that does not change; MMA has no such guarantee and can oscillate. MMA costs one evaluation per iteration.

A pixel design whose eigenmode is followed is not such a problem (the mode can switch, robust designs can break, beta
steps change it), so MMA is the one to start with there (`phofo_sim.design`, note 11).

After the problem changes (a new projection sharpness beta), call `MMA.reset`: the asymptotes remember the old
problem.

Adaptive move limit (``move_min`` below ``move``): each variable has its own move limit, shrunk by ``move_shrink``
when its step reversed the one before and grown by ``move_grow`` (up to ``move``) when it kept the direction. It
damps a few variables that go back and forth at the fixed limit, but also shrinks the limits where a design has to
change topology. ``reset()`` restores every limit to ``move``. Off by default.
"""

from __future__ import annotations

from typing import TYPE_CHECKING

import numpy as np

if TYPE_CHECKING:
    from collections.abc import Callable
    from typing import Any

    from numpy.typing import ArrayLike, NDArray


class MMA:
    """MMA for n variables and m constraints, with bounds xmin <= x <= xmax.

    Parameters
    ----------
    n : int
        The number of variables.
    m : int
        The number of constraints f_i(x) <= 0.
    xmin, xmax : float or array_like of float, shape (n,)
        The bounds of the variables, one for all or one each.
    move : float, default 0.2
        The largest step of a variable per iteration, as a fraction of xmax - xmin.
    c : float, default 1e3
        The price of the relaxation y_i of each constraint: large, so that a feasible point is preferred.
    asyinit : float, default 0.5
        The distance of the first two asymptotes from x, as a fraction of xmax - xmin (Svanberg's notes).
    asyincr : float, default 1.2
        The factor by which the asymptotes move away when a variable kept its direction.
    asydecr : float, default 0.7
        The factor by which they move closer when it turned back.
    move_min : float, optional
        The adaptive move limit (module docstring): each variable's limit lies between `move_min` and `move`.
        Default: None, which keeps every limit at `move`.
    move_shrink : float, default 0.7
        The factor of the adaptive limit after a reversed step.
    move_grow : float, default 1.1
        The factor of the adaptive limit after a step in the same direction.

    Raises
    ------
    ValueError
        If `move_min` is not in (0, `move`].

    Notes
    -----
    ``moves`` holds the move limit of each variable for the next step.
    """

    def __init__(
        self,
        n: int,
        m: int,
        xmin: float | ArrayLike,
        xmax: float | ArrayLike,
        move: float = 0.2,
        c: float = 1e3,
        asyinit: float = 0.5,
        asyincr: float = 1.2,
        asydecr: float = 0.7,
        move_min: float | None = None,
        move_shrink: float = 0.7,
        move_grow: float = 1.1,
    ) -> None:
        self.n, self.m = n, m
        self.xmin, self.xmax = np.asarray(xmin, float) * np.ones(n), np.asarray(xmax, float) * np.ones(n)
        self.move, self.asyinit, self.asyincr, self.asydecr = move, asyinit, asyincr, asydecr
        if move_min is not None and not 0 < move_min <= move:
            raise ValueError(f"move_min {move_min} must lie in (0, move = {move}]")
        self.move_min, self.move_shrink, self.move_grow = move_min, move_shrink, move_grow
        self.a0, self.a, self.c, self.d = 1.0, np.zeros(m), c * np.ones(m), np.ones(m)
        self.reset()

    def reset(self) -> None:
        """Forget the asymptotes and the adaptive move limits.

        Call it after the problem changed, e.g. after a new projection sharpness.
        """
        self.k = 0
        self.xold1 = self.xold2 = self.low = self.upp = None
        self.moves = np.full(self.n, float(self.move))

    def _asymptotes(self, x):
        """The lower and upper asymptotes at x (Svanberg's rules), and the bounds alfa, beta of the subproblem."""
        self.k += 1
        span = self.xmax - self.xmin
        if self.k <= 2:
            low, upp = x - self.asyinit * span, x + self.asyinit * span
        else:
            sign = (x - self.xold1) * (self.xold1 - self.xold2)
            factor = np.where(sign > 0, self.asyincr, np.where(sign < 0, self.asydecr, 1.0))
            low = x - factor * (self.xold1 - self.low)
            upp = x + factor * (self.upp - self.xold1)
            low = np.clip(low, x - 10 * span, x - 0.01 * span)
            upp = np.clip(upp, x + 0.01 * span, x + 10 * span)
        alfa = np.maximum.reduce([low + 0.1 * (x - low), x - self.moves * span, self.xmin])
        beta = np.minimum.reduce([upp - 0.1 * (upp - x), x + self.moves * span, self.xmax])
        return low, upp, alfa, beta

    def _remember(self, x, xnew, low, upp):
        if self.move_min is not None and self.xold1 is not None:
            # the adaptive move limit: shrink where this step reversed the last one, grow where it went on
            span = self.xmax - self.xmin
            turn = (xnew - x) * (x - self.xold1)
            tiny = (1e-6 * span) ** 2
            factor = np.where(turn < -tiny, self.move_shrink, np.where(turn > tiny, self.move_grow, 1.0))
            self.moves = np.clip(self.moves * factor, self.move_min, self.move)
        self.xold2, self.xold1, self.low, self.upp = self.xold1, x.copy(), low, upp

    def _approximations(self, x, low, upp, df0dx, dfdx):
        """MMA's approximations at x with the asymptotes low, upp: (p0, q0) of the objective and (P, Q), a row per
        constraint; f_i(y) ~ P_i . 1 / (upp - y) + Q_i . 1 / (y - low) + a constant."""
        span = self.xmax - self.xmin
        ux2, xl2 = (upp - x) ** 2, (x - low) ** 2
        raa = 1e-5 / np.maximum(span, 1e-5)
        p0, q0 = np.maximum(df0dx, 0), np.maximum(-df0dx, 0)
        pq0 = 1e-3 * (p0 + q0) + raa
        p0, q0 = (p0 + pq0) * ux2, (q0 + pq0) * xl2
        dfdx = np.atleast_2d(dfdx)
        P, Q = np.maximum(dfdx, 0), np.maximum(-dfdx, 0)
        PQ = 1e-3 * (P + Q) + raa
        return p0, q0, (P + PQ) * ux2, (Q + PQ) * xl2

    def _subproblem(self, low, upp, alfa, beta, p0, q0, P, Q, b):
        """The minimizer of the subproblem with these approximations (b: their constants, sign as _subsolv's)."""
        return _subsolv(self.m, self.n, low, upp, alfa, beta, p0, q0, P, Q, self.a0, self.a, b, self.c, self.d)

    def step(self, x: ArrayLike, df0dx: ArrayLike, fval: ArrayLike, dfdx: ArrayLike) -> NDArray[np.floating]:
        """The next x from the values and gradients at x.

        Parameters
        ----------
        x : array_like of float, shape (n,)
            The current point.
        df0dx : array_like of float, shape (n,)
            The gradient of the objective at x.
        fval : array_like of float, shape (m,)
            The constraints f_i at x (feasible where <= 0).
        dfdx : array_like of float, shape (m, n)
            Their gradients, a row per constraint.

        Returns
        -------
        ndarray of float, shape (n,)
            The next point, within the bounds and the move limits.
        """
        x = np.asarray(x, float)
        low, upp, alfa, beta = self._asymptotes(x)
        p0, q0, P, Q = self._approximations(x, low, upp, df0dx, dfdx)
        b = P @ (1 / (upp - x)) + Q @ (1 / (x - low)) - np.asarray(fval, float)
        xnew = self._subproblem(low, upp, alfa, beta, p0, q0, P, Q, b)
        self._remember(x, xnew, low, upp)
        return xnew


class GCMMA(MMA):
    """GCMMA for n variables and m constraints: MMA with inner iterations that make each step conservative.

    The method of Svanberg's 2007 notes, sections 5 and 6, with the rho update of his gcmma codes.

    Parameters
    ----------
    n : int
        The number of variables.
    m : int
        The number of constraints f_i(x) <= 0.
    xmin, xmax : float or array_like of float, shape (n,)
        The bounds of the variables, one for all or one each.
    max_inner : int, default 15
        The most inner iterations of one step; when they run out, the last trial point is taken anyway
        (``conservative`` is then False). Svanberg's codes allow 15.
    tolerance : float, default 1e-7
        An approximation within this of the true value counts as conservative (epsimin of the notes).
    **mma_options
        The other arguments of `MMA`: ``move``, ``c``, the asymptote rules and the adaptive move limit.

    Notes
    -----
    After each step: ``inner`` (the inner iterations, each one more evaluation of ``values``), ``conservative``,
    and ``f0``, ``fval``: the values at the point returned, from its evaluation by ``values``.
    """

    def __init__(
        self,
        n: int,
        m: int,
        xmin: float | ArrayLike,
        xmax: float | ArrayLike,
        max_inner: int = 15,
        tolerance: float = 1e-7,
        **mma_options: Any,
    ) -> None:
        super().__init__(n, m, xmin, xmax, **mma_options)
        self.max_inner, self.tolerance = max_inner, tolerance
        self.inner, self.conservative, self.f0, self.fval = 0, None, None, None

    def step(
        self,
        x: ArrayLike,
        f0val: float,
        df0dx: ArrayLike,
        fval: ArrayLike,
        dfdx: ArrayLike,
        values: Callable[[NDArray[np.floating]], tuple[float, ArrayLike]],
    ) -> NDArray[np.floating]:
        """The next x from the values and gradients at x, after inner iterations until the step is conservative.

        Parameters
        ----------
        x : array_like of float, shape (n,)
            The current point.
        f0val : float
            The objective at x.
        df0dx : array_like of float, shape (n,)
            The gradient of the objective at x.
        fval : array_like of float, shape (m,)
            The constraints f_i at x (feasible where <= 0).
        dfdx : array_like of float, shape (m, n)
            Their gradients, a row per constraint.
        values : callable
            ``values(trial) -> (f0, fval)``: the objective and the constraints at a trial point, without gradients.

        Returns
        -------
        ndarray of float, shape (n,)
            The next point. Its values are kept in ``f0`` and ``fval``.
        """
        x = np.asarray(x, float)
        fval = np.asarray(fval, float)
        dfdx = np.atleast_2d(dfdx)
        low, upp, alfa, beta = self._asymptotes(x)
        span = np.maximum(self.xmax - self.xmin, 1e-5)
        # the starting rho of this outer iteration (Svanberg's asymp)
        raa0 = max(1e-5, 0.1 / self.n * float(np.abs(df0dx) @ span))
        raa = np.maximum(1e-5, 0.1 / self.n * (np.abs(dfdx) @ span))
        ux1, xl1 = upp - x, x - low
        p0n, q0n = np.maximum(df0dx, 0), np.maximum(-df0dx, 0)
        Pn, Qn = np.maximum(dfdx, 0), np.maximum(-dfdx, 0)
        self.inner = 0
        while True:
            # the approximations with the current rho (Svanberg's gcmmasub)
            pq0 = p0n + q0n
            p0 = (p0n + 1e-3 * pq0 + raa0 / span) * ux1**2
            q0 = (q0n + 1e-3 * pq0 + raa0 / span) * xl1**2
            PQ = Pn + Qn
            P = (Pn + 1e-3 * PQ + raa[:, None] / span) * ux1**2
            Q = (Qn + 1e-3 * PQ + raa[:, None] / span) * xl1**2
            r0 = f0val - p0 @ (1 / ux1) - q0 @ (1 / xl1)
            r = fval - P @ (1 / ux1) - Q @ (1 / xl1)
            xnew = _subsolv(self.m, self.n, low, upp, alfa, beta, p0, q0, P, Q, self.a0, self.a, -r, self.c, self.d)
            f0app = r0 + p0 @ (1 / (upp - xnew)) + q0 @ (1 / (xnew - low))
            fapp = r + P @ (1 / (upp - xnew)) + Q @ (1 / (xnew - low))
            f0new, fnew = values(xnew)
            fnew = np.asarray(fnew, float)
            self.conservative = bool(f0app + self.tolerance >= f0new and np.all(fapp + self.tolerance >= fnew))
            if self.conservative or self.inner >= self.max_inner:
                break
            self.inner += 1
            # make the approximations that were not conservative more convex (Svanberg's raaupdate)
            d = (xnew - x) ** 2 * (upp - low) / ((upp - xnew) * (xnew - low) * span)
            raacof = max(float(d.sum()), 1e-12)
            if f0new > f0app + 0.5 * self.tolerance:
                raa0 = min(1.1 * (raa0 + (f0new - f0app) / raacof), 10 * raa0)
            grow = fnew > fapp + 0.5 * self.tolerance
            raa = np.where(grow, np.minimum(1.1 * (raa + (fnew - fapp) / raacof), 10 * raa), raa)
        self.f0, self.fval = f0new, fnew
        self._remember(x, xnew, low, upp)
        return xnew


def _subsolv(m, n, low, upp, alfa, beta, p0, q0, P, Q, a0, a, b, c, d, epsimin=1e-9):
    """Primal-dual Newton method for the MMA subproblem, with the barrier parameter epsi lowered tenfold until epsimin."""
    eem = np.ones(m)
    x = 0.5 * (alfa + beta)
    y, z, lam, s = eem.copy(), 1.0, eem.copy(), eem.copy()
    xsi = np.maximum(1 / (x - alfa), 1)
    eta = np.maximum(1 / (beta - x), 1)
    mu = np.maximum(eem, 0.5 * c)
    zet = 1.0

    def residual(x, y, z, lam, xsi, eta, mu, zet, s, epsi):
        ux1, xl1 = upp - x, x - low
        plam, qlam = p0 + P.T @ lam, q0 + Q.T @ lam
        gvec = P @ (1 / ux1) + Q @ (1 / xl1)
        rex = plam / ux1**2 - qlam / xl1**2 - xsi + eta
        rey = c + d * y - mu - lam
        rez = a0 - zet - a @ lam
        relam = gvec - a * z - y + s - b
        return np.concatenate(
            [
                rex,
                rey,
                [rez],
                relam,
                xsi * (x - alfa) - epsi,
                eta * (beta - x) - epsi,
                mu * y - epsi,
                [zet * z - epsi],
                lam * s - epsi,
            ]
        )

    epsi = 1.0
    while epsi > epsimin:
        r = residual(x, y, z, lam, xsi, eta, mu, zet, s, epsi)
        rnorm, rmax = np.linalg.norm(r), np.abs(r).max()
        it = 0
        while rmax > 0.9 * epsi and it < 200:
            it += 1
            ux1, xl1 = upp - x, x - low
            ux2, xl2 = ux1**2, xl1**2
            plam, qlam = p0 + P.T @ lam, q0 + Q.T @ lam
            gvec = P @ (1 / ux1) + Q @ (1 / xl1)
            GG = P / ux2 - Q / xl2
            delx = plam / ux2 - qlam / xl2 - epsi / (x - alfa) + epsi / (beta - x)
            dely = c + d * y - lam - epsi / y
            delz = a0 - a @ lam - epsi / z
            dellam = gvec - a * z - y - b + epsi / lam
            diagx = 2 * (plam / (ux1 * ux2) + qlam / (xl1 * xl2)) + xsi / (x - alfa) + eta / (beta - x)
            diagy = d + mu / y
            diaglamyi = s / lam + 1 / diagy
            # m < n here: eliminate x and solve the (m + 1) system for lam and z
            blam = dellam + dely / diagy - GG @ (delx / diagx)
            Alam = np.diag(diaglamyi) + (GG / diagx) @ GG.T
            AA = np.block([[Alam, a[:, None]], [a[None, :], np.array([[-zet / z]])]])
            sol = np.linalg.solve(AA, np.concatenate([blam, [delz]]))
            dlam, dz = sol[:m], sol[m]
            dx = -delx / diagx - (GG.T @ dlam) / diagx
            dy = -dely / diagy + dlam / diagy
            dxsi = -xsi + epsi / (x - alfa) - xsi * dx / (x - alfa)
            deta = -eta + epsi / (beta - x) + eta * dx / (beta - x)
            dmu = -mu + epsi / y - mu * dy / y
            dzet = -zet + epsi / z - zet * dz / z
            ds = -s + epsi / lam - s * dlam / lam
            xx = np.concatenate([y, [z], lam, xsi, eta, mu, [zet], s])
            dxx = np.concatenate([dy, [dz], dlam, dxsi, deta, dmu, [dzet], ds])
            stmxx = np.max(-1.01 * dxx / xx)
            stmalbe = max(np.max(-1.01 * dx / (x - alfa)), np.max(1.01 * dx / (beta - x)))
            steg = 1 / max(stmalbe, stmxx, 1.0)
            old = (x, y, z, lam, xsi, eta, mu, zet, s)
            for _ in range(50):
                x, y, z, lam, xsi, eta, mu, zet, s = (
                    o + steg * do for o, do in zip(old, (dx, dy, dz, dlam, dxsi, deta, dmu, dzet, ds))
                )
                r = residual(x, y, z, lam, xsi, eta, mu, zet, s, epsi)
                if np.linalg.norm(r) <= rnorm:
                    break
                steg /= 2
            rnorm, rmax = np.linalg.norm(r), np.abs(r).max()
        epsi *= 0.1
    return x
