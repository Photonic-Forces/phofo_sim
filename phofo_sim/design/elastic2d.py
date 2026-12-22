r"""2D elasticity on a pixel grid with a density per pixel, its eigenmodes and their derivatives.

Plane stress or plane strain of any solid Material, its eigenmodes, and the derivatives of an eigenvalue and of
any functional of a mode with respect to the densities.

One element per pixel (quads of order `order`, 2 by default), the density constant on it. The stiffness is the
plane-reduced stiffness of the material divided by its density, so the eigenvalue is ω² / 10¹² as in
phofo_sim.physics.mechanics, and the mass matrix is ∫ m(rho_bar) u·v.

Boundary conditions follow the conventions of phofo_sim.physics.mechanics: every side gets one of
"symmetric" (normal displacement 0, a mirror plane for modes even in it), "antisymmetric" (tangential
displacement 0), "clamped" or "free".

2D is a surrogate: its frequencies are off by an amount that differs between designs. Compare designs in 2D, decide
in 3D (`phofo_sim.design`, notes 4 and 5).

Derivatives. For a mode (λ, q) with q M q = 1 (`PixelModel.eigenvalue_sensitivity`):

.. math::

    \frac{d\lambda}{d\bar\rho_e} = q^T (dK_e - \lambda\, dM_e)\, q,

and for a functional F(λ, q, rho_bar) that is homogeneous of degree 0 in q (unchanged by scaling the mode; write
it with q M q in the denominator), with y from (K - λM) y = ∂F/∂q, y M q = 0 (`ModeAdjoint.term`):

.. math::

    \frac{dF}{d\bar\rho_e} = \frac{\partial F}{\partial\bar\rho_e}
        + \frac{\partial F}{\partial\lambda} \frac{d\lambda}{d\bar\rho_e} - y^T (dK_e - \lambda\, dM_e)\, q.

K - λM is singular (q is its null vector), so y comes from Nelson's method (`ModeAdjoint`): one factorization per
mode, which serves every functional of it. The mode must be simple: for two modes closer than the change of the
design moves them, the derivative of either one is not defined.

Examples
--------
>>> grid = PixelGrid(lx=0.228, ly=0.200, h=0.005)
>>> model = PixelModel(grid, Silicon(), boundary={"left": "symmetric", "bottom": "symmetric",
...                                               "right": "clamped", "top": "free"})
>>> model.set_design(rbar)                       # projected densities, one per pixel
>>> modes = model.modes(near=10.6e9, n_modes=6)  # eigenvalues λ = ω² / 10¹², vectors with q M q = 1
"""

from __future__ import annotations

import warnings
from typing import TYPE_CHECKING

import numpy as np
import scipy.sparse.linalg as spla

from ..linalg import factorize
from ..linalg.operators import to_scipy
from ..messages import InaccurateFactorizationWarning, warn
from ..units import mechanical_eigenvalue, mechanical_frequency
from .density import SIDES, SIMP, PedersenMass

if TYPE_CHECKING:
    from collections.abc import Callable, Mapping, Sequence

    from ngsolve import CoefficientFunction, GridFunction
    from numpy.typing import ArrayLike, NDArray

    from ..materials import Material
    from .density import PixelGrid

BOUNDARY_KINDS = ("symmetric", "antisymmetric", "clamped", "free")
PLANES = ("stress", "strain")
RESIDUAL_LIMIT = 1e-6
"""Modes with ``|K q - λ M q| / |K q|`` above this are reported as not converged."""

_NORMAL_AXIS = {"left": 0, "right": 0, "bottom": 1, "top": 1}


def plane_stiffness(material: Material, plane: str = "stress") -> tuple[NDArray[np.floating], NDArray[np.floating]]:
    """The plane stiffness of a solid material, and the row that gives the trace of the strain.

    A slab of finite thickness lies between plane stress and plane strain, nearer to plane strain where its
    features are narrower than it is thick.

    Parameters
    ----------
    material : Material
        A solid material.
    plane : {"stress", "strain"}, default "stress"
        ``"stress"``: σ_zz = σ_yz = σ_xz = 0 (a thin slab), the out-of-plane strains condensed out; for cubic
        silicon along its axes Q11 = C11 - C12²/C11 and tr ε = (1 - C12/C11)(ε_xx + ε_yy). ``"strain"``:
        ε_zz = ε_yz = ε_xz = 0 (an infinitely thick slab).

    Returns
    -------
    Q : ndarray of float, shape (3, 3)
        The plane stiffness in Pa on (ε_xx, ε_yy, γ_xy = 2 ε_xy), so that σ = Q ε.
    trace : ndarray of float, shape (3,)
        The row with tr ε = trace · (ε_xx, ε_yy, γ_xy).

    Raises
    ------
    ValueError
        If `plane` is unknown, or the material is not solid.
    """
    if plane not in PLANES:
        raise ValueError(f"Unknown plane {plane!r}: use 'stress' or 'strain'.")
    if not material.is_solid:
        raise ValueError(f"{material.name} has no stiffness: a pixel model needs a solid material.")
    C = np.asarray(material.stiffness, float)
    inplane, outplane = [0, 1, 5], [2, 3, 4]  # Voigt xx, yy, xy; zz, yz, xz
    Cpp = C[np.ix_(inplane, inplane)]
    if plane == "strain":
        return Cpp, np.array([1.0, 1.0, 0.0])
    X = np.linalg.solve(C[np.ix_(outplane, outplane)], C[np.ix_(outplane, inplane)])  # ε_out = -X ε_in
    Q = Cpp - C[np.ix_(inplane, outplane)] @ X
    return 0.5 * (Q + Q.T), np.array([1.0, 1.0, 0.0]) - X[0]


class PixelModel:
    """The pixel mesh, its displacement space and the forms whose coefficients are the pixel densities.

    Parameters
    ----------
    grid : PixelGrid
        The pixel grid.
    material : Material
        A solid phofo_sim material, e.g. ``Silicon(stiffness=(166e9, 64e9, 80e9), density=2330)``.
    boundary : dict of str to str
        ``{side: kind}`` for all four sides ("left", "right", "bottom", "top"), the kind one of
        `BOUNDARY_KINDS`: "symmetric", "antisymmetric", "clamped" or "free".
    plane : {"stress", "strain"}, default "stress"
        Plane stress or plane strain, see `plane_stiffness`.
    order : int, default 2
        The polynomial order of the displacement, one element per pixel.
    stiffness : callable, optional
        The interpolation of the stiffness in rho_bar, giving (value, derivative). Default: `SIMP` ().
    mass : callable, optional
        The interpolation of the mass, likewise. Default: `PedersenMass` ().

    Raises
    ------
    ValueError
        If a side has no boundary condition, or an unknown side or kind is given.
    """

    def __init__(
        self,
        grid: PixelGrid,
        material: Material,
        boundary: Mapping[str, str],
        plane: str = "stress",
        order: int = 2,
        stiffness: Callable[[NDArray[np.floating]], tuple[np.ndarray, np.ndarray]] | None = None,
        mass: Callable[[NDArray[np.floating]], tuple[np.ndarray, np.ndarray]] | None = None,
    ) -> None:
        from ngsolve import VectorH1
        from ngsolve.meshes import MakeStructured2DMesh

        missing = [s for s in SIDES if s not in boundary]
        unknown = [s for s in boundary if s not in SIDES]
        bad = [f"{s}: {k}" for s, k in boundary.items() if k not in BOUNDARY_KINDS]
        if missing or unknown or bad:
            raise ValueError(
                "Give a boundary condition for each of the sides left, right, bottom, top, one of "
                f"{', '.join(BOUNDARY_KINDS)}."
                + (f" Missing: {', '.join(missing)}." if missing else "")
                + (f" Unknown sides: {', '.join(unknown)}." if unknown else "")
                + (f" Unknown kinds: {', '.join(bad)}." if bad else "")
            )
        self._init_material(grid, material, boundary, plane, order, stiffness, mass)
        g = grid
        self.mesh = MakeStructured2DMesh(quads=True, nx=g.nx, ny=g.ny, mapping=lambda s, t: (g.lx * s, g.ly * t))
        fixed = {0: [], 1: []}  # the sides where u_x (0) and u_y (1) are zero
        for side, kind in self.boundary.items():
            normal = _NORMAL_AXIS[side]
            if kind in ("symmetric", "clamped"):
                fixed[normal].append(side)
            if kind in ("antisymmetric", "clamped"):
                fixed[1 - normal].append(side)
        self.fes = VectorH1(self.mesh, order=order, dirichletx="|".join(fixed[0]), dirichlety="|".join(fixed[1]))
        self.free = np.array(list(self.fes.FreeDofs()), bool)
        self.free_dofs = np.flatnonzero(self.free)
        self.n = self.mesh.ne
        self._check_pixel_order()
        self._init_forms()

    def _init_material(
        self,
        grid: PixelGrid,
        material: Material,
        boundary: Mapping[str, str],
        plane: str,
        order: int,
        stiffness: Callable[[NDArray[np.floating]], tuple[np.ndarray, np.ndarray]] | None,
        mass: Callable[[NDArray[np.floating]], tuple[np.ndarray, np.ndarray]] | None,
    ) -> None:
        """The model's grid, material and interpolations (the arguments as the constructor takes them): the first
        part of the constructor, for a subclass that makes a mesh of its own."""
        self.grid, self.material, self.boundary, self.plane, self.order = grid, material, dict(boundary), plane, order
        self.stiffness = stiffness or SIMP()
        self.mass = mass or PedersenMass()
        self.Q, self.trace_row = plane_stiffness(material, plane)
        self.density = float(material.density)

    def _init_forms(self) -> None:
        """The stiffness and mass forms with the pixel densities as coefficients, on ``self.fes``: the last part of
        the constructor, for a subclass that makes a mesh of its own."""
        from ngsolve import L2, BilinearForm, GridFunction, dx

        L0 = L2(self.mesh, order=0)
        self._s, self._m = GridFunction(L0), GridFunction(L0)
        u, v = self.fes.TnT()
        self.integration_order = 2 * self.order  # exact for K and M on a quad of constant density
        self._K = BilinearForm(self._s * self.energy_density(u, v) * dx(bonus_intorder=0))
        self._M = BilinearForm(self._m * u * v * dx(bonus_intorder=0))
        self._a, self._b = GridFunction(self.fes), GridFunction(self.fes)
        self.rbar = None

    def _check_pixel_order(self):
        """The elements of the structured mesh are the pixels in the order of the grid (x fastest)."""
        from ngsolve import CF, Integrate, x, y

        area = np.array(Integrate(CF(1), self.mesh, element_wise=True))
        centres = np.c_[np.array(Integrate(x, self.mesh, element_wise=True)) / area,
                        np.array(Integrate(y, self.mesh, element_wise=True)) / area]  # fmt: skip
        if self.n != self.grid.n or np.abs(centres - self.grid.centres).max() > 1e-6 * self.grid.h:
            raise RuntimeError("The elements of NGSolve's structured mesh are not numbered as the pixels.")

    # ------------------------------------------------------------------------------------- forms and fields

    def energy_density(self, u: CoefficientFunction, v: CoefficientFunction) -> CoefficientFunction:
        """The stiffness integrand σ(u) : ε(v) / density at unit stiffness factor.

        Divided by the density so that the eigenvalue is ω² / 10¹².

        Parameters
        ----------
        u, v : ngsolve.CoefficientFunction
            Trial and test functions, or GridFunctions.

        Returns
        -------
        ngsolve.CoefficientFunction
            The integrand.
        """
        from ngsolve import Grad, Sym

        eu, ev = Sym(Grad(u)), Sym(Grad(v))
        a = (eu[0, 0], eu[1, 1], 2 * eu[0, 1])
        b = (ev[0, 0], ev[1, 1], 2 * ev[0, 1])
        Q = self.Q / self.density
        terms = [Q[i, j] * a[j] * b[i] for i in range(3) for j in range(3) if abs(Q[i, j]) > 1e-12 * abs(Q).max()]
        return sum(terms[1:], terms[0])

    def trace(self, u: GridFunction) -> CoefficientFunction:
        """The trace of the strain of a displacement field, with the out-of-plane strain of plane stress included.

        Parameters
        ----------
        u : ngsolve.GridFunction
            The displacement.

        Returns
        -------
        ngsolve.CoefficientFunction
            The trace tr ε.
        """
        from ngsolve import Grad

        G = Grad(u)
        t = self.trace_row
        out = t[0] * G[0, 0] + t[1] * G[1, 1]
        if abs(t[2]) > 1e-12:
            out = out + t[2] * (G[0, 1] + G[1, 0])
        return out

    def field(self, vector: ArrayLike, which: int = 0) -> GridFunction:
        """A GridFunction of a vector on the free DOF, zero on the fixed ones.

        Parameters
        ----------
        vector : array_like of float
            The values on the free DOF.
        which : {0, 1}, default 0
            Which of the two scratch fields to use: the next call with the same `which` overwrites the field.

        Returns
        -------
        ngsolve.GridFunction
            The scratch field, holding the vector.
        """
        gf = (self._a, self._b)[which]
        full = np.zeros(self.fes.ndof)
        full[self.free] = vector
        gf.vec.FV().NumPy()[:] = full
        return gf

    def per_pixel(self, cf: CoefficientFunction, order: int | None = None) -> NDArray[np.floating]:
        """The integral of a coefficient function over each pixel.

        Parameters
        ----------
        cf : ngsolve.CoefficientFunction
            The integrand.
        order : int, optional
            The integration order. Default: ``integration_order``, exact for K and M.

        Returns
        -------
        ndarray of float, shape (n,)
            ∫ cf over each pixel.
        """
        from ngsolve import Integrate

        order = self.integration_order if order is None else order
        return np.array(Integrate(cf, self.mesh, order=order, element_wise=True))

    def side_field(self, side: str, direction: Sequence[float] = (1.0, 0.0)) -> GridFunction:
        """A field on every DOF, free and fixed, equal to `direction` on a side and zero elsewhere.

        With the full matrices, q (K - λM) phi is the reaction force of a mode on that side (per unit of thickness
        and density, in the units of the forms).

        Parameters
        ----------
        side : {"left", "right", "bottom", "top"}
            The side.
        direction : sequence of 2 float, default (1.0, 0.0)
            The vector on the side.

        Returns
        -------
        ngsolve.GridFunction
            The field phi.
        """
        from ngsolve import CF, GridFunction

        gf = GridFunction(self.fes)
        gf.Set(CF(tuple(direction)), definedon=self.mesh.Boundaries(side))
        return gf

    # ------------------------------------------------------------------------------------- design and modes

    def set_design(self, rbar: ArrayLike) -> None:
        """Put the projected densities into the stiffness and mass, and assemble K and M.

        After this the model has ``K``, ``M`` (on the free DOF), ``K_full``, ``M_full`` (every DOF), and ``s``,
        ``ds``, ``m``, ``dm`` per pixel.

        Parameters
        ----------
        rbar : array_like of float, shape (n,)
            The projected densities, one per pixel, from 0 to 1.

        Raises
        ------
        ValueError
            If there is not one value per pixel.
        """
        from ngsolve import TaskManager

        rbar = np.asarray(rbar, float)
        if rbar.shape != (self.n,):
            raise ValueError(f"The design has {rbar.size} values; the grid has {self.n} pixels.")
        self.rbar = rbar
        self.s, self.ds = self.stiffness(rbar)
        self.m, self.dm = self.mass(rbar)
        self._s.vec.FV().NumPy()[:] = self.s
        self._m.vec.FV().NumPy()[:] = self.m
        with TaskManager():
            self._K.Assemble()
            self._M.Assemble()
        self.K_full, self.M_full = to_scipy(self._K.mat), to_scipy(self._M.mat)
        f = self.free_dofs
        self.K, self.M = self.K_full[f][:, f], self.M_full[f][:, f]

    def modes(self, near: float, n_modes: int = 6) -> PixelModes:
        """The modes of the current design nearest a frequency, by shift-invert ARPACK on phofo_sim's direct solver.

        Parameters
        ----------
        near : float
            The frequency to search around, in Hz.
        n_modes : int, default 6
            The number of modes.

        Returns
        -------
        PixelModes
            Eigenvalues (ascending), frequencies (Hz), vectors on the free DOF (one column per mode, q M q = 1) and
            residuals. A warning says when a residual is above `RESIDUAL_LIMIT`.

        Raises
        ------
        RuntimeError
            If no design has been set (`set_design`).
        """
        if self.rbar is None:
            raise RuntimeError("Call set_design first.")
        shift = float(mechanical_eigenvalue(near))
        lu = factorize((self.K - shift * self.M).tocsr(), "real_symmetric")  # K and M are real
        try:
            inverse = spla.LinearOperator(self.K.shape, matvec=lambda b: lu.solve(b).real, dtype=float)
            lam, Q = spla.eigsh(self.K, k=n_modes, M=self.M, sigma=shift, which="LM", OPinv=inverse)
        finally:
            lu.close()
        order = np.argsort(lam)
        lam, Q = lam[order], Q[:, order]
        Q /= np.sqrt(np.einsum("ij,ij->j", Q, self.M @ Q))
        KQ = self.K @ Q
        residuals = np.linalg.norm(KQ - (self.M @ Q) * lam, axis=0) / np.linalg.norm(KQ, axis=0)
        if np.any(residuals > RESIDUAL_LIMIT):
            warn(
                f"{int(np.sum(residuals > RESIDUAL_LIMIT))} of {n_modes} pixel-model modes have not converged "
                f"(residual up to {residuals.max():.1e}): their frequencies and derivatives cannot be trusted."
            )
        return PixelModes(lam, np.real(mechanical_frequency(lam)), Q, residuals)

    # ------------------------------------------------------------------------------------- derivatives

    def pixel_energies(
        self, a: NDArray[np.floating], b: NDArray[np.floating]
    ) -> tuple[NDArray[np.floating], NDArray[np.floating]]:
        """The stiffness and mass products of two vectors over each pixel, at unit factors.

        dK_e = ds_e k_e and dM_e = dm_e m_e then give u (dK_e - λ dM_e) w for any pair.

        Parameters
        ----------
        a, b : ndarray of float
            Two vectors on the free DOF.

        Returns
        -------
        k : ndarray of float, shape (n,)
            ∫ σ(a):ε(b) / density over each pixel.
        m : ndarray of float, shape (n,)
            ∫ a·b over each pixel.
        """
        fa = self.field(a, 0)
        fb = fa if b is a else self.field(b, 1)
        return self.per_pixel(self.energy_density(fa, fb)), self.per_pixel(fa * fb)

    def eigenvalue_sensitivity(self, lam: float, q: NDArray[np.floating]) -> NDArray[np.floating]:
        """The derivative of the eigenvalue of a mode with respect to rho_bar, per pixel.

        Parameters
        ----------
        lam : float
            The eigenvalue λ = ω² / 10¹².
        q : ndarray of float
            The mode on the free DOF, with q M q = 1.

        Returns
        -------
        ndarray of float, shape (n,)
            The derivative dλ / d rho_bar.
        """
        k, m = self.pixel_energies(q, q)
        return self.ds * k - lam * self.dm * m

    def frequency_sensitivity(self, lam: float, q: NDArray[np.floating]) -> tuple[float, NDArray[np.floating]]:
        """The frequency of a mode and its derivative with respect to rho_bar, per pixel.

        Parameters
        ----------
        lam : float
            The eigenvalue λ = ω² / 10¹².
        q : ndarray of float
            The mode on the free DOF, with q M q = 1.

        Returns
        -------
        f : float
            The frequency, in Hz.
        df : ndarray of float, shape (n,)
            The derivative df / d rho_bar, in Hz.
        """
        f = float(np.real(mechanical_frequency(lam)))
        return f, f * self.eigenvalue_sensitivity(lam, q) / (2 * lam)

    def adjoint(self, lam: float, q: NDArray[np.floating]) -> ModeAdjoint:
        """The adjoint of a mode, factorized once: ``ModeAdjoint.solve(∂F/∂q)`` and ``.term(y)``.

        Parameters
        ----------
        lam : float
            The eigenvalue λ = ω² / 10¹².
        q : ndarray of float
            The mode on the free DOF, with q M q = 1.

        Returns
        -------
        ModeAdjoint
            The adjoint, by Nelson's method.
        """
        return ModeAdjoint(self, lam, q)


class PixelModes:
    """Modes of a PixelModel, as `PixelModel.modes` gives them.

    Parameters
    ----------
    eigenvalues : ndarray of float, shape (modes,)
        The eigenvalues λ = ω² / 10¹², ascending.
    frequencies : ndarray of float, shape (modes,)
        The frequencies, in Hz.
    vectors : ndarray of float, shape (free DOF, modes)
        The modes on the free DOF, one column per mode, q M q = 1.
    residuals : ndarray of float, shape (modes,)
        ``|K q - λ M q| / |K q|`` of each mode.
    """

    def __init__(
        self,
        eigenvalues: NDArray[np.floating],
        frequencies: NDArray[np.floating],
        vectors: NDArray[np.floating],
        residuals: NDArray[np.floating],
    ) -> None:
        self.eigenvalues, self.frequencies, self.vectors, self.residuals = eigenvalues, frequencies, vectors, residuals

    def __len__(self) -> int:
        return len(self.eigenvalues)

    def overlaps(self, model: PixelModel, reference: ArrayLike) -> NDArray[np.floating]:
        """The overlap of each mode with a reference vector, to follow one mode from iteration to iteration.

        Parameters
        ----------
        model : PixelModel
            The model, whose mass matrix M is used.
        reference : array_like of float
            The reference, on the free DOF: e.g. the mode followed, at the iteration before.

        Returns
        -------
        ndarray of float, shape (modes,)
            ``|reference M q| / sqrt(reference M reference)``: 1 for the mode a design change has left unchanged.
        """
        reference = np.asarray(reference)
        return np.abs(reference @ (model.M @ self.vectors)) / np.sqrt(reference @ (model.M @ reference))


class ModeAdjoint:
    """The adjoint of one mode (λ, q), q M q = 1: y with (K - λM) y = g and y M q = 0, for any g with q·g = 0.

    Nelson's method (AIAA J. 14, 1201 (1976)): K - λM with the row and column of the largest component k of q
    removed is nonsingular for a simple mode, and indefinite as the shift-invert matrices are. Its solution with
    y_k = 0 solves the full system, because q·g = 0 makes row k hold by itself; subtracting (y M q) q then makes
    y M-orthogonal to q. One factorization per mode.

    The bordered matrix [[K - λM, Mq], [qᵀM, 0]] gives the same y, but PARDISO, as phofo_sim calls it for
    symmetric matrices (no weighted matching), factorized it badly now and then: in 30 iterations of a 5 nm
    pixel run 17 of the 90 factorizations missed the solve residual 1e-8, three of them by far (3e-5, 1e-2 and
    0.3) (VALIDATION.md, "Inverse design").

    ``multiplier`` of the last solve is ``|q·g| / |g|``: 0 for a functional homogeneous of degree 0 in q. A value
    far from 0 means the functional is not written that way, and the part of g along M q was dropped.

    A complex mode (a quasi-normal mode of a model with an absorber, whose K - λM is complex symmetric) takes the
    same steps with transposes, in complex arithmetic: q·g and y M q without a complex conjugate.

    Parameters
    ----------
    model : PixelModel
        The model, with its design set.
    lam : float or complex
        The eigenvalue λ = ω² / 10¹².
    q : ndarray of float or complex
        The mode on the free DOF, with q M q = 1 (qᵀ M q for a complex one).
    energies : callable, optional
        ``energies(y, q)``, the per-pixel stiffness and mass energies of `term`. Default: the model's
        ``pixel_energies``.
    tolerance : float, default 1e-8
        The residual of a solve above which it warns.

    Examples
    --------
    >>> adjoint = model.adjoint(lam, q)
    >>> y = adjoint.solve(dF_dq)
    >>> dF = explicit + dF_dlam * dlam - adjoint.term(y)
    """

    def __init__(
        self,
        model: PixelModel,
        lam: float | complex,
        q: NDArray[np.floating] | NDArray[np.complexfloating],
        energies: Callable[[np.ndarray, np.ndarray], tuple[np.ndarray, np.ndarray]] | None = None,
        tolerance: float = 1e-8,
    ) -> None:
        self.model, self.lam, self.q = model, lam, q
        self.complex = bool(np.iscomplexobj(q) or np.iscomplexobj(lam))
        self._energies = energies or model.pixel_energies
        self.tolerance = tolerance
        self._Mq = model.M @ q
        self._k = int(np.argmax(np.abs(q)))
        keep = np.ones(len(q), bool)
        keep[self._k] = False
        self._keep = keep
        self._reduced = (model.K - lam * model.M).tocsr()[keep][:, keep]
        with warnings.catch_warnings():  # the residual of each solve is checked instead
            warnings.simplefilter("ignore", InaccurateFactorizationWarning)
            self._lu = factorize(self._reduced, "complex_symmetric" if self.complex else "real_symmetric")
        self.multiplier = None
        self.residual = None

    def solve(self, dF_dq: ArrayLike, refinements: int = 2) -> NDArray[np.floating]:
        """The adjoint vector y with (K - λM) y = dF_dq and y M q = 0.

        Parameters
        ----------
        dF_dq : array_like of float or complex
            ∂F/∂q on the free DOF. Its part along M q is dropped (``multiplier`` says how large it was).
        refinements : int, default 2
            The most steps of iterative refinement, each one more solve with the same factorization: the reduced
            matrix is as indefinite as the matrix of a shift-invert solve near λ, and the first solve reached 1e-6
            in 3 of 90 factorizations of a pixel run.

        Returns
        -------
        ndarray of float or complex
            The adjoint vector y on the free DOF. ``residual`` is ``|A y - g| / |g|`` of the reduced system after the
            refinements; above `tolerance` a warning says so.
        """
        g = np.asarray(dF_dq, complex if self.complex else float)
        along = self.q @ g  # q·g, without a conjugate for a complex mode: its imaginary part is projected out too
        along = complex(along) if self.complex else float(along)
        self.multiplier = abs(along) / max(np.linalg.norm(g), 1e-300)
        g = g - along * self._Mq  # q·(g - (q·g) M q) = 0, since q M q = 1
        rhs = g[self._keep]
        norm = max(np.linalg.norm(rhs), 1e-300)
        part = (lambda v: v) if self.complex else np.real
        x = part(self._lu.solve(rhs))
        r = rhs - self._reduced @ x
        for _ in range(refinements):
            if np.linalg.norm(r) <= 1e-12 * norm:
                break
            x = x + part(self._lu.solve(r))
            r = rhs - self._reduced @ x
        self.residual = float(np.linalg.norm(r) / norm)
        if self.residual > self.tolerance:
            warn(
                f"An adjoint solve of the pixel model is inaccurate (residual {self.residual:.1e} after {refinements} "
                f"refinements, against {self.tolerance:.0e}): its gradient is too."
            )
        y = np.zeros(len(g), g.dtype)
        y[self._keep] = x
        return y - (y @ self._Mq) * self.q

    def term(self, y: NDArray[np.floating]) -> NDArray[np.floating]:
        """The adjoint term y (dK_e - λ dM_e) q per pixel: subtract it from the explicit part of dF/d rho_bar.

        Parameters
        ----------
        y : ndarray of float or complex
            The adjoint vector, from `solve`.

        Returns
        -------
        ndarray of float or complex, shape (n,)
            The term, per pixel.
        """
        m = self.model
        k, mass = self._energies(y, self.q)
        return m.ds * k - self.lam * m.dm * mass

    def close(self) -> None:
        """Free the factorization."""
        self._lu.close()
