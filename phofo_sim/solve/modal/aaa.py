r"""The set-valued AAA algorithm: one rational function, with its poles shared, fitted to several functions sampled at
the same points.

AAA (Nakatsukasa, Sète and Trefethen, SIAM J. Sci. Comput. 40, A1494 (2018)) writes a rational function in
barycentric form,

.. math::

    r(z) = \left. \sum_j \frac{w_j F_j}{z - z_j} \right/ \sum_j \frac{w_j}{z - z_j},

which interpolates F at the support points z_j. It adds one support point at a time, where the error is largest,
and chooses the weights w that minimize the error at the other samples (the smallest singular vector of a Loewner
matrix). The set-valued form (Lietaert, Meerbergen, Pérez and Vandereycken, IMA J. Numer. Anal. 42, 2132 (2022))
uses one set of support points and weights for every function: the poles are then common to all of them, as the
resonances of a structure are common to every field value of its response. Each function is scaled to its largest
sample first, so that each counts alike.

For one function this is the AAA of ``scipy.interpolate.AAA`` (tests/test_driven.py compares them).
"""

from __future__ import annotations

from typing import TYPE_CHECKING

import numpy as np
import scipy.linalg

if TYPE_CHECKING:
    from collections.abc import Sequence

    from numpy.typing import ArrayLike, NDArray


class RationalFit:
    """A set-valued AAA fit (`set_valued_aaa`): its support points, its weights and its error.

    Parameters
    ----------
    z : ndarray of complex, shape (n,)
        The sample points.
    values : ndarray of complex, shape (k, n)
        The k functions at the sample points, unscaled.
    support : sequence of int
        The indices among the samples of the support points z_j.
    weights : array_like of complex
        The weights w_j.
    error : float
        The largest error at the samples, relative to each function's largest sample.
    errors : list of float
        That error after each step.
    """

    def __init__(
        self,
        z: NDArray[np.complexfloating],
        values: NDArray[np.complexfloating],
        support: Sequence[int],
        weights: ArrayLike,
        error: float,
        errors: list[float],
    ) -> None:
        self.z, self.values = z, values  # the samples, and the functions (k, n) unscaled
        self.support, self.weights = np.array(support), np.asarray(weights)
        self.error, self.errors = error, errors  # final, and after each step

    @property
    def support_points(self) -> NDArray[np.complexfloating]:
        """The support points z_j: the sample points at the indices of ``support``."""
        return self.z[self.support]

    def __call__(self, points: ArrayLike, values: ArrayLike | None = None) -> NDArray[np.complexfloating]:
        """r at `points` for each function (k, len(points)), or for other `values` sampled at the same z (k', n), with
        the same weights."""
        values = self.values if values is None else np.atleast_2d(values)
        points = np.atleast_1d(np.asarray(points, dtype=complex))
        zs, w, fs = self.support_points, self.weights, values[:, self.support]
        result = np.empty((values.shape[0], len(points)), dtype=complex)
        for i, p in enumerate(points):
            difference = p - zs
            at = np.flatnonzero(difference == 0)
            if at.size:  # at a support point r interpolates
                result[:, i] = fs[:, at[0]]
                continue
            c = w / difference
            result[:, i] = fs @ c / c.sum()
        return result

    def poles(self) -> NDArray[np.complexfloating]:
        """The poles: the finite eigenvalues of the arrowhead pencil of the barycentric form.

        Returns
        -------
        ndarray of complex
            The poles, in the variable z of the samples.
        """
        zs, w = self.support_points, self.weights
        m = len(zs)
        pencil = np.zeros((m + 1, m + 1), dtype=complex)
        pencil[0, 1:] = w
        pencil[1:, 0] = 1
        pencil[1:, 1:] = np.diag(zs)
        identity = np.eye(m + 1)
        identity[0, 0] = 0
        eigenvalues = scipy.linalg.eigvals(pencil, identity)
        return eigenvalues[np.isfinite(eigenvalues)]

    def residues(self, poles: ArrayLike, values: ArrayLike | None = None) -> NDArray[np.complexfloating]:
        """The residue of each function at each pole: N(p) / D'(p) of r = N / D.

        Parameters
        ----------
        poles : array_like of complex
            The poles p.
        values : array_like of complex, shape (k', n), optional
            Other functions sampled at the same z, whose residues are taken with the same weights. Default: the
            functions fitted.

        Returns
        -------
        ndarray of complex, shape (k, len(poles))
            The residues, one row per function.
        """
        values = self.values if values is None else np.atleast_2d(values)
        zs, w, fs = self.support_points, self.weights, values[:, self.support]
        result = np.empty((values.shape[0], len(poles)), dtype=complex)
        for i, p in enumerate(np.atleast_1d(poles)):
            difference = p - zs
            numerator = fs @ (w / difference)
            derivative = -np.sum(w / difference**2)
            result[:, i] = numerator / derivative
        return result


def set_valued_aaa(
    z: ArrayLike, values: ArrayLike, tolerance: float = 1e-13, max_terms: int | None = None
) -> RationalFit:
    """Fit one rational function with shared poles to several functions sampled at the same points.

    Parameters
    ----------
    z : array_like of complex, shape (n,)
        The sample points; they must be distinct.
    values : array_like of complex, shape (k, n)
        The k functions at the n points, one row each.
    tolerance : float, default 1e-13
        Stop when the largest error at the samples, relative to each function's largest sample, is below it.
    max_terms : int, optional
        The most support points. Default: as many as leave as many samples outside them, n // 2.

    Returns
    -------
    RationalFit
        The fit: its support points, weights and error.

    Raises
    ------
    ValueError
        If `values` does not have one sample for each point of `z`, or if the points are not distinct.
    """
    z = np.asarray(z, dtype=complex).ravel()
    values = np.atleast_2d(np.asarray(values, dtype=complex))
    k, n = values.shape
    if n != len(z):
        raise ValueError(f"values has {n} samples per function, but there are {len(z)} points z.")
    if len(np.unique(z)) != n:
        raise ValueError("The sample points z must be distinct.")
    scale = np.abs(values).max(axis=1)
    scale[scale == 0] = 1
    scaled = values / scale[:, None]
    max_terms = min(max_terms or n // 2, n - 1)
    rest = np.ones(n, dtype=bool)  # the samples that are not support points
    support, errors = [], []
    approximation = np.repeat(scaled.mean(axis=1, keepdims=True), n, axis=1)
    weights = np.ones(0, dtype=complex)
    for _ in range(max_terms):
        worst = np.abs(scaled - approximation).max(axis=0)
        j = int(np.argmax(np.where(rest, worst, -1)))
        support.append(j)
        rest[j] = False
        zs, fs = z[support], scaled[:, support]
        cauchy = 1 / (z[rest][:, None] - zs[None, :])
        loewner = np.concatenate([(scaled[i, rest][:, None] - fs[i][None, :]) * cauchy for i in range(k)])
        _, _, vh = np.linalg.svd(loewner, full_matrices=loewner.shape[0] < len(support))
        weights = vh[-1].conj()
        denominator = cauchy @ weights
        approximation = scaled.copy()
        approximation[:, rest] = ((cauchy @ (weights[:, None] * fs.T)) / denominator[:, None]).T
        errors.append(float(np.abs(scaled - approximation).max()))
        if errors[-1] <= tolerance:
            break
    return RationalFit(z, values, support, weights, errors[-1] if errors else np.inf, errors)
