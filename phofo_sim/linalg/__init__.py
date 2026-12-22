"""Linear algebra, independent of the physics: direct factorization, eigensolver, and their checks.

.. For readers of the code; the site lists these itself.

    eigen.py
        Shift-invert ARPACK eigensolver; every mode carries its residual.
    direct.py
        Factorize a sparse matrix with the fastest available solver, with checks and fallbacks.
    linear.py
        One linear solve A x = b with that factorization (static problems).
    pardiso.py
        MKL PARDISO called directly (the fast path).
    accelerate.py
        Apple Accelerate's sparse solver (the fast path on Apple Silicon, where MKL does not exist).
    checks.py
        Matrix symmetry test, solve residual.
    operators.py
        NGSolve <-> scipy matrices, the shifted matrix A - σM, products on the free DOF.
"""

from __future__ import annotations

from . import accelerate, checks, direct, eigen, linear, operators, pardiso
from .direct import factorize
from .eigen import EigenResult
