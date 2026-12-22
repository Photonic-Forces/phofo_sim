"""The exact side of the Mie sphere benchmark (phofo_sim.benchmarks.mie_sphere): the resonance conditions of the
sphere and of the coated sphere, their root searches and the exact shifts. SciPy only, no mesh; the solves against
them are in test_benchmarks.py (marked slow) and tests/manual/test_mie_sphere.py.

  - the layered condition against the sphere's: a shell of the core's ε, and a shell of vacuum
  - the exact derivatives: moving both faces of the coated sphere is a dilation, which shifts k by -1
  - a search that reaches no root says so, and the scans leave it out
  - an angular number that the complex-coupling runs do not take is refused before anything is meshed
"""

import numpy as np
import pytest
from scipy.special import spherical_jn, spherical_yn

from phofo_sim.benchmarks import mie_sphere
from phofo_sim.materials import Silicon

EPS = Silicon().permittivity
CASES = [(3, "TE"), (3, "TM"), (5, "TE"), (5, "TM"), (7, "TM")]
# Near the lowest resonance of the coated sphere (core 0.35 µm, shell ε = 2.1 to 0.5 µm), so that no test scans for it
COATED_GUESS = {(3, "TE"): 4.53 - 0.016j, (5, "TM"): 7.32 - 0.003j}


def relative_difference(a, b):
    return abs(a - b) / abs(b)


def test_the_exact_root_satisfies_the_resonance_condition_of_a_sphere():
    """The condition as textbooks give it, written out here, vanishes at the root the benchmark compares with, for
    each angular number and polarization the benchmark takes."""
    n, R = np.sqrt(EPS), mie_sphere.SPHERE_RADIUS
    for L, polarization in CASES:
        k = mie_sphere.lowest_resonance(EPS, L, polarization)
        x = k * R
        j, dj = spherical_jn(L, n * x), spherical_jn(L, n * x, derivative=True)
        h = spherical_jn(L, x) + 1j * spherical_yn(L, x)
        dh = spherical_jn(L, x, derivative=True) + 1j * spherical_yn(L, x, derivative=True)
        outside, inside = (1.0 if polarization == "TE" else EPS) * j * (h + x * dh), (j + n * x * dj) * h
        assert abs(outside - inside) < 1e-11 * (abs(outside) + abs(inside)), (L, polarization)
        assert 2 < k.real < 8 and -0.05 < k.imag < 0


def test_the_lowest_resonances_of_the_benchmark_are_where_they_were():
    """TE_5 of the silicon sphere and TM_5 of the coated one (Silicon() at 1550 nm, 295 K), found by their scans."""
    assert (
        relative_difference(mie_sphere.lowest_resonance(EPS, 5, "TE"), 4.654003634211082 - 0.0004984405729803295j)
        < 1e-9
    )
    assert relative_difference(mie_sphere.coated_resonance(5, "TM"), 7.315265948345604 - 0.002912430351332311j) < 1e-9


def test_a_shell_of_the_core_permittivity_or_of_vacuum_gives_the_root_of_a_sphere():
    """The coated sphere with ε of the shell equal to the core's is the sphere, wherever the face between them is;
    with ε = 1 in the shell the core is a sphere of radius a in vacuum: the sphere's k scaled by R / a."""
    a = mie_sphere.CORE_RADIUS
    for L, polarization in CASES:
        k = mie_sphere.lowest_resonance(EPS, L, polarization)
        for core_radius in (0.2, 0.35, 0.45):
            coated = mie_sphere.coated_wavenumber(EPS, EPS, L, polarization, k, core_radius=core_radius)
            assert relative_difference(coated, k) < 1e-12, (L, polarization, core_radius)
        scaled = k * mie_sphere.SPHERE_RADIUS / a
        coated = mie_sphere.coated_wavenumber(EPS, 1.0, L, polarization, scaled, core_radius=a)
        assert relative_difference(coated, scaled) < 1e-12, (L, polarization)


def test_moving_both_faces_of_the_coated_sphere_shifts_k_as_a_dilation():
    """k depends on the radii through k a and k b only, so a dk/da + b dk/db + k = 0 (central differences)."""
    shell, a, b = mie_sphere.SHELL_PERMITTIVITY, mie_sphere.CORE_RADIUS, mie_sphere.SPHERE_RADIUS
    for (angular_number, polarization), guess in COATED_GUESS.items():
        k = mie_sphere.coated_wavenumber(EPS, shell, angular_number, polarization, guess)

        def root(core_radius=a, radius=b):
            return mie_sphere.coated_wavenumber(EPS, shell, angular_number, polarization, k, core_radius, radius)

        step = 1e-6
        by_core = (root(core_radius=a * (1 + step)) - root(core_radius=a * (1 - step))) / (2 * step)  # a dk/da
        by_shell = (root(radius=b * (1 + step)) - root(radius=b * (1 - step))) / (2 * step)  # b dk/db
        assert abs(by_core + by_shell + k) < 1e-8 * abs(k)
        assert abs(by_shell) > 1e-3 * abs(k)  # each face does shift it


def test_the_exact_shifts_of_the_coated_sphere_add_up_to_the_dilation():
    """`coated_shifts`: the outer face and the interface together shift ω̃ by -1; each layer's photoelastic shift
    has a loss part of its own."""
    shifts = mie_sphere.coated_shifts(5, "TM")
    assert abs(shifts["outer"] + shifts["interface"] + 1) < 1e-8
    assert (
        shifts["pe_core"].real < 0 < shifts["pe_shell"].real
    )  # Δε = -ε² (p11 + 2 p12) > 0 in silicon, < 0 in the shell
    assert all(abs(shifts[key].imag) > 1e-4 for key in ("outer", "interface", "pe_shell", "pe_core"))


def test_a_search_that_reaches_no_root_raises_and_the_scans_leave_it_out():
    """From these starts the search stays where it began, which is no root (the second is where solving for the
    shell's amplitudes met a singular matrix: they are written out instead); where the Bessel functions overflow the
    condition is not a number: no root, and no warning or other error. L = 1, TE has no sharp resonance in the range,
    only starts that do not move: an error, not a start. L = 5, TE has such starts above its resonance, and the scan
    still finds the resonance."""
    with pytest.raises(mie_sphere.RootNotFound, match="no root"):
        mie_sphere.exact_wavenumber(EPS, 1, "TE", 2.45 - 0.01j)
    with pytest.raises(mie_sphere.RootNotFound, match="no root"):
        mie_sphere.coated_wavenumber(EPS, mie_sphere.SHELL_PERMITTIVITY, 4, "TE", 6.4 - 0.01j)
    with pytest.raises(mie_sphere.RootNotFound):
        mie_sphere.coated_wavenumber(EPS, mie_sphere.SHELL_PERMITTIVITY, 5, "TM", 5.0 - 2000j)
    with pytest.raises(RuntimeError, match="2 < Re k < 8"):
        mie_sphere.lowest_resonance(EPS, 1, "TE")
    with pytest.raises(mie_sphere.RootNotFound):
        mie_sphere.exact_wavenumber(EPS, 5, "TE", 5.3 - 0.01j)
    assert abs(mie_sphere.lowest_resonance(EPS, 5, "TE") - 4.654) < 1e-3


def test_only_an_odd_angular_number_is_taken_and_an_even_one_is_refused_before_anything_is_meshed(monkeypatch):
    """(L + 1) // 2 of the 2L + 1 modes are in the octant class: 2, 3 and 4 for L = 3, 5 and 7, which the solves
    found. The runs and their models refuse an even L with a ValueError at once, not after the mesh and the solve."""
    assert [mie_sphere.modes_in_class(L) for L in (3, 5, 7)] == [2, 3, 4]
    for unsupported in (0, 2, 4):
        with pytest.raises(ValueError, match="odd angular number"):
            mie_sphere.modes_in_class(unsupported)

    def meshed(*arguments, **keywords):
        raise AssertionError("the structure was built")

    monkeypatch.setattr(mie_sphere, "octant_structure", meshed)
    for function in (
        mie_sphere.run_g0_complex,
        mie_sphere.run_g0_coated,
        mie_sphere.octant_model,
        mie_sphere.coated_octant_model,
    ):
        with pytest.raises(ValueError, match="odd angular number"):
            function("smoke", angular_number=4, polarization="TE")
