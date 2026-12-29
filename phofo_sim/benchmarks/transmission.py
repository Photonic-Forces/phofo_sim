"""Benchmark: transmission between waveguide ports (driven.ports), a straight waveguide and a nanobeam cavity.

run_straight
    A straight silicon strip between two ports (nanobeam.in_line without holes, 529 x 220 nm, the Chan 2012 beam):
    all the power is transmitted, nothing reflected, with the phase βL of the port mode's β. As one quarter with
    both ports, and as one octant with one port in the two classes of the plane x = 0 (ports.mirror_two_port).
run_cavity
    The Chan 2012 cavity with mirror_holes mirror holes on each side, between two waveguides (one octant, one
    port, both classes of x = 0): the transmission across its fundamental mode. The transmission's pole, found by
    AAA from the driven frequencies, must be the eigenmode's (optics.solve of the same model), its peak and
    linewidth those of a single mode coupled to two ports (coupled-mode theory), and the response must decompose
    onto the eigenmode (modal.project, modal.aaa).
run_windows
    Ports with a window (ports.add, windows=). The straight waveguide again, its ports cut off WINDOW_MARGIN from the
    silicon: what vanished for the whole cross-section must still vanish. And two waveguides of different widths side
    by side, with four ports, two at each end: each guide transmits everything to its own port with the phase of its
    own β, and nothing to the other's.

What this tests: the port mode (a Bloch mode of the port's slab), the launch and the measurement (discrete total-
field/scattered-field and reciprocity, phofo_sim/solve/driven/ports.py), the mirror two-port, and AAA on a measured
transmission.
"""

from __future__ import annotations

from typing import TYPE_CHECKING

import numpy as np

from .. import units
from ..units import SPEED_OF_LIGHT
from . import BenchmarkReport, Comparison, references

if TYPE_CHECKING:
    from collections.abc import Sequence

    from ..model import Structure

TE_LIKE = {"y": "pec", "z": "pmc"}
STRAIGHT_FREQUENCIES = (185e12, 194e12, 205e12)
WINDOW_MARGIN = 0.5  # µm from the silicon to the walls of a port's window
GUIDES = {"a": (-0.85, 0.45), "b": (0.85, 0.60)}  # two waveguides side by side: the y of the middle, the width (µm)


def run_straight(level: str = "smoke", backend: str = "auto") -> BenchmarkReport:
    """The straight waveguide (see the module).

    Parameters
    ----------
    level : {"smoke", "full"}, default "smoke"
        The mesh preset and the tolerances: ``"smoke"``, or ``"full"``, the "medium" mesh.
    backend : str, default "auto"
        The direct solver: ``"auto"`` or one of ``linalg.direct.BACKENDS``.

    Returns
    -------
    BenchmarkReport
        What must vanish, each against 0: the lost transmission, the reflection, the phase of S21 against βL and the
        launch's leak, for the quarter with two ports and for the octant in its two classes; the results under
        "two_ports" and "mirrored".
    """
    from ..geom import nanobeam
    from ..solve import driven
    from ..solve.driven import ports

    tol = references("transmission")[level]
    preset = {"smoke": "smoke", "full": "medium"}[level]
    width = nanobeam.published("Chan2012").width
    report = BenchmarkReport("transmission straight", level)

    model = nanobeam.in_line(None, waveguide=1.5, width=width).mesh(preset, quiet=True)
    response = driven.solve(model, ports.source("port1"), STRAIGHT_FREQUENCIES, TE_LIKE, quiet=True, backend=backend)
    two = ports.measure(response)
    length = model.structure.ports[1].position - model.structure.ports[0].position
    phases = [
        np.angle(two.outgoing["port2"][i] * np.exp(-1j * m.wavevector * length))
        for i, m in enumerate(two.modes["port2"])
    ]

    octant = nanobeam.in_line(None, waveguide=1.5, width=width, mirror=True).mesh(preset, quiet=True)
    halves = ports.solve_mirrored(octant, STRAIGHT_FREQUENCIES, TE_LIKE, quiet=True, backend=backend)
    mirrored = halves.two_port
    mirror_length = 2 * octant.structure.ports[0].position
    mirror_phases = [
        np.angle(mirrored["S21"][i] * np.exp(-1j * m.wavevector * mirror_length))
        for i, m in enumerate(halves.measured["even"].modes["port1"])
    ]
    transmitted, reflected, leak = two.transmission("port2"), two.transmission("port1"), abs(two.incoming["port1"]) ** 2
    vanishing = [  # what must vanish, its largest value, the tolerance, why it vanishes
        (
            "two ports: transmission |S21|², largest |T - 1|",
            max(abs(transmitted - 1)),
            "transmission",
            "lossless guide",
        ),
        ("two ports: reflection |S11|², largest", max(reflected), "reflection", "uniform guide"),
        ("two ports: phase of S21 against βL, largest (rad)", max(np.abs(phases)), "phase", "β of the port mode"),
        ("two ports: power arriving at port1 (the launch's leak)", max(leak), "reflection", "one-way launch"),
        ("octant, two classes: largest |T - 1|", max(abs(mirrored["T"] - 1)), "transmission", "lossless guide"),
        ("octant, two classes: reflection, largest", max(mirrored["R"]), "reflection", "uniform guide"),
        (
            "octant, two classes: phase of S21 against βL (rad)",
            max(np.abs(mirror_phases)),
            "phase",
            "β of the port mode",
        ),
    ]
    report.comparisons = [
        Comparison(quantity, value, 0.0, tol[f"{kind}_abs_tol"], why) for quantity, value, kind, why in vanishing
    ]
    octant_unknowns = len(halves.responses["odd"].free_dofs)
    report.notes = {
        "effective index at 185, 194, 205 THz": ", ".join(f"{m.effective_index:.5f}" for m in two.modes["port1"]),
        "free DOF, quarter / octant": f"{len(response.free_dofs):,} / {octant_unknowns:,}",
        "port length (µm)": f"{model.structure.ports[0].length:.4f}",
        "largest solve residual": f"{response.residuals.max():.1e}",
    }
    report.results = {"two_ports": two, "mirrored": mirrored}
    return report


def side_by_side(
    thickness: float = 0.22, length: float = 1.0, air: float = 0.55, pml: float = 0.4, solver: str = "slab"
) -> Structure:
    """The two waveguides of `GUIDES` along x, side by side, each with a port of its own at both ends.

    The half z > 0. The ports are ``a_in`` and ``b_in`` at x < 0, ``a_out`` and ``b_out`` at x > 0, all with a window
    `WINDOW_MARGIN` around their waveguide.

    Parameters
    ----------
    thickness : float, default 0.22
        The thickness of the waveguides, in µm.
    length : float, default 1.0
        Half the length of the waveguides between the PMLs, in µm.
    air : float, default 0.55
        Air around the waveguides before the PML, in µm.
    pml : float, default 0.4
        The thickness of the PML, in µm.
    solver : {"slab", "2d"}, default "slab"
        How the ports' modes are found (``driven.ports.add``).

    Returns
    -------
    Structure
        The two waveguides with their ports.
    """
    from netgen.occ import Glue

    from ..geom import primitives as P
    from ..geom import surroundings as S
    from ..materials import Silicon, Vacuum
    from ..model import Structure
    from ..model import features as ft
    from ..solve.driven import ports

    half = thickness / 2
    side = max(abs(y) + width / 2 for y, width in GUIDES.values())
    around = S.air_and_pml("box", length, side, thickness, air, pml, mirrors=("z",))
    inner, everything = around.inner, around.everything
    strips = [
        P.box((-length - pml, y - width / 2, 0), (length + pml, y + width / 2, half)) for y, width in GUIDES.values()
    ]
    pieces, inside, outside = [], inner, everything - inner
    for strip in strips:
        pieces += [(strip * inner).mat("si"), (strip * (everything - inner)).mat("si_pml")]
        inside, outside = inside - strip, outside - strip
    shape = Glue([*pieces, inside.mat("air"), outside.mat("pml")])
    x_out, y_out, z_out = around.outer
    P.name_outside_faces(shape, mirrors=("z",), outer={"x": (-x_out, x_out), "y": (-y_out, y_out), "z": z_out})
    features = [
        ft.across(
            f"width of guide {name}",
            [((0.0, y - width / 2, half / 2), (0.0, y + width / 2, half / 2))],
            group="width",
            region="si",
        )
        for name, (y, width) in GUIDES.items()
    ]
    structure = Structure(
        geometry=shape,
        materials={"si": Silicon(), "si_pml": Silicon(), "air": Vacuum(), "pml": Vacuum()},
        mirrors=("z",),
        pml=S.pml_spec("box", length, around, pml, 2j, mirrors=("z",)),
        features=features,
        nominal={"optics": 194e12},
        views=[("z", 0.0)],
        name="two waveguides side by side",
    )
    windows = [
        {"y": (y - width / 2 - WINDOW_MARGIN, y + width / 2 + WINDOW_MARGIN), "z": (None, half + WINDOW_MARGIN)}
        for y, width in GUIDES.values()
    ]
    slab = ports.suggested_length(SPEED_OF_LIGHT / 194e12 * 1e6, 3.48)
    at = length - 0.05 - slab / 2
    names = [f"{name}_{end}" for end in ("in", "out") for name in GUIDES]
    return ports.add(structure, (-at, -at, at, at), slab, names, windows * 2, solver=solver)


def run_windows(
    level: str = "smoke",
    guides: Sequence[str] = ("straight", "a", "b"),
    backend: str = "auto",
    solver: str = "slab",
) -> BenchmarkReport:
    """Ports that take only a part of the cross-section (see the module).

    Parameters
    ----------
    level : {"smoke", "full"}, default "smoke"
        The mesh preset and the tolerances: ``"smoke"``, or ``"full"``, the "medium" mesh.
    guides : sequence of {"straight", "a", "b"}, default all
        What to drive: the straight waveguide alone, and the two of `GUIDES`.
    backend : str, default "auto"
        The direct solver: ``"auto"`` or one of ``linalg.direct.BACKENDS``.
    solver : {"slab", "2d"}, default "slab"
        How the ports' modes are found (``driven.ports.add``).

    Returns
    -------
    BenchmarkReport
        What must vanish, each against 0: the lost transmission, the reflection and the phase of S21 against βL of the
        straight guide and of the two guides side by side, and what crosses from one of these to the other; the
        measurements under "straight", "a" and "b".
    """
    from ..geom import nanobeam
    from ..solve import driven
    from ..solve.driven import ports

    tol = references("transmission")[level]
    preset = {"smoke": "smoke", "full": "medium"}[level]
    width, thickness = nanobeam.published("Chan2012").width, 0.22
    # what is driven: the model, the port in, the port out, the frequencies, the symmetry class
    cases = {}
    if "straight" in guides:
        window = {"y": (None, width / 2 + WINDOW_MARGIN), "z": (None, thickness / 2 + WINDOW_MARGIN)}
        size = {"waveguide": 1.5, "width": width, "thickness": thickness}
        model = nanobeam.in_line(None, **size, port_window=window, port_solver=solver)
        cases["straight"] = model.mesh(preset, quiet=True), "port1", "port2", STRAIGHT_FREQUENCIES, TE_LIKE
    beside = [name for name in GUIDES if name in guides]
    if beside:
        both = side_by_side(solver=solver).mesh(preset, quiet=True)
        for name in beside:
            cases[name] = both, f"{name}_in", f"{name}_out", STRAIGHT_FREQUENCIES[1:2], {"z": TE_LIKE["z"]}

    # β of a 2D solve is the waveguide's, and the light crosses the model with the 3D mesh's
    phase_kind = "phase_2d" if solver == "2d" else "phase"
    report = BenchmarkReport("transmission windows", level)
    for name, (model, start, end, frequencies, symmetry) in cases.items():
        response = driven.solve(model, ports.source(start), frequencies, symmetry, quiet=True, backend=backend)
        measured = report.results[name] = ports.measure(response)
        length = ports.get(model, end).position - ports.get(model, start).position
        phase = [
            np.angle(out * np.exp(-1j * mode.wavevector * length))
            for out, mode in zip(measured.outgoing[end], measured.modes[end])
        ]
        label = "straight guide" if name == "straight" else f"guide {name} of two"
        vanishing = [
            ("largest |T - 1|", abs(measured.transmission(end) - 1), "transmission", "lossless guide"),
            ("reflection, largest", measured.transmission(start), "reflection", "uniform guide"),
            ("phase of S21 against βL, largest (rad)", np.abs(phase), phase_kind, "β of the port mode"),
            (
                "power through the window, largest |P - 1|",
                abs(measured.power[end] - 1),
                "transmission",
                "lossless guide",
            ),
        ]
        if name != "straight":
            other = [measured.transmission(port) for port in measured.outgoing if port not in (start, end)]
            vanishing.append(("light in the other guide", np.max(other), "reflection", "guides far apart"))
        report.comparisons += [
            Comparison(f"{label}: {what}", float(np.max(value)), 0.0, tol[f"{kind}_abs_tol"], why)
            for what, value, kind, why in vanishing
        ]
        mode = measured.modes[start][len(frequencies) // 2]
        report.notes[f"{label}: effective index, share at the walls"] = (
            f"{mode.effective_index:.5f}, {mode.wall_share:.1e}"
        )
    return report


def run_cavity(
    level: str = "smoke", mirror_holes: int = 1, samples: int = 13, backend: str = "auto"
) -> BenchmarkReport:
    """The Chan 2012 cavity between two waveguides (see the module).

    The fundamental mode: of four eigenmodes of the PEC class of x = 0 (E_y odd about it) with Q at least 1e3, the
    one of highest Q among those with at least half their energy among the holes, not in the waveguides
    (``box_share``: ``nanobeam.in_line`` has no selectors). The octant is solved in both classes of x = 0 at
    `samples` frequencies within 3 linewidths of that mode. AAA is fitted to the measured port amplitudes in λ; near
    its pole the transmission is S21 ≈ Γ_e / (Γ/2 - i (f - f0)), a mode coupled to each port at the rate Γ_e (Hz,
    from the residue) and losing energy at the rate Γ = f0 / Q in all: coupled-mode theory gives the peak
    (2 Γ_e / Γ)² and the full width at half maximum Γ.

    Parameters
    ----------
    level : {"smoke", "full"}, default "smoke"
        The mesh preset and the tolerances: ``"smoke"``, or ``"full"``, the "medium" mesh.
    mirror_holes : int, default 1
        The number of mirror holes on each side of the cavity.
    samples : int, default 13
        The number of driven frequencies.
    backend : str, default "auto"
        The direct solver of the driven solves: ``"auto"`` or one of ``linalg.direct.BACKENDS``.

    Returns
    -------
    BenchmarkReport
        The pole of the transmission against the eigenmode, its peak and width against coupled-mode theory, and the
        decomposition onto the eigenmode; the results under "two_port", "measured", "frequencies" and "fit".

    Raises
    ------
    RuntimeError
        If no eigenmode has half its energy among the holes, with the table of the modes found.
    """
    from ..geom import nanobeam
    from ..physics import optics
    from ..solve import modal
    from ..solve.driven import ports
    from ..solve.eigen.modes import box_share
    from ..solve.modal import set_valued_aaa

    tol = references("transmission")[level]
    preset = {"smoke": "smoke", "full": "medium"}[level]
    chan = nanobeam.published("Chan2012")
    design = chan.replace(total_holes=chan.tapering_holes + mirror_holes)
    model = nanobeam.in_line(design, waveguide=1.5, mirror=True).mesh(preset, quiet=True)
    odd = {"x": "pec", **TE_LIKE}  # the class of the plane x = 0 that holds the fundamental mode
    found = optics.solve(model, near=model.structure.nominal["optics"], n_modes=4, symmetry=odd, q_min=1e3, quiet=True)
    holes = design.holes()
    holes_end = float(holes.x[-1] + holes.period[-1] / 2)  # in_line has no selectors: the share among the holes
    shares = [box_share(model, mode, high=(holes_end, None, None)) for mode in found]
    confined = [i for i, share in enumerate(shares) if share >= 0.5]
    if not confined:
        raise RuntimeError(
            f"No optical mode with half its energy among the holes (x < {holes_end:.3f} µm; shares "
            + ", ".join(f"{s:.2f}" for s in shares)
            + "):\n"
            + found.table()
        )
    best = max(confined, key=lambda i: found[i].Q)
    cavity = found[best : best + 1]
    f0, q0 = cavity[0].frequency.real, cavity[0].Q
    linewidth = f0 / q0
    frequencies = f0 + linewidth * np.linspace(-3, 3, samples)

    two, measured, responses = ports.solve_mirrored(model, frequencies, TE_LIKE, quiet=True, backend=backend)

    # AAA of the measured amplitudes, in λ
    eigenvalues = responses["odd"].eigenvalues
    fit = set_valued_aaa(eigenvalues, np.vstack([measured["odd"].outgoing["port1"], two["S21"]]))
    poles = fit.poles()
    cavity_eigenvalue = complex(units.optical_eigenvalue(cavity[0].frequency))
    pole = poles[int(np.argmin(np.abs(poles - cavity_eigenvalue)))]
    pole_frequency = complex(units.optical_frequency(pole))
    residue = fit.residues([pole])[1, 0]  # S21's, in λ
    coupling = abs(residue) / abs(2 * pole / pole_frequency)  # Γ_e in Hz: dλ/df = 2λ / f
    pole_q = float(units.quality_factor(pole_frequency))
    gamma = pole_frequency.real / pole_q
    peak_cmt = (2 * coupling / gamma) ** 2

    fine = f0 + linewidth * np.linspace(-3, 3, 6001)
    transmission = np.abs(fit(units.optical_eigenvalue(fine))[1]) ** 2
    half = fine[transmission >= transmission.max() / 2]
    fwhm = half.max() - half.min()

    projection = modal.project(responses["odd"], cavity)
    resonances = modal.aaa(responses["odd"])
    match = resonances.compare(cavity)[0]
    nearest = int(np.argmin(np.abs(frequencies.real - f0)))
    peak, identity_error = float(transmission.max()), projection.identity_error

    report = BenchmarkReport("transmission cavity", level)
    compared = [  # what, ours, the reference, the tolerance, where the reference comes from
        ("AAA pole of the transmission: frequency (Hz)", pole_frequency.real, f0, "pole_rel_tol", "eigensolve"),
        ("AAA pole of the transmission: Q", pole_q, q0, "pole_q_rel_tol", "eigensolve"),
        ("peak transmission, from the fit", peak, peak_cmt, "cmt_rel_tol", "CMT: (2 Γ_e / Γ)²"),
        ("full width at half maximum (Hz)", float(fwhm), linewidth, "cmt_rel_tol", "eigensolve: f0 / Q"),
        (
            "coefficients on the cavity mode against x_nᵀ b / (λ_n - λ)",
            identity_error,
            0.0,
            "projection_abs_tol",
            "identity",
        ),
        ("AAA of the field: pole against the eigenvalue", match.eigenvalue_error, 0.0, "aaa_abs_tol", "eigensolve"),
        ("AAA of the field: mode shape, 1 - |x̃ᵀ M x|", abs(match.shape_error), 0.0, "aaa_abs_tol", "eigensolve"),
    ]
    report.comparisons = [Comparison(what, ours, ref, tol[key], source) for what, ours, ref, key, source in compared]
    q_coupling = pole_frequency.real / coupling
    report.notes = {
        "mirror holes on each side": mirror_holes,
        "eigenmode": f"{f0 / 1e12:.6f} THz, Q {q0:.5g}, among the holes {shares[best]:.3f}",
        "peak T, R at the sample nearest f0": f"{two['T'][nearest]:.5f}, {two['R'][nearest]:.2e}",
        "Q_e per port (f0 / Γ_e), Q_rad": f"{q_coupling:.4g}, {1 / max(1 / pole_q - 2 / q_coupling, 1e-30):.3g}",
        "energy not in the cavity mode at f0": f"{projection.remainder[nearest]:.1e}",
        "free DOF": f"{len(responses['odd'].free_dofs):,}",
        "AAA support points, error": f"{len(fit.support)}, {fit.error:.1e}",
    }
    report.results = {"two_port": two, "measured": measured, "frequencies": frequencies, "fit": fit}
    return report
