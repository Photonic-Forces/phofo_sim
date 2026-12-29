"""Benchmarks: cases with known answers that any change to the code can be checked against.

Each benchmark module has a ``run(level="smoke")`` function that returns a `BenchmarkReport`:

>>> from phofo_sim.benchmarks import mie_sphere
>>> report = mie_sphere.run()
>>> print(report.table())
>>> report.passed
True

Levels: "smoke" (coarse, seconds to a minute, part of the test suite) and "full" (finer, tighter tolerances).
Reference values and tolerances are in references.toml; where each value was read, and what is reconstructed, in
BENCHMARK_DATA.md beside it.

.. For readers of the code; the site lists these itself.

    The cases:

    mie_sphere
        Optics: resonances of a silicon sphere in air, against the exact Mie solution; ``run_dipole``, the power of a
        current element in free space; ``run_driven``, the sphere's driven response decomposed by AAA and onto its
        eigenmodes; ``run_mode_volume``, the complex mode volume against the exact one; ``run_perturber``, a small
        bead beside or in the sphere against eq 4 of Wu, Gurioli & Lalanne 2021.
    plasmon_modes
        Optics with ε(ω) (``dispersive=True``): the plasmonic crystal of Lalanne et al. 2019 (``run_crystal``), the gold
        rod of Sauvan et al. 2013, its mode (``run_rod``) and a dipole's power beside it over the wavelength
        (``run_rod_spectrum``), the surface plasmon of a flat face, exactly (``run_surface``).
    transmission
        Optics through ports: a straight waveguide (``run_straight``), and the Chan 2012 cavity between two waveguides
        against its eigenmode and coupled-mode theory (``run_cavity``).
    elastic_box
        Mechanics: modes of a silicon box with symmetric or antisymmetric faces, against the exact standing waves.
    bulk_waves
        Piezoelectricity: the stiffened bulk waves of LiNbO3, GaAs and AlN in a periodic cell, against the Christoffel
        equation with c + γγ/(ε0 n·ε n).
    surface_waves
        Piezoelectricity: surface waves on GaAs, LiNbO3 and quartz, free and metallized, in a Bloch cell against the
        half-space by partial waves (``half_space_speed``), and against the published speeds.
    plate_waves
        Piezoelectricity: the lowest guided waves (Lamb and SH) of GaAs and X-cut LiNbO3 plates, free and metallized,
        in a Bloch cell against the exact plate (``plate_speeds``); the exact plate against published LiNbO3 plates
        (Z-cut ``ostrovskii``, Y-Z ``joshi_jin``, Y-X ``kuznetsova``).
    piezo_statics
        Piezoelectricity, static: a PZT-4 strip in pure bending (exact), a PVDF bimorph (beam theory, MathWorks), a
        shear-actuated sandwich beam (Mahmud 2021).
    pzt_cube
        Piezoelectricity: a 20 mm PZT-4 cube, its breathing modes shorted and open, against Boucher's measurement and
        Abaqus.
    pzt_disks
        Piezoelectricity: the series resonances of electroded PZT-5H disks against d/t, against Kunkel et al.
    arrangoiz_arriola2018, stockill2022, weaver2024, bochmann2013, chiappina2023, mirhosseini2020, jiang2019,
    jiang2020, shao2019, sarabalis2020, hbar (Han 2016, Chu 2017)
        Piezo-optomechanical devices against the published designs: unit-cell gaps, mode frequencies, C, k², g to
        a qubit or resonator, Δn and g0 (VALIDATION.md, "Piezoelectric devices").
    pla2018, conti2024, youssefi2025, nist_drums
        Cooldown stress (``mechanics.Cooldown``): an Al wire on Si at 20 mK (strain under it, against Pla et al.'s
        model), Al contacts on oxidized Si at 3 K (σ_v at the donors, against Conti et al.'s model and measurement),
        Al drums over Si trenches at 10 mK (tension and frequency, exact and measured), the NIST group's Al drums on
        sapphire (the tension each keeps, Peterson 2019's higher modes).
    stressed_beam
        Mechanics: the exact frequencies and dilution of a doubly clamped beam under tension (no run: the reference of
        the prestress and film tests and validation scripts).
    chan2012
        Both: the band gaps of the Chan et al. 2012 nanobeam mirror cell, against the paper (``run_unit_cell``).
    safavi_naeini2014
        Both: the photonic pseudo-gap and phononic gap of the Safavi-Naeini et al. 2014 snowflake crystal, against the
        paper (``run_unit_cell``).
    pennec2011
        Both: the full phononic gap and the "oe" photonic gap's lower edge of the corrugated nanobeam cell (Martínez's
        group), against Pennec et al. 2011 and Oudich et al. 2014 (``run_unit_cell``).
    balram2014
        g0 of a GaAs microdisk: moving boundary and photoelastic of the same sign (``run_disk``).
    primo2020
        The complex g0 (dissipative coupling): the materials, structures and mode choices of Primo et al. 2020's ring
        beside an absorber and split beam (no run: the sweeps are validation/qnm_g0/run_split_beam.py and run_ring_absorber.py).
    leijssen2017
        Both: the group's sliced nanobeam of Leijssen et al. 2017 on its pads, its optical mode, g0, m_eff and x_zpf
        against the paper's simulation (geometry from the group's earlier models).
    lagala2022
        Mechanics: sliced nanobeams on notches of 0 to 10 µm, the differential and common modes against the measured
        (La Gala et al. 2022; geometry from the group's layout).

    Photothermal forces:

    heated_bar
        Heat: the static and driven temperature of a bar and its thermal modes, against the exact 1D solution.
    thermoelastic_damping
        Heat and mechanics: Q⁻¹ of a clamped beam against Lifshitz & Roukes.
    primo2021
        The photothermal force on a GaAs disk's breathing mode, total, volume and surface, against Primo et al. 2021
        (a wedge of 180°/m).
    jansen2026
        The asymmetric-tether zipper: thermal mode times, Ωτ_eff and δΓ per photon against Jansen et al. 2026, and per
        thermal mode against the group's earlier table.
    ortiz2024
        Static heating of a Si optomechanical crystal in air: deformation and thermo-optic slopes, g0 (on a
        simulation computer).
    burek2016
        The angle-etched diamond cavity of Burek et al. 2016: its optical, flapping and swelling modes, g0 and
        x_zpf against the paper; its static heating beside Ortiz et al. 2024's (notes).
    carmon2004
        Thermo-optic bistability: the equilibria of a driven cavity, their stability, the bistable window and a laser
        scan's thermal triangle, against Carmon et al. 2004 (a lumped model).
    hauer2019
        A cold Si claw heated from 4.2 K, k and C_p growing as T³: the steady temperature (Newton along the curve,
        against Kirchhoff's transform) and the rise time, against Hauer et al. 2019
        (``run``); ``run_transient``, the same claw stepped in time along its curves.

    Heat in time and nanoparticles:

    heat_in_time
        The reduced model and the inverse Laplace transform against exact solutions: the bar switched on and under a
        rectangle (``run_bar``), a constant flux and a Gaussian pulse through the face of a half-space
        (``run_slab``), a Gaussian pulse on a Gaussian spot (``run_spot``); ``run_stepped``, the same
        by ``thermal.transient``, and the insulated bar's heat.
    radiating_plate
        Radiating faces: a plate held at its edges against its exact slowest mode, heated against the T⁴
        balance, and switched on (``run_radiating``).
    kanellopulos2025
        SiN strings 10-100 µm long meshed in prisms, radiating: τ₁ against the exact mode; Kanellopulos et al.
        2025's Eq. 3 as context.
    heat_interfaces
        Interface conductances: a sphere heated in a medium, in perfect contact and through G, and a nanosphere
        cooling through G by three routes (``run_spheres``); metal on glass under a modulated spot,
        against Feldman's recursion (``run_stack``).
    mie_absorption
        Optics in a plane wave: σ_abs and σ_ext of a silicon and a gold sphere against the Mie series;
        ``run_substrate``, the same through a layered background, and Barella 2021's gold sphere on glass and
        sapphire.
    baffou2011
        A gold sphere in water from the plane wave to its temperature: σ_abs against Mie, the optical heat
        source's steady rise against the monopole, the particle after a 1.7 ps pulse and Γ (Baffou & Rigneault 2011,
        Eq. 48) against the exact solution; Baffou's Figs. 2, 6, 7e and Hu & Hartland 2002 as context
        (``paper_context``, which needs no solve).
    ekici2008
        A gold rod in water against the sphere of its volume after a pulse, through G: the sphere against the
        exact solution, the rod by two routes; the rod against the sphere as context (Ekici et al. 2008, Fig. 10).
    zograf2017
        A silicon sphere on glass heated by light on and off its Mie resonances: the chain over an air
        substrate against Mie and the monopole; Zograf et al. 2017's Fig. 6b (MD, MQ, gold) as context.
    setoura2013
        A gold sphere on glass, CaF₂ and sapphire in air, glycerol and water, steady: the half-embedded isothermal
        sphere against Eq. 1 with the mean k, exactly; k_eff of the sphere sunk 0.3 nm against Setoura's Table 1.
    fiedler2025
        A laser-heated silicon sphere on a 15 nm Si₃N₄ membrane in vacuum against the area of its contact: the
        membrane against the radial law; Fiedler et al. 2025's rises as context.
    rouxel2020
        Gold nanodisks on sapphire cooling after one pulse through G: the disk on a perfect sink against
        the exact series, the reduced model against the inverse Laplace transform; Rouxel et al. 2020's Fig. 4c and
        4d.
    panais2023
        A gold nanodisk on a 40 nm silica membrane under an 80 MHz pulse train: the disk on a sink against
        the exact transfer, two routes; Panais et al. 2023's Fig. 3 (h̃(f), the halvings, ΔT' under the train).
    panais2024
        The same disk on 15 and 50 nm silicon nitride: the bare membrane against their Eq. 1 over the
        disk's footprint, two routes; Panais et al. 2024's Fig. 3 (one pulse, ΔT' under the train, Q_max).
    park2012
        A gold rod 11 x 44 nm on quartz in air after a pulse: the isothermal rod on a sink against
        the exact exponential, two routes on quartz; Park et al. 2012's τ in air and the G_s that gives it.
    duh2020
        A silicon nanoblock 290 x 290 x 150 nm on quartz in oil cooling from 1500 K: the stepper from a warm start
        against the reduced model's impulse response; Duh et al. 2020's Fig. 4b as context.
    duh2020_steady
        Silicon blocks 100-190 nm on quartz in air under CW light: their absorption as they heat crossed with
        their heating, the crossing against direct solves, and the block switched on; Duh's Fig. 3e-g as context.

    Shared by these, with no case of their own:

    spheres
        A sphere in a medium: its exact temperature through an interface conductance, steady and after a pulse, its
        mesh, and the monopole check.
    nanoparticle
        A particle after a flash: the flash, its normalised cooling, the reduced model against the inverse Laplace
        transform, a figure's table, and the quarter-model's mesh.
    shared
        The mean of a field over a region; for the piezoelectric benchmarks, the wave cells' Bloch solve, the scan
        for the exact speeds, K² from two speeds, the faces of an octant.
"""

from __future__ import annotations

import tomllib
from dataclasses import dataclass, field
from pathlib import Path
from typing import TYPE_CHECKING

if TYPE_CHECKING:
    from typing import Any


def references(case: str) -> dict[str, Any]:
    """The entry of references.toml for one benchmark case.

    Parameters
    ----------
    case : str
        The name of the entry, e.g. ``"mie_sphere"``.

    Returns
    -------
    dict
        The reference values of the case, with its tolerances under the name of each level.
    """
    with open(Path(__file__).with_name("references.toml"), "rb") as file:
        return tomllib.load(file)[case]


@dataclass
class Comparison:
    """One compared quantity: our value, the reference, and whether they agree within the tolerance.

    A reference of 0 (an error that must vanish) is compared by the absolute difference instead.

    Parameters
    ----------
    quantity : str
        What is compared, with its unit, e.g. ``"optical frequency (Hz)"``.
    ours : float
        The value computed here.
    reference : float
        The value it is compared with.
    tolerance : float
        The largest error that passes: relative; absolute for a reference of 0.
    source : str, default ""
        Where the reference comes from, e.g. ``"exact"`` or a figure of a paper.
    by_construction : bool, default False
        True for a comparison that cannot fail on the physics: a quantity that was selected or fitted to agree
        with the reference, or the same formula evaluated twice (a regression pin). It is kept as a record, the
        table says so, and `BenchmarkReport.checked` leaves it out.
    """

    quantity: str
    ours: float
    reference: float
    tolerance: float  # relative; absolute for a reference of 0
    source: str = ""
    by_construction: bool = False

    @property
    def relative_error(self) -> float:
        """The error ``|ours - reference| / |reference|``; for a reference of 0, ``|ours|``."""
        if self.reference == 0:
            return abs(self.ours)
        return abs(self.ours - self.reference) / abs(self.reference)

    @property
    def passed(self) -> bool:
        """Whether the error is within the tolerance."""
        return self.relative_error <= self.tolerance


@dataclass
class BenchmarkReport:
    """The result of one benchmark run: comparisons, notes and the computed result objects.

    Parameters
    ----------
    case : str
        The name of the case, e.g. ``"chan2012_unit_cell"``.
    level : str
        The level it was run at, ``"smoke"`` or ``"full"``.
    comparisons : list of Comparison, optional
        The compared quantities. Default: an empty list.
    notes : dict, optional
        What is reported beside them (mesh size, timing, ...), by name. Default: an empty dict.
    results : dict, optional
        The computed result objects, for plots, e.g. ``{"optics": Bands, "mechanics": Bands}``. Default: an empty
        dict.
    """

    case: str
    level: str
    comparisons: list[Comparison] = field(default_factory=list)
    notes: dict[str, Any] = field(default_factory=dict)
    results: dict = field(default_factory=dict)

    @property
    def passed(self) -> bool:
        """Whether every comparison passed: False for a report without comparisons, which checked nothing."""
        return bool(self.comparisons) and all(c.passed for c in self.comparisons)

    @property
    def checked(self) -> list[Comparison]:
        """The comparisons that test something: all but those that agree by construction."""
        return [c for c in self.comparisons if not c.by_construction]

    def table(self) -> str:
        """The comparisons and the notes as text.

        Returns
        -------
        str
            A header with the case, the level and PASSED or FAILED; one line per comparison with our value, the
            reference, the relative error, the tolerance and whether it passed (``yes (by construction)`` for a
            comparison that cannot fail on the physics); and one line per note.
        """
        header = f"{self.case} ({self.level}): {'PASSED' if self.passed else 'FAILED'}"
        lines = [header, f"{'quantity':<44} {'ours':>16} {'reference':>16} {'rel. error':>10} {'tolerance':>9}  pass"]
        for c in self.comparisons:
            passed = "NO" if not c.passed else "yes (by construction)" if c.by_construction else "yes"
            lines.append(
                f"{c.quantity:<44} {c.ours:>16.9g} {c.reference:>16.9g} {c.relative_error:>10.1e} "
                f"{c.tolerance:>9.0e}  {passed}"
            )
        for key, value in self.notes.items():
            lines.append(f"  {key}: {value}")
        return "\n".join(lines)
