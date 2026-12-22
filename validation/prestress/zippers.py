"""The silicon nitride zippers of Chan 2009 and Eichenfield 2009, shared by the scripts of this folder.

Two beams with rectangular holes, a gap between them, joined at each end by a clamping pad; the stress of the
nitride film released on them (mechanics.release). One octant is modelled: mirror planes x = 0, z = 0, and y = 0
through the middle of the gap.

The two papers come from one group and one model: Eichenfield 2009 identifies its resonances by "comparison to FEM
mechanical simulations [Chan et al. 2008]", which is Chan 2009. Where a paper does not give a number this module
has to choose, the choice is in the Design (VALIDATION.md, "Chan 2009 zipper").

.. For readers of the code; the site lists these itself.

    zipper(CHAN2009)
        The nitride only, as a Model: the MHz modes (run_chan2009_zipper.py).
    with_light(CHAN2009)
        The same with air and an optical PML around the centre, as a Structure: the optical mode, and its coupling
        to the MHz modes (run_chan2009_coupling.py).
    table_1(model, released)
        The modes by the labels of Chan 2009's Table 1 (h1d, v2c, ...).
"""

from typing import NamedTuple

import numpy as np

import phofo_sim as ps
from phofo_sim import mechanics
from phofo_sim.geom import primitives as P
from phofo_sim.materials import Isotropic, Vacuum

C = 299_792_458.0  # m/s


class Design(NamedTuple):
    """A zipper; lengths in µm, the material in SI units.

    Parameters
    ----------
    name : str
        The name, e.g. "Chan 2009".
    period : float
        The mirror period a_m, in µm.
    width : float
        The width w of each beam, in µm.
    thickness : float
        The thickness t, in µm.
    hole_x : float
        The size of a hole along the beam, in µm.
    hole_y : float
        The size of a hole across the beam, in µm.
    gap : float
        The gap s between the beams, in µm.
    holes : int
        The number of holes per beam.
    graded : int
        The number of central holes whose period is graded.
    centre_period : float
        The period at the centre, as a fraction of `period`.
    modulus : float
        Young's modulus, in Pa.
    density : float
        In kg/m³.
    film : float
        The film stress before release, in Pa.
    nu : float
        Poisson's ratio.
    beam_length : float or None
        The beam length l, between the pads, in µm; None: the beam ends half a period after its last hole.
    pad_length : float
        The length of each pad, in µm; 0: no pad, each beam clamped on its own end face.
    pad_width : float
        The width of a pad across both beams, in µm.
    optical_guess : float
        Where to look for the bonded optical mode, in Hz.
    """

    name: str
    period: float  # a_m, the mirror period
    width: float  # w
    thickness: float  # t
    hole_x: float  # along the beam
    hole_y: float  # across it
    gap: float  # s
    holes: int  # per beam
    graded: int  # the central holes whose period is graded
    centre_period: float  # the period at the centre / period
    modulus: float  # Pa
    density: float  # kg/m³
    film: float  # Pa, the film stress before release
    nu: float
    beam_length: float  # l, between the pads; None: the beam ends half a period after its last hole
    pad_length: float  # 0: no pad, each beam clamped on its own end face
    pad_width: float  # across both beams
    optical_guess: float  # Hz, where to look for the bonded optical mode


# Chan et al., Opt. Express 17, 3802 (2009). Not in the paper: ν, the pads (read off Fig. 9), what l spans, how the
# period is graded.
CHAN2009 = Design(
    name="Chan 2009",
    period=0.6,
    width=0.7,
    thickness=0.4,
    hole_x=0.267,
    hole_y=0.4,
    gap=0.1,
    holes=55,
    graded=15,
    centre_period=0.9,
    modulus=290e9,
    density=3100.0,
    film=1e9,
    nu=0.23,
    beam_length=36.0,
    pad_length=2.0,
    pad_width=3.0,
    optical_guess=C * 0.3927 / 0.6e-6,  # a_m / λ_c = 0.3927 (Sec. 2)
)

# Eichenfield et al., Nature 459, 550 (2009): the device of its SEM (SI): l 36 µm, w 650, s 120, t 400 nm, holes
# 330 × 330 nm, 55 per beam, a = 640 nm, "∼0.75 GPa of internal tensile stress". The lattice is "varied
# harmonically from the center to the ends", without a formula: Chan 2009's grade is used. Y, ρ and the pads as for
# Chan 2009, whose model this is.
EICHENFIELD2009 = CHAN2009._replace(
    name="Eichenfield 2009",
    period=0.64,
    width=0.65,
    hole_x=0.33,
    hole_y=0.33,
    gap=0.12,
    film=0.75e9,
    optical_guess=C / 1.543e-6,  # the measured λ ≈ 1543 nm
)

BONDING = {"x": "pec", "y": "pec", "z": "pmc"}  # E_y even across the gap: most light in the gap
OUT_OF_PLANE_WINDOW, IN_PLANE_WINDOW = (1e6, 60e6), (1e6, 230e6)  # Hz: v1 to v3 and t1; h1 to h9 and c1


def periods(design):
    """The period of each hole at x >= 0, the centre hole first.

    Over the graded holes the period is a_m (c + (1 - c) (j / 7)²), c the centre period.

    Parameters
    ----------
    design : Design
        The zipper.

    Returns
    -------
    ndarray of float, shape (holes // 2 + 1,)
        The periods, in µm.
    """
    half, middle = design.holes // 2, design.graded // 2
    c = design.centre_period
    return np.array([design.period * (c + (1 - c) * min(j / middle, 1) ** 2) for j in range(half + 1)])


def hole_centres(design):
    """The x of the holes at x >= 0, the centre hole first, and where the row of holes ends.

    Neighbours are the mean of their two periods apart.

    Parameters
    ----------
    design : Design
        The zipper.

    Returns
    -------
    centres : ndarray of float, shape (holes // 2 + 1,)
        The x of each hole, in µm.
    end : float
        Where the row of holes ends: half a period beyond the last hole, in µm.
    """
    p = periods(design)
    x = [0.0]
    for j in range(1, len(p)):
        x.append(x[-1] + (p[j - 1] + p[j]) / 2)
    return np.array(x), x[-1] + p[-1] / 2


def nitride(design):
    """The film, with p = 0: the papers' coupling is the moving boundary only, and g0 needs some p.

    Parameters
    ----------
    design : Design
        The zipper: its modulus, nu, density and film stress.

    Returns
    -------
    Isotropic
        Silicon nitride, n = 2.0, with a zero photoelastic tensor.
    """
    material = Isotropic(
        "SiN", n=2.0, E=design.modulus, nu=design.nu, rho=design.density, film_stress=design.film or None
    )
    material.photoelastic = np.zeros((6, 6))
    return material


def _beam_side(design):
    """(y_low, y_high, y of the hole centres) of the beam modelled."""
    y_low = design.gap / 2
    y_high = y_low + design.width
    return y_low, y_high, (y_low + y_high) / 2


def _half_length(design):
    return hole_centres(design)[1] if design.beam_length is None else design.beam_length / 2


def _nitride_shape(design, holes=True):
    """The upper half of one beam (x > 0) with its holes, and half of the pad at its end."""
    centres, _ = hole_centres(design)
    half, t = _half_length(design), design.thickness
    y_low, y_high, y_holes = _beam_side(design)
    hx, hy = design.hole_x / 2, design.hole_y / 2
    solid = P.box((0, y_low, 0), (half, y_high, t / 2))
    for x in centres if holes else ():
        solid = solid - P.box((x - hx, y_holes - hy, -t), (x + hx, y_holes + hy, t))
    if design.pad_length:
        solid = solid + P.box((half, 0, 0), (half + design.pad_length, design.pad_width / 2, t / 2))
    return solid


def zipper(design=CHAN2009, size=0.12, holes=True):
    """One octant of the zipper as a Model of the nitride only, clamped on the far face of its pad.

    Parameters
    ----------
    design : Design, default CHAN2009
        The zipper. design.pad_length 0: each beam clamped on its own end face; nothing joins the beams then, and
        the model has no mirror plane y = 0.
    size : float, default 0.12
        The element size, in µm.
    holes : bool, default True
        False: solid beams.

    Returns
    -------
    Model
        The meshed octant.
    """
    from netgen.occ import OCCGeometry
    from ngsolve import Mesh

    half = _half_length(design)
    mirrors = ("x", "y", "z") if design.pad_length else ("x", "z")
    shape = _nitride_shape(design, holes).mat("sin")
    P.name_outside_faces(shape, mirrors=mirrors)
    for face in shape.faces:
        if not (face.name or "").startswith("sym_"):
            face.name = "outer" if P.on_plane(face, 0, half + design.pad_length) else "free"
    mesh = Mesh(OCCGeometry(shape).GenerateMesh(maxh=size))
    return ps.Model.from_mesh(mesh, {"sin": nitride(design)}, mirrors=mirrors, nominal={"mechanics": 50e6})


def with_light(design=CHAN2009, optical_holes=None, air=0.75, pml=0.5, pml_strength=2j):
    """The zipper with air and an optical PML around its centre, as a Structure (mesh it with .mesh(preset)).

    Beyond the light's domain, as in nanobeam.tethered_zipper, the nitride (region si_far) has no air around it and
    carries the mechanics only; inside the optical PML (si_pml) it is ordinary nitride for the mechanics. Clamped on
    the far face of the pad.

    Parameters
    ----------
    design : Design, default CHAN2009
        The zipper; it needs the pads.
    optical_holes : int, optional
        The light's domain ends this many holes from the centre; default as many as leave one period of beam
        between the optical PML and the pad.
    air : float, default 0.75
        The air around the nitride, in µm.
    pml : float, default 0.5
        The optical PML's thickness, in µm.
    pml_strength : complex, default 2j
        The optical PML's strength.

    Returns
    -------
    Structure
        One octant, with mirror planes x = 0, y = 0 and z = 0.

    Raises
    ------
    ValueError
        If the design has no pads, or if `optical_holes` puts the optical PML beyond the beam's end.
    """
    from phofo_sim.geom import nanobeam as nb
    from phofo_sim.geom import surroundings
    from phofo_sim.model import Structure
    from phofo_sim.model import features as ft

    if not design.pad_length:
        raise ValueError("with_light needs the pads: they join the beams, so the model has the mirror plane y = 0.")
    x, _ = hole_centres(design)
    p = periods(design)
    half, t, w = _half_length(design), design.thickness, design.width
    pad_end = half + design.pad_length
    y_low, y_high, y_beam = _beam_side(design)
    if optical_holes is None:
        fits = [n for n in range(len(x)) if x[n] + p[n] / 2 + pml <= half - design.period]
        optical_holes = fits[-1]
    x_pml = float(x[optical_holes] + p[optical_holes] / 2)
    if x_pml + pml > half:
        raise ValueError(f"optical_holes={optical_holes} puts the optical PML beyond the beam's end; use fewer.")
    around = surroundings.air_and_pml("cylinder", x_pml, y_high, t, air, pml, x_far=pad_end)
    shape = surroundings.light_in_the_centre(_nitride_shape(design), around, ("x", "y", "z"), clamps=[pad_end])

    sx, sy = np.full(len(x), design.hole_x / 2), np.full(len(x), design.hole_y / 2)
    inside = int(np.sum(x + sx < x_pml))
    y_strip = y_high - 0.25 * (w / 2 - design.hole_y / 2)  # beside the holes, for the probe through the PML
    features = [
        f  # the hole outlines of _beam_features are ellipses; these holes are rectangles
        for f in nb._beam_features(
            x[:inside],
            sx[:inside],
            sy[:inside],
            t,
            (y_low, y_high),
            y_beam,
            x_pml,
            around,
            "cylinder",
            design.gap,
            y_strip,
        )
        if "outline" not in f.name
    ]
    features.append(ft.thickness("slab thickness, beyond the light", half + design.pad_length / 2, 0.5, t, "si_far"))
    film = nitride(design)
    return Structure(
        geometry=shape,
        materials={"si": film, "si_pml": film, "si_far": film, "air": Vacuum(), "pml": Vacuum()},
        mirrors=("x", "y", "z"),
        pml=surroundings.pml_spec("cylinder", x_pml, around, pml, pml_strength, mechanical_strength=0),
        features=features,
        nominal={"optics": design.optical_guess, "mechanics": 50e6},
        selectors=nb._cavity_selectors(x, t, nb._defect_end(x, p), (y_low, y_high)),
        views=[("z", 0.0), ("y", y_beam)],
        mechanics_only=("si_far",),
        name=f"{design.name} zipper, light over {optical_holes} holes",
    )


def character(model, mode, order, design=CHAN2009):
    """What kind of mode: the shares of ∫|u|² in u_x, u_y and u_z, and how much of u_z is a twist of the beam.

    Parameters
    ----------
    model : Model
        The zipper.
    mode : Mode
        A mechanical mode of it.
    order : int
        The element order; the integrals use twice that.
    design : Design, default CHAN2009
        The zipper's design: where the beam's edges are.

    Returns
    -------
    shares : ndarray of float, shape (3,)
        The shares of ∫|u|² over the solids in u_x, u_y and u_z; they sum to 1.
    twist : float
        How much of u_z is a twist, from points along the beam's two edges: 0 when both edges move together, 1
        when they move against each other.
    """
    from ngsolve import Integrate, Norm

    mesh, components = model.mesh, mode.field.components
    solids = mesh.Materials("|".join(model.structure.solid_regions()))
    shares = np.array([Integrate(Norm(c) ** 2, mesh, order=2 * order, definedon=solids) for c in components])
    y_low, y_high, _ = _beam_side(design)
    inner, outer = y_low + 0.02, y_high - 0.02
    along = np.linspace(0.05, 0.9, 12) * hole_centres(design)[1]
    z = design.thickness / 8
    a = np.array([components[2](mesh(x, inner, z)) for x in along])
    b = np.array([components[2](mesh(x, outer, z)) for x in along])
    against, together = np.sum(np.abs(a - b) ** 2), np.sum(np.abs(a + b) ** 2)
    return shares / shares.sum(), against / (against + together) if against + together else 0.0


def table_1(model, prestress, order=2, design=CHAN2009, in_plane_only=False):
    """The modes of Table 1 by their labels (h1d, v2c, ...).

    In a model without the plane y = 0 (no pads) the common and the differential mode are one mode of one beam,
    under both labels.

    Parameters
    ----------
    model : Model
        The zipper.
    prestress : Release, tuple of float or None
        The prestress for mechanics.solve: a release, a uniform stress as six components in Pa, or None for none.
    order : int, default 2
        The element order.
    design : Design, default CHAN2009
        The zipper's design.
    in_plane_only : bool, default False
        Only the modes symmetric about z = 0 (h and c).

    Returns
    -------
    dict of str to tuple
        {label: (frequency in Hz, D_Q or None, the mode as a ModeSet of one)}.
    """
    joined = "sym_y" in set(model.mesh.GetBoundaries())
    found = {}
    z_classes = (("symmetric", IN_PLANE_WINDOW),)
    if not in_plane_only:
        z_classes = (("antisymmetric", OUT_OF_PLANE_WINDOW),) + z_classes
    for z, window in z_classes:
        for y in ("symmetric", "antisymmetric") if joined else (None,):
            classes = [{"x": x, "z": z, **({"y": y} if y else {})} for x in ("symmetric", "antisymmetric")]
            modes = mechanics.solve(
                model, window=window, n_modes=8, symmetry=classes, order=order, prestress=prestress, q_min=0, quiet=True
            )
            counts = {}
            for k in sorted(range(len(modes)), key=lambda k: modes[k].frequency.real):
                mode = modes[k]
                shares, twist = character(model, mode, order, design)
                if z == "antisymmetric" and twist > 0.5:  # the beams twist the same way when u_z is odd in y
                    kind, pair = "t", "c" if y == "antisymmetric" else "d"
                elif z == "antisymmetric":  # out of plane: the same way when u_z is even in y
                    kind, pair = "v", "c" if y == "symmetric" else "d"
                elif shares[0] > shares[1]:  # along the beam: the same way when u_x is even in y
                    kind, pair = "c", "c" if y == "symmetric" else "d"
                else:  # in plane: against each other when u_y is odd in y
                    kind, pair = "h", "d" if y == "symmetric" else "c"
                counts[kind] = counts.get(kind, 0) + 1
                for letter in pair if joined else "cd":
                    found[f"{kind}{counts[kind]}{letter}"] = (
                        mode.frequency.real,
                        mode.diagnostics.get("dilution"),
                        modes[k : k + 1],
                    )
    return found


def solve(design=CHAN2009, prestressed=True, order=2, size=0.12, holes=True):
    """A zipper of the nitride only, its release and its Table 1 modes.

    Parameters
    ----------
    design : Design, default CHAN2009
        The zipper.
    prestressed : bool, default True
        Release the film stress; False: no stress.
    order : int, default 2
        The element order.
    size : float, default 0.12
        The element size, in µm.
    holes : bool, default True
        False: solid beams.

    Returns
    -------
    model : Model
        The zipper (`zipper`).
    released : Release or None
        Its release; None when not `prestressed`.
    modes : dict of str to tuple
        The modes by their Table 1 labels (`table_1`).
    """
    model = zipper(design, size=size, holes=holes)
    released = mechanics.release(model, order=order, quiet=True) if prestressed else None
    return model, released, table_1(model, released, order, design)


# ------------------------------------------------------------------------------------------------- coupling


def optical_mode(model, design, n_modes=6, q_min=1e3):
    """The bonded fundamental optical mode and all modes found.

    Parameters
    ----------
    model : Model
        The zipper with light (`with_light`, meshed).
    design : Design
        The zipper: where to look for the mode (optical_guess).
    n_modes : int, default 6
        The number of modes to ask for.
    q_min : float, default 1e3
        The lowest Q of the mode; lower it for a light's domain that ends close to the defect.

    Returns
    -------
    mode : ModeSet
        The confined mode with the highest Q, as a ModeSet of one.
    found : ModeSet
        All modes found.

    Raises
    ------
    RuntimeError
        If no confined fundamental optical mode is found.
    """
    from phofo_sim import optics

    found = optics.solve(model, near=design.optical_guess, n_modes=n_modes, symmetry=BONDING, quiet=True)
    candidates = found.select(q_min=q_min, defect_fraction=(0.5, 1.0), envelope_order=0)
    if not len(candidates):
        raise RuntimeError("no confined fundamental optical mode:\n" + found.table())
    best = int(candidates.quality_factors.argmax())
    return candidates[best : best + 1], found


def rigid_shift(model, optical, coupling=None):
    """The static tuning of the gap: dω/ω per µm when each beam moves rigidly away from the other, with the pads.

    Per µm of half the change in gap; the papers' L_OM is 1 / this.

    Parameters
    ----------
    model : Model
        The zipper with light.
    optical : ModeSet
        The optical mode, a ModeSet of one (`optical_mode`).
    coupling : Coupling, optional
        A Coupling of the model to use (``Coupling.for_modes(optical)``), so that the extension of the displacement
        into the air is factorized once for this and for the g0 that follows. Used if it has this function's
        orders (element order 2 for the mechanics); default: one made here.

    Returns
    -------
    volume : float
        The tuning dω/ω per µm, from the volume form of the moving boundary.
    surface : float
        The same from the surface form.
    """
    from ngsolve import CF

    from phofo_sim.physics.optomechanics.g0 import Coupling
    from phofo_sim.physics.problem import apply_pml

    order = optical[0].field.space.globalorder
    apply_pml(model.mesh, model.pml("optics"))
    orders = (2, 2 * order + 2, 2 * order + 2)
    if coupling is None or (coupling.order_mechanics, coupling.overlap_order, coupling.shape_order) != orders:
        coupling = Coupling(model, *orders)
    prepared = coupling.prepared(optical[0])
    V = coupling.extension.extend(CF((0, 1, 0)))
    shifts = coupling.shifts(optical[0].field, prepared, V.components, V)
    return shifts["moving_boundary"].real, shifts["moving_boundary_surface"].real


def beam_rms(model, mode, design):
    """The root mean square of the beam's displacement along y over its length l: the papers' normalization.

    The displacement is u_y in the middle of the beam's two rails (Chan 2009, Eq. 3).

    Parameters
    ----------
    model : Model
        The zipper.
    mode : Mode
        A mechanical mode of it.
    design : Design
        The zipper's design: where the rails are.

    Returns
    -------
    float
        The root mean square of |u_y|, in the units of the mode's field.
    """
    mesh, u_y = model.mesh, mode.field.components[1]
    y_low, y_high, _ = _beam_side(design)
    rail = (design.width - design.hole_y) / 2
    z = design.thickness / 4
    along = np.linspace(0, _half_length(design), 401)[1:-1]
    values = [np.mean([abs(complex(u_y(mesh(x, y, z)))) for y in (y_low + rail / 2, y_high - rail / 2)]) for x in along]
    return float(np.sqrt(np.mean(np.square(values))))


def mass_integral(model, mode):
    """The integral of ρ ``|u|²`` over the whole structure (every mirror image).

    Parameters
    ----------
    model : Model
        The zipper.
    mode : Mode
        A mechanical mode of it.

    Returns
    -------
    float
        The integral, in kg per (unit of u)².
    """
    from ngsolve import Conj, Integrate

    from phofo_sim.physics.problem import apply_pml

    mesh = model.mesh
    solids = model.moving_regions()
    density = mesh.MaterialCF({r: model.materials[r].density for r in solids}, default=0)
    u = mode.vector()
    apply_pml(mesh, None)
    try:
        value = Integrate(density * (u * Conj(u)), mesh, order=5, definedon=mesh.Materials("|".join(solids)))
    finally:
        apply_pml(mesh, model.pml("optics"))
    return model.mass_factor * float(np.real(value)) * 1e-18


def beams_mass(design):
    """The mass of the two beams between the pads, holes cut out.

    Parameters
    ----------
    design : Design
        The zipper.

    Returns
    -------
    float
        The mass, in kg.
    """
    holes_area = design.holes * design.hole_x * design.hole_y
    volume = 2 * (2 * _half_length(design) * design.width - holes_area) * design.thickness
    return design.density * volume * 1e-18


def coupling_in_paper_units(row, model, mode, design):
    """The g_OM of one CouplingTable row as the papers give it, and the mass of their normalization.

    g_OM = dω_c/du with the mode normalized as in Chan 2009, Eq. 3: u the root mean square of the beam's
    displacement over its length.

    Parameters
    ----------
    row : dict
        A row of a CouplingTable (g0): its g_mb, mechanical_frequency and optical_frequency.
    model : Model
        The zipper with light.
    mode : ModeSet
        The mechanical mode, a ModeSet of one.
    design : Design
        The zipper's design.

    Returns
    -------
    g_om : float
        The coupling g_OM in units of ω_c/λ_c.
    mass : float
        The mass that normalization gives the mode, in kg (the papers: the mass of the two beams).
    """
    from phofo_sim.units import HBAR

    omega_m = 2 * np.pi * row["mechanical_frequency"].real
    mass = mass_integral(model, mode[0])
    rms = beam_rms(model, mode[0], design)
    per_unit = np.sqrt(HBAR / (2 * mass * omega_m))  # m: the zero-point amplitude of the mode as solved
    g_om = abs(row["g_mb"]) / (per_unit * rms)  # rad/s per m of the papers' u
    f_o = row["optical_frequency"].real
    return g_om * (C / f_o) / (2 * np.pi * f_o), mass / rms**2


def light_study(design, preset="smoke", optical_holes=None, **mesh_options):
    """The optical mode of a zipper, its static tuning with the gap and its coupling to the in-plane MHz modes.

    Prints each step as it goes.

    Parameters
    ----------
    design : Design
        The zipper.
    preset : str, default "smoke"
        The mesh preset.
    optical_holes : int, optional
        The light's domain ends this many holes from the centre; default as `with_light`.
    **mesh_options
        Further options for Structure.mesh, e.g. ``across={"gap": 3}``.

    Returns
    -------
    dict
        {"model", "optical", "rigid": (volume, surface) dω/ω per µm, "modes": table_1 of the in-plane modes,
        "coupling": {label: (g_OM in ω_c/λ_c, the mass of the papers' normalization in kg, CouplingTable row)}}.
        The coupling holds the h modes only.
    """
    import time

    from phofo_sim.physics.optomechanics import Coupling, g0

    started = time.perf_counter()
    structure = with_light(design, optical_holes)
    model = structure.mesh(preset, quiet=True, **mesh_options)
    print(
        f"   {structure.name}, {preset} {mesh_options or ''}: {model.mesh.ne:,} elements; {model.report.status_line()}"
    )
    worst = model.report.worst_per_group().get("gap")
    if worst:
        print(f"   gap: {worst[0].elements:.2f} elements across")

    optical, found = optical_mode(model, design)
    f_o = optical[0].frequency.real
    print(
        f"   optics: {found.runs[0]['unknowns']:,} unknowns; bonded fundamental at {f_o / 1e12:.3f} THz, "
        f"λ_c = {C / f_o * 1e9:.1f} nm, a_m/λ_c = {design.period * 1e-6 * f_o / C:.4f}, Q {abs(optical[0].Q):.3g} "
        f"({time.perf_counter() - started:.0f} s)"
    )
    # One Coupling for the rigid shift and for g0 of every mechanical mode: the extension of the displacement into
    # the air is factorized once (it was factorized for each of them), and not for the labels that do not couple.
    shared = Coupling.for_modes(optical)
    volume, surface = rigid_shift(model, optical, shared)
    print(
        f"   rigid beams, per half the change in gap: dω/ω = {volume:.4f} per µm (surface form {surface:.4f}); "
        f"L_OM = {1 / abs(volume):.3f} µm = {1 / abs(volume) / design.period:.2f} a_m = "
        f"{1 / abs(volume) / (C / f_o * 1e6):.3f} λ_c ({time.perf_counter() - started:.0f} s)"
    )

    released = mechanics.release(model, quiet=True)
    print(f"   {released.table().splitlines()[1].strip()}")
    modes = table_1(model, released, design=design, in_plane_only=True)
    print(
        f"   in-plane modes ({time.perf_counter() - started:.0f} s): "
        + ", ".join(
            f"{label} {modes[label][0] / 1e6:.3f}" for label in sorted(modes, key=lambda label: modes[label][0])
        )
    )
    coupling = {}
    for label in sorted(modes, key=lambda label: modes[label][0]):
        if not label.startswith("h"):
            continue
        mode = modes[label][2]
        row = g0(optical, mode, quiet=True, coupling=shared).rows[0]
        value, mass = coupling_in_paper_units(row, model, mode, design) if row["symmetry_factor"] else (0.0, None)
        coupling[label] = (value, mass, row)
    shared.close()
    print(f"   ({time.perf_counter() - started:.0f} s)")
    return {"model": model, "optical": optical, "rigid": (volume, surface), "modes": modes, "coupling": coupling}


def check_sizes(design, preset="smoke", optical_holes=None, **mesh_options):
    """Mesh the zipper with light and print the unknowns and predicted memory of its solves, without solving.

    For --check-only: one optical (bonding) and one in-plane mechanical solve.

    Parameters
    ----------
    design : Design
        The zipper.
    preset : str, default "smoke"
        The mesh preset.
    optical_holes : int, optional
        The light's domain ends this many holes from the centre; default as `with_light`.
    **mesh_options
        Further options for Structure.mesh, e.g. ``across={"gap": 3}``.
    """
    structure = with_light(design, optical_holes)
    model = structure.mesh(preset, quiet=True, **mesh_options)
    print(
        f"   {structure.name}, {preset} {mesh_options or ''}: {model.mesh.ne:,} elements; {model.report.status_line()}"
    )
    in_plane = {"x": "symmetric", "y": "symmetric", "z": "symmetric"}
    for label, physics, symmetry, near in (
        ("optics, bonding", "optics", BONDING, design.optical_guess),
        ("mechanics, in plane", "mechanics", in_plane, 10e6),
    ):
        unknowns, gb, held = ps.predict_memory(model, physics, symmetry, near)
        print(f"   {label}: {unknowns:,} unknowns, factorization {gb:.1f} GB on top of {held:.1f} GB held")
