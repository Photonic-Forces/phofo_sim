"""Piezoelectricity (physics/piezo): tensors, materials, and every solve against an exact answer on a small mesh.

The plate: a 1 µm thick AlN-like slab, c along its thickness z, whose side faces are mirror planes (u_n = 0), so that
the thickness-extensional mode is that of an infinite plate. Its exact answers (IEEE Std 176-1987):

* open (no electrodes): D_z = 0, the stiffness c33 + e33²/ε33, f_p = v^D / 2t, and to first order δf/f = K²/2;
* shorted (both faces grounded): the resonance f_s of k_t² = (π/2)(f_s/f_p) tan((π/2)(f_p - f_s)/f_p),
  k_t² = K² / (1 + K²), and to first order δf/f = (K²/2)(1 - 8/π²) for the fundamental;
* the admittance of one face against the other: Y = jωC0 / (1 - k_t² tan(x)/x), x = ωt / 2v^D.
"""

import numpy as np
import pytest

import phofo_sim as ps
from phofo_sim.materials import (
    AluminiumNitride,
    GaAs,
    GaP,
    LithiumNiobate,
    Material,
    cut,
    hexagonal_piezoelectric,
    hexagonal_voigt_matrix,
    piezoelectric_mirror_parity,
    rotate_electro_optic,
    rotate_piezoelectric,
    rotate_voigt,
    rotation_about,
    stiffened_christoffel_matrix,
    zincblende_piezoelectric,
)
from phofo_sim.materials.tensors import piezoelectric_to_tensor
from phofo_sim.physics import mechanics, piezo

EPS0 = piezo.EPSILON_0
T, W = 1.0, 0.2  # µm
C = hexagonal_voigt_matrix(345e9, 125e9, 120e9, 395e9, 118e9)
E = hexagonal_piezoelectric(-0.48, -0.58, 1.55)
EPS = np.diag([9.04, 9.04, 10.73])
RHO = 3260.0
K2 = E[2, 2] ** 2 / (C[2, 2] * EPS[2, 2] * EPS0)
F0 = np.sqrt(C[2, 2] / RHO) / (2 * T * 1e-6)  # the plate's uncoupled thickness-extensional frequency
FP = F0 * np.sqrt(1 + K2)
SYMMETRIC = {"x": "symmetric", "y": "symmetric"}


def ieee_resonance(fp, k2):
    from scipy.optimize import brentq

    kt2 = k2 / (1 + k2)
    return brentq(lambda fs: np.pi / 2 * fs / fp * np.tan(np.pi / 2 * (fp - fs) / fp) - kt2, 0.8 * fp, fp * (1 - 1e-12))


def plate_material(photoelastic=None, electro_optic=None):
    return Material(
        "AlN-like plate",
        permittivity=4.0,
        density=RHO,
        stiffness=C,
        piezoelectric=E,
        dielectric=EPS,
        photoelastic=photoelastic,
        electro_optic=electro_optic,
    )


def plate(electroded, material=None):
    from netgen.occ import Box, OCCGeometry, Pnt, X, Y, Z
    from ngsolve import Mesh

    box = Box(Pnt(0, 0, 0), Pnt(W, W, T)).mat("plate")
    for face in box.faces:
        face.name = "free"
    box.faces.Max(X).name = box.faces.Min(X).name = "sym_x"
    box.faces.Max(Y).name = box.faces.Min(Y).name = "sym_y"
    if electroded:
        box.faces.Max(Z).name = "electrode_top"
        box.faces.Min(Z).name = "electrode_bottom"
    mesh = Mesh(OCCGeometry(box).GenerateMesh(maxh=0.1))
    return ps.Model.from_mesh(
        mesh, {"plate": material or plate_material()}, mirrors=("x", "y"), nominal={"mechanics": 6e9}
    )


ELECTRODES = piezo.Electrodes({"top": ["electrode_top"], "bottom": ["electrode_bottom"]}, outer="insulating")


@pytest.fixture(scope="module")
def open_plate():
    return plate(False)


@pytest.fixture(scope="module")
def electroded_plate():
    return plate(True)


# --------------------------------------------------------------------------------------------- tensors and materials


def test_rotated_tensors_and_the_mirror_parities_of_the_crystals():
    """Rotating e (and r, and c) is rotating its tensor; which mirror planes turn the sign of e, crystal by crystal."""
    R = rotation_about([1, 2, 3], 37.0)
    e = hexagonal_piezoelectric(-0.48, -0.58, 1.55)
    expected = np.einsum("ia,jb,kc,abc->ijk", R, R, R, piezoelectric_to_tensor(e))
    assert piezoelectric_to_tensor(rotate_piezoelectric(e, R)) == pytest.approx(expected, abs=1e-14)
    assert rotate_electro_optic(e.T, R) == pytest.approx(rotate_piezoelectric(e, R).T, abs=1e-14)
    assert rotate_voigt(C, rotation_about("z", 23.0)) == pytest.approx(C, rel=1e-12, abs=1e-3)  # transversely isotropic
    # zincblende: every {100} plane turns the sign of e, the {110} planes are mirrors of the crystal
    assert [piezoelectric_mirror_parity(zincblende_piezoelectric(-0.16), a) for a in "xyz"] == [-1, -1, -1]
    turned = rotate_piezoelectric(zincblende_piezoelectric(-0.16), rotation_about("z", 45))
    assert [piezoelectric_mirror_parity(turned, a) for a in "xyz"] == [1, 1, -1]
    assert [piezoelectric_mirror_parity(E, a) for a in "xyz"] == [1, 1, -1]  # wurtzite, c along z
    ln = LithiumNiobate()
    assert [piezoelectric_mirror_parity(ln.piezoelectric, a) for a in "xyz"] == [1, None, None]  # one mirror, ⟂ x
    assert piezoelectric_mirror_parity(np.zeros((3, 6)), "x") == 1


def test_material_constants_and_signs():
    """The crystals' constants and the signs of e against r; Andrushchak's LiNbO3 gives their piezoelectric moduli;
    the stiffened Christoffel matrix of AlN along c, and of crystals without stiffening."""
    gaas = GaAs()
    assert gaas.piezoelectric[0, 3] == -0.16 and gaas.dielectric[0, 0] == 12.9
    assert gaas.piezoelectric[0, 3] * gaas.electro_optic[3, 0] > 0  # e14 and r41 of one sign (BENCHMARK_DATA.md)
    gap = GaP()
    assert gap.piezoelectric[2, 5] * gap.electro_optic[5, 2] > 0
    assert GaAs(piezoelectric=None).piezoelectric is None and not GaAs(piezoelectric=None).is_piezoelectric
    assert AluminiumNitride().electro_optic is None  # its sign against e33 is not known
    ln = LithiumNiobate()
    assert ln.stiffness[5, 5] == pytest.approx((198.4e9 - 54.72e9) / 2)
    assert ln.stiffness[0, 3] == -ln.stiffness[1, 3] == ln.stiffness[4, 5] == pytest.approx(7.88e9)
    for normal in "xyz":
        R = cut(normal, 30.0)
        assert R @ R.T == pytest.approx(np.eye(3), abs=1e-14) and np.linalg.det(R) == pytest.approx(1.0)
    assert cut("x") @ [1, 0, 0] == pytest.approx([0, 0, 1])  # X-cut: the crystal's x is the film's normal
    x_cut = LithiumNiobate(rotation=cut("x"))
    assert x_cut.dielectric[2, 2] == pytest.approx(45.6) and x_cut.dielectric[1, 1] == pytest.approx(26.3)

    ln = LithiumNiobate(constants="andrushchak")
    d = ln.piezoelectric @ np.linalg.inv(ln.stiffness)  # d = e s^E, C/N
    assert d[0, 4] == pytest.approx(66.6e-12, rel=2e-3) and d[1, 1] == pytest.approx(20.1e-12, rel=3e-3)  # Table II
    assert ln.density == 4628.0 and ln.name == "LiNbO3 (Andrushchak)"
    with pytest.raises(ValueError, match="andrushchak"):
        LithiumNiobate(constants="smith")

    aln = AluminiumNitride()
    along_c = np.linalg.eigvalsh(stiffened_christoffel_matrix(aln, [0, 0, 1]))
    assert along_c.max() == pytest.approx(395e9 + 1.55**2 / (EPS0 * 10.73), rel=1e-12)  # c33^D
    plain = Material("no piezo", 1.0, density=RHO, stiffness=C)
    assert stiffened_christoffel_matrix(plain, [1, 0, 0]) == pytest.approx(
        ps.materials.christoffel_matrix(plain, [1, 0, 0])
    )
    gaas = GaAs(stiffness="cubic")
    assert np.allclose(  # no piezoelectric stiffening along [100] in a zincblende crystal
        stiffened_christoffel_matrix(gaas, [1, 0, 0]), ps.materials.christoffel_matrix(gaas, [1, 0, 0])
    )


# --------------------------------------------------------------------------------------------- electrostatics


def test_a_parallel_plate_capacitor(electroded_plate):
    c = piezo.capacitance(electroded_plate, ELECTRODES)
    area = (2 * W * 1e-6) ** 2  # the model is a quarter of a 2W x 2W plate (two mirror planes)
    assert c.matrix[0, 0] == pytest.approx(EPS0 * EPS[2, 2] * area / (T * 1e-6), rel=1e-10)
    assert c.matrix[0, 1] == pytest.approx(-c.matrix[0, 0], rel=1e-10)
    assert c.potentials["top"](electroded_plate.mesh(0.1, 0.1, 0.25)) == pytest.approx(0.25, abs=1e-12)


def test_impossible_electrodes_and_mirror_planes_are_refused(open_plate, free_block):
    """Unknown connections and faces; a floating face that shares an edge with a driven one (one conductor cannot be
    both), and two floating faces that share an edge (one conductor); a mirror plane that is no mirror of the
    crystal."""
    with pytest.raises(ValueError, match="connection"):
        piezo.Electrodes({"a": ["x"]}, connection="open")
    with pytest.raises(ValueError, match="not electrodes"):
        piezo.Electrodes({"a": ["x"]}, connection={"b": "grounded"})
    with pytest.raises(ValueError, match="electrode"):
        piezo.PotentialSolver(open_plate, piezo.Electrodes({"a": ["no_such_face"]}), {})
    pads = piezo.Electrodes({"top": ["electrode_top"], "side": ["free"]}, connection={"side": "floating"})
    with pytest.raises(ValueError, match="touches the driven electrode"):
        piezo.static(free_block, pads, voltages={"top": 1.0}, parities={"z": "odd"}, order=2)
    with pytest.raises(ValueError, match="floating electrodes 'top' and 'side' touch"):
        piezo.PotentialSolver(free_block, pads.with_connection("floating"), {"z": "odd"}, order=2)
    model = plate(False, LithiumNiobate())  # its y plane is no mirror of the crystal
    with pytest.raises(ValueError, match="no symmetry of the piezoelectric crystal"):
        piezo.mode_parities(model, SYMMETRIC)


# --------------------------------------------------------------------------------------------- the plate


@pytest.fixture(scope="module")
def uncoupled_mode(open_plate):
    """The fundamental alone: the next nearest is the free plate's rigid translation, at 0 Hz give or take round-off."""
    return mechanics.solve(open_plate, near=F0, n_modes=1, symmetry=SYMMETRIC, order=3, quiet=True)


@pytest.fixture(scope="module")
def shorted_modes(electroded_plate):
    """The fundamental of the shorted plate, coupled."""
    return mechanics.solve(electroded_plate, near=FP, n_modes=1, symmetry=SYMMETRIC, order=3, quiet=True,
                           piezoelectric=ELECTRODES)  # fmt: skip


def test_first_order_shift_of_the_open_plate(uncoupled_mode):
    modes = piezo.potentials(uncoupled_mode, piezo.Electrodes(outer="insulating"), quiet=True)
    assert modes[0].frequency.real == pytest.approx(F0, rel=1e-6)
    assert modes[0].diagnostics["piezo_shift"] == pytest.approx(K2 / 2, rel=1e-6)


def test_first_order_shift_of_the_shorted_plate(electroded_plate):
    modes = mechanics.solve(electroded_plate, window=(0.9 * F0, 2.1 * F0), symmetry=SYMMETRIC, order=3, quiet=True)
    piezo.potentials(modes, ELECTRODES, quiet=True)
    first, second = (min(modes, key=lambda m: abs(m.frequency.real - n * F0)) for n in (1, 2))
    assert first.diagnostics["piezo_shift"] == pytest.approx(K2 / 2 * (1 - 8 / np.pi**2), rel=1e-5)
    assert second.diagnostics["piezo_shift"] == pytest.approx(K2 / 2, rel=1e-5)  # 2nd harmonic: no net charge


def test_coupled_open_and_shorted_plate(open_plate, electroded_plate, shorted_modes):
    """Open, the fundamental is at f_p; shorted, at the IEEE f_s (with one electrode floating, at f_p again: in
    test_k2_of_the_plate_from_its_frequencies_shorted_and_open)."""
    open_modes = mechanics.solve(open_plate, near=FP, n_modes=1, symmetry=SYMMETRIC, order=3, quiet=True,
                                 piezoelectric=piezo.Electrodes(outer="insulating"))  # fmt: skip
    assert open_modes[0].frequency.real == pytest.approx(FP, rel=1e-6)
    shorted = shorted_modes
    assert shorted[0].frequency.real == pytest.approx(ieee_resonance(FP, K2), rel=1e-6)
    # the potential of the coupled mode is the electrostatics of its displacement
    mode = shorted[0]
    point = electroded_plate.mesh(0.1, 0.1, 0.3)
    with piezo.PotentialSolver(electroded_plate, ELECTRODES, {}, order=3) as solver:
        assert solver.potential_of(mode.field.components)(point) == pytest.approx(mode.potential(point), rel=1e-6)
    # piezo.potentials leaves a coupled mode as it was solved, also when given other electrodes
    coupled_potential = mode.potential
    piezo.potentials(shorted, piezo.Electrodes(outer="insulating"), quiet=True)
    assert mode.potential is coupled_potential
    assert "piezo_shift" not in mode.diagnostics


def test_k2_of_the_plate_from_its_frequencies_shorted_and_open(electroded_plate):
    """Shorted, the fundamental is at the IEEE f_s; with the top face open it is at f_p of the open plate (no net
    charge on a full electrode, so D_z = 0 as in the open plate)."""
    found = piezo.shorted_and_open(electroded_plate, ELECTRODES, {"top": "floating"}, near=FP, n_modes=1,
                                   symmetry=SYMMETRIC, order=3)  # fmt: skip
    pair = found.strongest()
    fs = ieee_resonance(FP, K2)
    assert (pair.shorted.real, pair.opened.real) == pytest.approx((fs, FP), rel=1e-6)
    assert pair.overlap == pytest.approx(1.0, abs=1e-3)
    assert pair.k2 == pytest.approx((FP**2 - fs**2) / FP**2, rel=1e-4)
    assert piezo.coupling_coefficient(1.0, 1.1, "idt") == pytest.approx(np.pi**2 / 8 * 0.21)
    assert piezo.coupling_coefficient(1.0, 1.1, "ratio") == pytest.approx(0.21)
    with pytest.raises(ValueError, match="convention"):
        piezo.coupling_coefficient(1.0, 1.1, "ieee")


def test_several_voltages_are_all_applied(electroded_plate):
    """+1 V on the top face and -1 V on the bottom is the field of 2 V across the plate: φ linear in z, and in the
    static response the same strain and charge as 2 V on the top face alone."""
    with piezo.PotentialSolver(electroded_plate, ELECTRODES, {}, driven=["top", "bottom"], order=2) as solver:
        phi = solver.solve(voltages={"top": 1.0, "bottom": -1.0})
    assert phi(electroded_plate.mesh(0.1, 0.1, 0.25)).real == pytest.approx(-0.5, abs=1e-9)
    held = {(0.0, 0.0, 0.5): "z"}  # the plate is free in z: hold its middle
    both = piezo.static(electroded_plate, ELECTRODES, voltages={"top": 1.0, "bottom": -1.0}, order=2, supports=held)
    one = piezo.static(electroded_plate, ELECTRODES, voltages={"top": 2.0}, order=2, supports=held)
    u_both, phi_both = both.at(0.1, 0.1, 0.75)
    u_one, phi_one = one.at(0.1, 0.1, 0.75)
    assert phi_both == pytest.approx(0.5, abs=1e-9) and phi_one == pytest.approx(1.5, abs=1e-9)
    assert u_both == pytest.approx(u_one, rel=1e-9, abs=1e-15)
    assert both.charge["top"] == pytest.approx(one.charge["top"], rel=1e-9)
    assert both.charge["bottom"] == pytest.approx(-both.charge["top"], rel=1e-9)


def test_motional_branch_and_lumped_circuit_of_the_shorted_plate(electroded_plate, shorted_modes):
    """C_m of the fundamental against the residue of the plate's exact admittance at its resonance.

    Y = jωC0 / D(ω), D = 1 - k_t² tan(x)/x: near the resonance ω_s, Y ≈ jω C_m / (1 - ω²/ω_s²), so
    C_m = C0 (-2/ω_s) / D'(ω_s). The poles of Y are the modes with the electrodes shorted, and the residues are
    their Γ²/k exactly, whatever the other modes do (a one-mode k² = C_m / (C0 + C_m) is not the plate's
    (f_p² - f_s²) / f_p²: the other harmonics move f_p).

    The plate as a circuit: C0 between the faces, the fundamental's branch between them too (its charge goes from
    one face to the other), and near the resonance the circuit's Y is the exact one.
    """
    capacitance = piezo.capacitance(electroded_plate, ELECTRODES)
    branches = piezo.transduction(shorted_modes, capacitance)
    row = branches[0]
    c0 = capacitance.matrix[0, 0]
    kt2, v_d = K2 / (1 + K2), np.sqrt(C[2, 2] / RHO * (1 + K2))
    omega = 2 * np.pi * ieee_resonance(FP, K2)
    x = omega * T * 1e-6 / (2 * v_d)
    slope = -kt2 * (x / np.cos(x) ** 2 - np.tan(x)) / x**2 * T * 1e-6 / (2 * v_d)  # dD/dω
    assert row.motional_capacitance == pytest.approx(c0 * (-2 / omega) / slope, rel=1e-4)
    assert row.motional_inductance * row.motional_capacitance == pytest.approx(1 / omega**2, rel=1e-6)
    assert row["k2"] == row.k2 and dict(row)["terminal"] == "top"  # a row reads as a dict too
    assert branches.coupling(np.int64(0), total_capacitance=10 * c0) == branches.coupling(row, 10 * c0)

    circuit = piezo.lumped_circuit(capacitance, branches)
    kinds = [(e.kind, e.nodes) for e in circuit.elements]
    assert kinds == [
        ("C", (1, 2)),
        ("L", (1, 3)),
        ("C", (3, 2)),
    ]  # no capacitor to ground: the faces see only each other
    assert circuit.elements[0].value == pytest.approx(capacitance.matrix[0, 0])
    frequencies = omega / (2 * np.pi) * np.array([0.995, 0.999, 1.001, 1.005])
    x = 2 * np.pi * frequencies * T * 1e-6 / (2 * v_d)
    c0 = EPS0 * EPS[2, 2] * (2 * W * 1e-6) ** 2 / (T * 1e-6)
    exact = 1j * 2 * np.pi * frequencies * c0 / (1 - K2 / (1 + K2) * np.tan(x) / x)
    lumped = circuit.admittance(frequencies)
    assert lumped[:, 0, 0] == pytest.approx(exact, rel=5e-3)  # 0.3%: the other harmonics are not in it
    assert lumped[:, 0, 1] == pytest.approx(-lumped[:, 0, 0])

    spice = circuit.to_spice().splitlines()
    assert spice[2] == ".subckt piezo top bottom"
    assert spice[3].startswith("C1 top bottom ") and spice[4].startswith("Lm0 top m0_1 ") and spice[-1] == ".ends piezo"
    scq = circuit.to_scqubits().splitlines()
    assert scq[1] == "branches:" and len(scq) == 5
    e = 1.602176634e-19
    assert float(scq[2].split(",")[-1].rstrip("]")) == pytest.approx(e**2 / (2 * c0) / 6.62607015e-34 / 1e9, rel=1e-3)


def test_admittance_of_the_plate(tmp_path, electroded_plate):
    """One face against the other: the exact Y, passive with a loss. Both faces as ports: the current into one is
    the current out of the other, Y = Y_plate [[1, -1], [-1, 1]]. Written as Touchstone, versions 1 and 2."""
    frequencies = np.array([1e9, 5.4e9, 5.6e9, 6.5e9])
    y = piezo.admittance(electroded_plate, ELECTRODES, "top", frequencies, order=3, quiet=True)
    c0 = EPS0 * EPS[2, 2] * (2 * W * 1e-6) ** 2 / (T * 1e-6)
    x = 2 * np.pi * frequencies * T * 1e-6 / (2 * np.sqrt(C[2, 2] / RHO * (1 + K2)))
    exact = 1j * 2 * np.pi * frequencies * c0 / (1 - K2 / (1 + K2) * np.tan(x) / x)
    assert y.values == pytest.approx(exact, rel=1e-5)
    lossy = piezo.admittance(electroded_plate, ELECTRODES, "top", [5.5e9, 5.535e9], order=2, quality_factor=100,
                             quiet=True)  # fmt: skip
    assert np.all(lossy.conductance > 0)  # passive: the loss takes power

    two = piezo.admittance(electroded_plate, ELECTRODES, ["top", "bottom"], frequencies[:2], order=3, quiet=True)
    assert two.matrix.shape == (2, 2, 2)
    assert two.matrix == pytest.approx(y.values[:2, None, None] * np.array([[1, -1], [-1, 1]]), rel=1e-6)
    with pytest.raises(ValueError, match="single terminal"):
        two.terminal
    assert "G12 (µS)" in two.table()

    lines = y.to_touchstone(tmp_path / "plate.y1p", version=1).read_text().splitlines()
    assert lines[1] == "# Hz Y RI R 50"
    values = np.loadtxt(lines[2:])
    assert values[:, 2] == pytest.approx(y.values.imag * 50)  # version 1: normalized
    lines = y.to_touchstone(tmp_path / "plate.ts").read_text().splitlines()
    assert lines[1:4] == ["[Version] 2.0", "# Hz Y RI R 50", "[Number of Ports] 1"] and lines[-1] == "[End]"
    values = np.loadtxt(lines[6:-1])
    assert values[:, 2] == pytest.approx(y.values.imag)  # version 2: in S


def test_touchstone_of_several_ports(tmp_path):
    """Versions 1 and 2: the order of the entries, at most four a line, and version 1 only up to four ports."""
    frequencies = np.array([1e9, 2e9])
    rng = np.random.default_rng(0)
    for version, n in ((1, 2), (1, 3), (1, 5), (2, 2), (2, 3), (2, 5)):
        matrix = rng.normal(size=(2, n, n)) + 1j * rng.normal(size=(2, n, n))
        path = piezo.write_touchstone(tmp_path / f"m.y{n}p", frequencies, matrix, reference=25.0, version=version)
        lines = [line for line in path.read_text().splitlines() if not line.startswith(("!", "#", "["))]
        assert "# Hz Y RI R 25" in path.read_text().splitlines()
        numbers = np.array(" ".join(lines).split(), dtype=float).reshape(2, 1 + 2 * n * n)
        assert numbers[:, 0] == pytest.approx(frequencies)
        values = (numbers[:, 1::2] + 1j * numbers[:, 2::2]).reshape(2, n, n) / (25.0 if version == 1 else 1.0)
        if n == 2:  # the format's order: Y11 Y21 Y12 Y22
            values = values.transpose(0, 2, 1)
        assert values == pytest.approx(matrix, rel=1e-8)
        assert max(len(line.split()) for line in lines) <= 9  # at most four entries a line
    with pytest.raises(ValueError, match="y3p"):
        piezo.write_touchstone(tmp_path / "m.y2p", frequencies, matrix[:, :3, :3], version=1)


def test_lumped_circuit_formats():
    """A hand-made circuit with a loss: scqubits joins the resistor's nodes; QuCAT gets every element."""
    from phofo_sim.physics.piezo.lumped import Element, LumpedCircuit

    elements = [
        Element("C", (1, 0), 1e-13, "C1"),
        Element("L", (1, 2), 1e-3, "Lm"),
        Element("C", (2, 3), 1e-18, "Cm"),
        Element("R", (3, 0), 10.0, "Rm"),
    ]
    circuit = LumpedCircuit(["pad"], elements, ["0", "pad", "m1_1", "m1_2"], capacitance=None)
    lines = circuit.to_scqubits().splitlines()[2:]
    assert [line.split(",")[:3] for line in lines] == [
        ['- ["C"', " 1", " 0"],
        ['- ["L"', " 1", " 2"],
        ['- ["C"', " 2", " 0"],
    ]
    f = 1 / (2 * np.pi * np.sqrt(1e-3 * 1e-18))
    y = circuit.admittance([f])[0, 0, 0]
    assert y == pytest.approx(1j * 2 * np.pi * f * 1e-13 + 1 / 10.0)  # at the series resonance the branch is R
    qucat = pytest.importorskip("qucat")
    components = circuit.to_qucat()
    assert [type(c) for c in components] == [qucat.C, qucat.L, qucat.C, qucat.R]


# --------------------------------------------------------------------------------------------- electro-optic part


def test_electro_optic_against_photoelastic_on_the_open_plate():
    """On the open plate E_z = -e33 S_zz / ε33 exactly, so for a field E along z the electro-optic and photoelastic
    overlaps are in the ratio -r33 e33 / (ε₀ ε33 p33) (Δ(1/ε)_zz = p33 S_zz + r33 E_z)."""
    from ngsolve import CF

    from phofo_sim.physics.mechanics.forms import displacement_gradient
    from phofo_sim.physics.optomechanics.g0 import electro_optic_change, permittivity_change
    from phofo_sim.solve.eigen.modes import integrate

    p33, r33 = 0.1, 2e-12
    p = np.zeros((6, 6))
    p[2, 2] = p33
    r = np.zeros((6, 3))
    r[2, 2] = r33
    material = plate_material(photoelastic=p, electro_optic=r)
    model = plate(False, material)
    modes = mechanics.solve(model, near=F0, n_modes=1, symmetry=SYMMETRIC, order=3, quiet=True)
    piezo.potentials(modes, piezo.Electrodes(outer="insulating"), quiet=True)
    mode, field = modes[0], CF((0, 0, 1))
    pe = integrate(
        field * (permittivity_change(material, displacement_gradient(mode.field.components)) * field),
        model.mesh,
        order=6,
    )
    eo = integrate(field * (electro_optic_change(material, mode.potential) * field), model.mesh, order=6)
    assert eo / pe == pytest.approx(-r33 * E[2, 2] / (EPS0 * EPS[2, 2] * p33), rel=1e-6)


# --------------------------------------------------------------------------------------------- Bloch bands


def test_a_stiffened_shear_wave_in_a_bloch_cell():
    """A shear wave along x polarized along c (z) in AlN: c44 + e15²/ε11, from a periodic cell at one wavevector."""
    from netgen.occ import Y, Z

    from phofo_sim.geom import primitives as P

    a = 0.5
    shape = P.box((-a / 2, 0, 0), (a / 2, 0.1, 0.1)).mat("aln")
    P.name_outside_faces(shape, mirrors=("y", "z"), periodic={"x": a})
    shape.faces.Max(Y).name = "sym_y"
    shape.faces.Max(Z).name = "sym_z"
    structure = ps.Structure(shape, {"aln": plate_material()}, mirrors=("y", "z"), periodic={"x": a},
                             nominal={"mechanics": 6e9}, name="shear cell")  # fmt: skip
    model = structure.mesh("smoke", quiet=True)
    k = 0.5 * np.pi / a
    stiffened = np.sqrt((C[3, 3] + E[0, 4] ** 2 / (EPS0 * EPS[0, 0])) / RHO) * k * 1e6 / (2 * np.pi)
    plain = np.sqrt(C[3, 3] / RHO) * k * 1e6 / (2 * np.pi)
    cls = {"y": "symmetric", "z": "antisymmetric"}
    for coupled, expected in ((False, plain), (True, stiffened)):
        bands = ps.bloch.solve(model, k=[(k, 0, 0)], physics="mechanics", symmetry=cls, window=(0.7 * plain, 1.3 * plain),
                               order=3, quiet=True, piezoelectric=coupled)  # fmt: skip
        assert bands.all_frequencies()[0] == pytest.approx([expected], rel=1e-6)


def test_the_exact_solvers_find_the_rayleigh_and_the_rayleigh_lamb_waves():
    """surface_waves.half_space_speed on an isotropic solid: the root of Rayleigh's equation
    (2 - ξ²)² = 4 √(1 - ξ² η²) √(1 - ξ²), ξ = v / v_t, η = v_t / v_l.

    plate_waves.plate_speeds on an isotropic plate of thickness h = 2d: the roots of the Rayleigh-Lamb equations
    (k² - q²)² cos(pd) sin(qd) + 4k²pq sin(pd) cos(qd) = 0 (symmetric) and the same with sin and cos swapped
    (antisymmetric), p² = ω²/v_l² - k², q² = ω²/v_t² - k²."""
    from scipy.optimize import brentq

    from phofo_sim.benchmarks.surface_waves import half_space_speed

    solid = GaAs(stiffness="isotropic", piezoelectric=None)
    c = solid.stiffness
    vt, vl = np.sqrt(c[3, 3] / solid.density), np.sqrt(c[0, 0] / solid.density)
    eta = vt / vl
    xi = brentq(lambda x: (2 - x**2) ** 2 - 4 * np.sqrt(1 - x**2 * eta**2) * np.sqrt(1 - x**2), 0.5, 0.999)
    for surface in ("open", "shorted"):
        assert half_space_speed(solid, surface) == pytest.approx(xi * vt, rel=1e-10)

    from phofo_sim.benchmarks.plate_waves import plate_speeds

    kh, d = 1.0, 0.5

    def rayleigh_lamb(v, symmetric):
        p, q = np.sqrt(complex(v**2 / vl**2 - 1)), np.sqrt(complex(v**2 / vt**2 - 1))  # k = 1
        cp, sp, cq, sq = np.cos(p * d), np.sin(p * d), np.cos(q * d), np.sin(q * d)
        if symmetric:
            return ((1 - q**2) ** 2 * cp * sq / q + 4 * p * sp * cq).real  # real for real v: f / q
        return ((1 - q**2) ** 2 * sp / p * cq + 4 * q * cp * sq).real  # f / p

    exact = []
    for symmetric in (True, False):
        speeds = np.linspace(200.0, 3 * vl, 3000)
        values = [rayleigh_lamb(v, symmetric) for v in speeds]
        for i in np.flatnonzero(np.diff(np.sign(values)) != 0):
            exact.append(brentq(rayleigh_lamb, speeds[i], speeds[i + 1], args=(symmetric,), xtol=1e-12))
    exact = np.sort(exact)[:4]
    for surface in ("open", "shorted"):
        assert plate_speeds(solid, kh, surface, n_modes=4) == pytest.approx(exact, rel=1e-9)


# --------------------------------------------------------------------------------------------- static


@pytest.fixture(scope="module")
def free_block():
    """An eighth of a free 0.8 × 0.56 × 0.6 µm block: mirror planes at x, y, z = 0, the electrode on top. The z plane
    turns e's sign, so the potential is odd there (0 V, the image of the top electrode at the opposite voltage)."""
    from netgen.occ import Box, OCCGeometry, Pnt, X, Y, Z
    from ngsolve import Mesh

    box = Box(Pnt(0, 0, 0), Pnt(0.4, 0.28, 0.3)).mat("plate")
    for face in box.faces:
        face.name = "free"
    box.faces.Min(X).name, box.faces.Min(Y).name, box.faces.Min(Z).name = "sym_x", "sym_y", "sym_z"
    box.faces.Max(Z).name = "electrode_top"
    mesh = Mesh(OCCGeometry(box).GenerateMesh(maxh=0.15))
    return ps.Model.from_mesh(mesh, {"plate": plate_material()}, mirrors=("x", "y", "z"), nominal={"mechanics": 6e9})


def test_a_free_block_under_a_voltage_and_as_a_sensor(free_block):
    """Free, the stress vanishes: S = c⁻¹ eᵀ E for the uniform E = -V/H, u = S x exactly (linear), Q = -D_z A.

    The top electrode floating, a pressure on it: D_z = 0 inside, T = (0, 0, -p, 0, 0, 0) = c S - eᵀE, so the
    open-circuit voltage is -E_z H with E_z from the 7 × 7 system."""
    top = piezo.Electrodes({"top": ["electrode_top"]}, outer="insulating")
    response = piezo.static(free_block, top, voltages={"top": 10.0}, parities={"z": "odd"}, order=2)
    field = np.array([0.0, 0.0, -10.0 / 0.3e-6])
    strain = np.linalg.solve(C, E.T @ field)
    for point in [(0.3, 0.2, 0.25), (0.1, 0.05, 0.1)]:
        u, phi = response.at(*point)
        assert u == pytest.approx(strain[:3] * point, rel=1e-9, abs=1e-15)
        assert phi == pytest.approx(10.0 * point[2] / 0.3, rel=1e-9)
    displacement_field = E @ strain + EPS0 * EPS @ field
    assert response.charge["top"] == pytest.approx(-displacement_field[2] * 0.8e-6 * 0.56e-6, rel=1e-9)

    floating = piezo.Electrodes({"top": ["electrode_top"]}, connection="floating", outer="insulating")
    pressure = 1e6  # Pa
    response = piezo.static(
        free_block, floating, tractions={"electrode_top": (0.0, 0.0, -pressure)}, parities={"z": "odd"}, order=2
    )
    system = np.zeros((7, 7))  # unknowns S (6) and E_z; rows: T = c S - e_z E_z (6) and D_z = e_z S + ε33 E_z = 0
    system[:6, :6], system[:6, 6] = C, -E[2]
    system[6, :6], system[6, 6] = E[2], EPS0 * EPS[2, 2]
    stress = np.array([0, 0, -pressure, 0, 0, 0, 0.0])
    solution = np.linalg.solve(system, stress)
    assert response.voltage["top"] == pytest.approx(-solution[6] * 0.3e-6, rel=1e-8)
    u, _ = response.at(0.3, 0.2, 0.25)
    assert u == pytest.approx(solution[:3] * (0.3, 0.2, 0.25), rel=1e-8)


def test_a_floating_electrode_cut_by_an_odd_plane_is_at_zero(electroded_plate):
    """Where the potential is odd across x, the electrodes (cut by that plane) are their own images at the opposite
    voltage: at 0 V, with zero net charge. Floating and grounded then give the same modes."""
    odd = {"x": "antisymmetric", "y": "symmetric"}  # e is even under x: the potential is odd with these modes
    grounded = mechanics.solve(electroded_plate, near=FP, n_modes=2, symmetry=odd, order=2, quiet=True,
                               piezoelectric=ELECTRODES)  # fmt: skip
    floating = mechanics.solve(electroded_plate, near=FP, n_modes=2, symmetry=odd, order=2, quiet=True,
                               piezoelectric=ELECTRODES.with_connection({"top": "floating"}))  # fmt: skip
    assert floating.frequencies.real == pytest.approx(grounded.frequencies.real, rel=1e-10)


def test_the_circuit_of_a_terminal_cut_by_an_odd_plane_is_its_admittance(free_block):
    """The block's top electrode, its image across z = 0 at the opposite voltage: per terminal volt, C0 = C_ii and the
    mode's C_m give the admittance of the coupled solve near the mode (the other modes' share is below 1%)."""
    top = piezo.Electrodes({"top": ["electrode_top"]}, outer="insulating")
    odd = {"z": "odd"}
    c = piezo.capacitance(free_block, top, parities=odd, order=2)
    assert c.port_factor == 0.5 and c.port_capacitance("top") == pytest.approx(c.matrix[0, 0] / 2)
    symmetry = {"x": "symmetric", "y": "symmetric", "z": "symmetric"}  # e turns its sign at z: φ odd there
    assert piezo.mode_parities(free_block, symmetry) == {"x": "even", "y": "even", "z": "odd"}
    modes = mechanics.solve(free_block, near=7.6e9, n_modes=1, symmetry=symmetry, order=2, quiet=True,
                            piezoelectric=top)  # fmt: skip
    branches = piezo.transduction(modes, c)
    f = modes[0].frequency.real * np.array([0.999, 1.001])
    lumped = piezo.lumped_circuit(c, branches).admittance(f)[:, 0, 0]
    full = piezo.admittance(free_block, top, "top", f, parities=odd, order=2, quiet=True).values
    assert lumped == pytest.approx(full, rel=1e-2)
    row = branches[0]
    port = branches.coupling(0, 10 * c.port_capacitance(), port=True)
    assert port == pytest.approx(branches.coupling(0, 10 * c.matrix[0, 0]), rel=1e-12)  # k² and g in either volt
    assert row.k2 > 0.01


def test_a_held_region_does_not_change_the_static_response():
    """The tractions and the forms are divided by one reference density, whatever the density of a held region."""
    from netgen.occ import Box, Glue, OCCGeometry, Pnt, X, Y, Z
    from ngsolve import Mesh

    from phofo_sim.materials import Isotropic

    plate = Box(Pnt(0, 0, 0.3), Pnt(0.4, 0.28, 0.6)).mat("plate")
    anchor = Box(Pnt(0, 0, 0), Pnt(0.4, 0.28, 0.3)).mat("anchor")  # "anchor" < "plate": the first solid by name
    for face in [*plate.faces, *anchor.faces]:
        face.name = "free"
    for solid in (plate, anchor):
        solid.faces.Min(X).name, solid.faces.Min(Y).name = "sym_x", "sym_y"
    plate.faces.Max(Z).name = "electrode_top"
    plate.faces.Min(Z).name = "held"
    mesh = Mesh(OCCGeometry(Glue([plate, anchor])).GenerateMesh(maxh=0.15))
    voltages = []
    for density in (2000.0, 8000.0):
        held = Isotropic("held", n=1.0, E=100e9, nu=0.3, rho=density, dielectric=5.0)
        model = ps.Model.from_mesh(mesh, {"plate": plate_material(), "anchor": held}, mirrors=("x", "y"),
                                   nominal={"mechanics": 6e9})  # fmt: skip
        model.structure.held = ("anchor",)
        floating = piezo.Electrodes({"top": ["electrode_top"]}, connection="floating", outer="insulating")
        response = piezo.static(model, floating, tractions={"electrode_top": (0.0, 0.0, -1e6)}, order=2)
        voltages.append(response.voltage["top"])
    assert voltages[0] != 0 and voltages[1] == pytest.approx(voltages[0], rel=1e-9)
