"""The photothermal benchmark values of Primo et al., APL Photonics 6, 086101 (2021), from the authors' data.

The paper is doi 10.1063/5.0055201; the values are recomputed from the authors' data set, Zenodo 5076558
(doi 10.5281/zenodo.5076558).

Download the zips (Fig1, Fig2, Fig3, FigS1 and the README) from https://zenodo.org/records/5076558 into one
folder and give that folder on the command line; the script reads them without unpacking. All files are
exports of a 2D axisymmetric model.

1. Fig2/Thermal_mode_analysis_{1st,2nd,3rd}.txt and RP_1st.txt: the photothermal force per photon of the 230, 604
   and 981 MHz mechanical modes, total and volume/surface, summed over the first 200 of the thermal modes (as the
   paper's Fig_2_plot_data.ipynb does), with kappa_abs = 0.673698 kappa_i, kappa_i = 9e9 /s, kappa_e = 3e9 /s,
   omega_l / 2pi = 193 THz; the thermal times, the Im/Re of each mode's contribution, the convergence with the
   number of modes, and hbar G_x of the 230 MHz mode.
2. ``Fig1/*.txt``: the static thermal displacement along r at half the disk's thickness, from the fully coupled
   thermoelastic model, from the photothermal force (volume + surface), and from the volume force alone, at r = 5 um.
3. FigS1/Fig_S1_PTh.txt: the force of the 230 MHz mode with the heat deposited in a surface layer, per layer
   thickness.

Column 6 of the thermal tables is R_th,k Lambda_k chi_k / tau_k (s/m), the contribution of mode k per unit
hbar omega_l kappa_abs; column 8 the same with the volume force's Lambda (Lambda_th_grad).

numpy only; seconds. Prints to the console; the values are in phofo_sim/benchmarks/BENCHMARK_DATA.md,
"Primo et al., APL Photonics 6, 086101 (2021)" and references.toml [primo2021]. Run from the repository root::

    python validation/photothermal/extract_primo2021.py path/to/primo2021_zips
"""

import argparse
import io
import sys
import zipfile
from pathlib import Path

import numpy as np

HBAR = 1.05e-34  # as in the paper's notebook
OMEGA_L = 2 * np.pi * 193e12
KAPPA_I, KAPPA_E = 9e9, 3e9
KAPPA_ABS = 0.673698 * KAPPA_I
N_SUM = 200


def rows(folder, zip_name, member):
    """The rows of a text export inside one of the zips, without unpacking it.

    Parameters
    ----------
    folder : pathlib.Path
        The folder with the zips.
    zip_name : str
        The zip, e.g. "Fig2.zip".
    member : str
        The file in the zip, e.g. "Fig2/RP_1st.txt".

    Returns
    -------
    list of list of str
        The whitespace-separated fields of each line; empty lines and lines starting with % are left out.
    """
    with zipfile.ZipFile(folder / zip_name) as archive:
        text = io.TextIOWrapper(archive.open(member), encoding="utf-8").read()
    return [line.split() for line in text.splitlines() if line.strip() and not line.startswith("%")]


def complex_number(text):
    """A complex number as the exports write it.

    Parameters
    ----------
    text : str
        The number, with i as the imaginary unit (e.g. "1.2-3.4i").

    Returns
    -------
    complex
        The number.
    """
    return complex(text.replace("i", "j"))


def thermal_table(table, first=0):
    """The columns of a thermal-mode table.

    Parameters
    ----------
    table : list of list of str
        The rows of the table (`rows`).
    first : int, default 0
        The index of the eigenfrequency column; the others follow it.

    Returns
    -------
    lam : ndarray of float
        Lambda_k of each thermal mode, in N/K.
    tau : ndarray of float
        The thermal time tau_k of each mode, in s.
    r_th : ndarray of float
        R_th,k of each mode, in K/W.
    g_theta : ndarray of float
        G_theta,k of each mode, in 1/(s K).
    h : ndarray of complex
        The contribution of each mode per unit hbar omega_l kappa_abs, R_th,k Lambda_k chi_k / tau_k, in s/m.
    h_vol : ndarray of complex
        The same with the volume force's Lambda (Lambda_th_grad).
    """
    f = first
    lam = np.array([float(r[f + 1]) for r in table])
    tau = np.array([float(r[f + 2]) for r in table])
    r_th = np.array([float(r[f + 3]) for r in table])
    g_theta = np.array([float(r[f + 4]) for r in table])
    h = np.array([complex_number(r[f + 5]) for r in table])
    h_vol = np.array([complex_number(r[f + 7]) for r in table])
    return lam, tau, r_th, g_theta, h, h_vol


def fn(z):
    """A complex force as text in fN.

    Parameters
    ----------
    z : complex
        The force, in N.

    Returns
    -------
    str
        E.g. "+1.23-0.45i fN".
    """
    return f"{z.real * 1e15:+.2f}{z.imag * 1e15:+.2f}i fN"


def forces(folder):
    """Print part 1: the photothermal force per photon of Fig. 2, summed over the first N_SUM thermal modes.

    Parameters
    ----------
    folder : pathlib.Path
        The folder with the zips.
    """
    rp = rows(folder, "Fig2.zip", "Fig2/RP_1st.txt")[0]
    g0, m_eff, omega, x_zpf = map(float, rp[1:5])
    g_x = g0 / x_zpf
    print("1. Fig. 2: force per photon, first", N_SUM, "thermal modes")
    print(
        f"   230 MHz mode: f = {omega / 2 / np.pi / 1e6:.2f} MHz, g0/2pi = {g0 / 2 / np.pi / 1e3:.2f} kHz, "
        f"m_eff = {m_eff:.3e} kg, x_zpf = {x_zpf:.3e} m, hbar G_x = {HBAR * g_x * 1e15:.2f} fN"
    )
    print(
        f"   kappa/2pi = {(KAPPA_I + KAPPA_E) / 2 / np.pi / 1e9:.3f} GHz, kappa_abs/2pi = "
        f"{KAPPA_ABS / 2 / np.pi / 1e6:.0f} MHz"
    )
    for name in ("1st", "2nd", "3rd"):
        lam, tau, r_th, g_theta, h, h_vol = thermal_table(
            rows(folder, "Fig2.zip", f"Fig2/Thermal_mode_analysis_{name}.txt")
        )
        total = HBAR * OMEGA_L * KAPPA_ABS * np.cumsum(h)
        volume = HBAR * OMEGA_L * KAPPA_ABS * np.cumsum(h_vol)
        f_total, f_vol = total[N_SUM - 1], volume[N_SUM - 1]
        print(f"   {name} mechanical mode: {len(tau)} thermal modes in the file")
        print(f"     total {fn(f_total)}, volume {fn(f_vol)}, surface {fn(f_total - f_vol)}")
        if name != "1st":
            continue
        print(f"     tau_1..3 = {tau[0] * 1e6:.3f} us, {tau[1] * 1e9:.1f} ns, {tau[2] * 1e9:.1f} ns")
        print(
            f"     thermal mode 1: R_th = {r_th[0]:.4g} K/W, Lambda = {lam[0]:.4g} N/K, G_theta = {g_theta[0]:.4g} /(s K)"
        )
        for k in (1, 3, 50):
            print(
                f"     thermal mode {k}: Im/Re of its contribution = {h[k - 1].imag / h[k - 1].real:.3g} "
                f"(Omega tau_k = {omega * tau[k - 1]:.3g})"
            )
        for k in (1, 6, 40):
            print(
                f"     after {k:2d} modes: Im total / converged = {total[k - 1].imag / f_total.imag:.3f}, "
                f"Im volume / converged = {volume[k - 1].imag / f_vol.imag:.3f}"
            )
        print(f"     f_pt / hbar G_x = {f_total / (HBAR * g_x):.3f}")


def static(folder):
    """Print part 2: the static displacement of Fig. 1d at r = 5 µm, from the three models.

    Parameters
    ----------
    folder : pathlib.Path
        The folder with the zips.
    """
    print("2. Fig. 1d: static displacement along r at half the thickness, at r = 5 um (pm per kelvin, as plotted)")
    for label, stem in (("fully coupled", "Fully_coupled"), ("photothermal force", "PTh"), ("volume force", "PTh_vol")):
        values = []
        for component in ("u", "w"):
            table = np.array(rows(folder, "Fig1.zip", f"Fig1/{stem}_{component}.txt"), dtype=float)
            order = np.argsort(table[:, 0])
            values.append(np.interp(5e-6, table[order, 0], table[order, 1]))
        print(f"   {label:>19}: u_r = {values[0] * 1e12:+7.2f}, u_z = {values[1] * 1e12:+6.2f}")
    full = np.array(rows(folder, "Fig1.zip", "Fig1/Fully_coupled_u.txt"), dtype=float)[:, 1]
    pth = np.array(rows(folder, "Fig1.zip", "Fig1/PTh_u.txt"), dtype=float)[:, 1]
    print(
        f"   max |PTh - fully coupled| / max |fully coupled| along the line (u_r): {np.max(abs(pth - full)) / np.max(abs(full)):.1e}"
    )


def layers(folder):
    """Print part 3: the force of Fig. S1 for heat deposited in a surface layer, per layer thickness.

    Parameters
    ----------
    folder : pathlib.Path
        The folder with the zips.
    """
    table = rows(folder, "FigS1.zip", "FigS1/Fig_S1_PTh.txt")
    layer = np.array([float(r[0]) for r in table])
    print("3. Fig. S1: 230 MHz mode, heat in a surface layer of thickness d (sum over each layer's thermal modes)")
    for d in np.unique(layer):
        part = [r for r, x in zip(table, layer) if x == d]
        lam, tau, r_th, g_theta, h, h_vol = thermal_table(part, first=1)
        total = HBAR * OMEGA_L * KAPPA_ABS * np.sum(h)
        print(f"   d = {d * 1e9:5.1f} nm: {len(part)} modes, tau_1 = {tau[0] * 1e6:.3f} us, force {fn(total)}")
    rest = rows(folder, "FigS1.zip", "FigS1/Fig_S1_PTh_no_layer.txt")
    lam, tau, r_th, g_theta, h, h_vol = thermal_table(rest)
    print(
        f"   no layer (volume absorption): {len(rest)} modes, tau_1 = {tau[0] * 1e6:.3f} us, force "
        f"{fn(HBAR * OMEGA_L * KAPPA_ABS * np.sum(h))}"
    )


if __name__ == "__main__":
    sys.stdout.reconfigure(encoding="utf-8")
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("folder", type=Path, help="the folder with the zips of Zenodo record 5076558")
    folder = parser.parse_args().folder
    print(f"source: {folder}")
    forces(folder)
    static(folder)
    layers(folder)
