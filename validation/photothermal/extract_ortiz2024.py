"""The static-heating benchmark values of Ortiz et al., Phys. Rev. A 109, 023504 (2024), from the authors' data.

The paper is arXiv 2401.04557; the values are fitted from the authors' data set, Zenodo 10477620
(Data_Figs7_8.xlsx; the authors' script beside it defines the model). Download Data_Figs7_8.xlsx from
https://zenodo.org/records/10477620 (doi 10.5281/zenodo.10477620) and give its path on the command line.

Sheet "Figure 7" holds the points of Fig. 7: (a) the maximum thermal deformation of the cavity against its maximum
temperature, columns (A, B) silicon and (C, D) diamond, in K and nm; (b) the optical frequency against the maximum
temperature without deformation, columns (G, H) silicon and (I, J) diamond, in K and THz. Sheet "Figure 8" is empty.

numpy only (the sheet is read with zipfile); seconds. Prints to the console; the values are in
phofo_sim/benchmarks/BENCHMARK_DATA.md, "Ortiz et al." and references.toml [ortiz2024]. Run from the repository
root::

    python validation/photothermal/extract_ortiz2024.py path/to/Data_Figs7_8.xlsx
"""

import argparse
import re
import sys
import zipfile
from pathlib import Path

import numpy as np


def sheet_cells(path, sheet=1):
    """The numeric cells of one sheet of an .xlsx.

    Parameters
    ----------
    path : pathlib.Path
        The .xlsx file.
    sheet : int, default 1
        The sheet's number in the file (xl/worksheets/sheet<sheet>.xml).

    Returns
    -------
    dict of (str, int) to float
        {(column letter, row): value}; text cells are left out.
    """
    with zipfile.ZipFile(path) as archive:
        xml = archive.read(f"xl/worksheets/sheet{sheet}.xml").decode("utf-8")
    cells = {}
    for ref, attrs, body in re.findall(r'<c r="([A-Z]+\d+)"([^>]*?)(?<!/)>(.*?)</c>', xml, re.S):
        value = re.search(r"<v>(.*?)</v>", body)
        column, row = re.match(r"([A-Z]+)(\d+)", ref).groups()
        if value and 't="s"' not in attrs:
            cells[column, int(row)] = float(value.group(1))
    return cells


def series(cells, t_column, value_column):
    """(T, value) of the rows that have both.

    Parameters
    ----------
    cells : dict of (str, int) to float
        The cells of a sheet (`sheet_cells`).
    t_column : str
        The column letter of the temperatures.
    value_column : str
        The column letter of the values.

    Returns
    -------
    t : ndarray of float
        The temperatures, from row 4 on, in row order.
    values : ndarray of float
        The values of the same rows.
    """
    rows = sorted(r for column, r in cells if column == value_column and (t_column, r) in cells and r >= 4)
    return np.array([cells[t_column, r] for r in rows]), np.array([cells[value_column, r] for r in rows])


def fit(t, y):
    """A straight-line fit.

    Parameters
    ----------
    t : ndarray of float
        The temperatures, in K.
    y : ndarray of float
        The values.

    Returns
    -------
    slope : float
        The slope, per K.
    offset : float
        The value at t = 0.
    rms : float
        The root-mean-square residual of the fit.
    """
    slope, offset = np.polyfit(t, y, 1)
    return slope, offset, np.sqrt(np.mean((np.polyval((slope, offset), t) - y) ** 2))


def main(path):
    """Fit Fig. 7's deformation and optical frequency against temperature and print them beside the paper's values.

    Parameters
    ----------
    path : pathlib.Path
        The Data_Figs7_8.xlsx file.
    """
    cells = sheet_cells(path)
    print(f"source: {path}")
    deformation = {"silicon": series(cells, "A", "B"), "diamond": series(cells, "C", "D")}
    for name, paper in (("silicon", 2.59e11), ("diamond", 9.07e10)):
        t, u = deformation[name]
        slope, offset, rms = fit(t, u * 1e-9)
        print(
            f"{name}: deformation {slope * 1e12:.3f} pm/K (paper 1/{paper:.3g} K/m = {1e12 / paper:.3f} pm/K), "
            f"zero at {-offset / slope:.1f} K, rms {rms * 1e12:.2f} pm, {len(t)} points"
        )
    optics = {"silicon": series(cells, "G", "H"), "diamond": series(cells, "I", "J")}
    for name, paper in (("silicon", -4.40e10), ("diamond", -3.95e9)):
        t, f = optics[name]
        slope, offset, rms = fit(t, f * 1e12)
        print(
            f"{name}: optical {slope / 1e9:.3f} GHz/K = {2 * np.pi * slope:.3e} rad/(s K) (paper {paper:.3g} 'Hz/K'), "
            f"{np.polyval((slope, offset), 293.15) / 1e12:.3f} THz at 293.15 K, rms {rms / 1e6:.1f} MHz, {len(t)} points"
        )


if __name__ == "__main__":
    sys.stdout.reconfigure(encoding="utf-8")
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("xlsx", type=Path, help="Data_Figs7_8.xlsx of Zenodo record 10477620")
    main(parser.parse_args().xlsx)
