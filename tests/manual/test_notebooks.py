"""The example notebooks are the manual, so they must keep running.

Each notebook is executed with its "parameters" cell replaced by quick settings (smoke mesh, few wavevectors,
small sweep grids), in a fresh kernel that finds this checkout of phofo_sim, from its own folder. Runs and sweeps
go to temporary folders; nothing is written back to the notebook. Minutes each (_3d_view is skipped without
pyvista), so not part of the default run:
    python -m pytest tests/manual/test_notebooks.py
    python -m pytest tests/manual/test_notebooks.py -k "not devices"      # the manual only
"""

import os
import tempfile
from pathlib import Path

import pytest

EXAMPLES = Path(__file__).resolve().parents[2] / "examples"


def runs():
    """A temporary folder for a notebook's runs, as the line that sets its RUNS."""
    return f"RUNS = {tempfile.mkdtemp(prefix='phofo_sim_notebook_runs_')!r}"


QUICK_PARAMETERS = {
    "01_nanobeam_unit_cell_bands.ipynb": 'PRESET = "smoke"\nSTEPS = 4',
    "02_nanobeam_cavity_modes_g0.ipynb": 'PRESET = "smoke"',
    "03_your_own_slab.ipynb": f'PRESET = "smoke"\n{runs()}',
    "04_mesh_convergence.ipynb": 'PRESET = "smoke"\nTOLERANCE = 1e-3\nFACTORS = (1.5,)',
    "05_your_own_shape.ipynb": 'PRESET = "smoke"\nSTEPS = 4',
    "06_design_sweeps.ipynb": "\n".join(
        [
            'PRESET = "smoke"',
            "ROWS = 4",
            "STEPS = 3",
            "CAVITY = 10.18e9",
            "PAD_WIDTHS = [0.148, 0.188]",
            "PAD_LENGTHS = [0.103, 0.113]",
            "OPTICAL_HOLES = 6",
            'NOTCH_GRID = {"notch": [3.0, 10.0], "notch_width": [0.217]}',
            "TARGET = 1.2",
            runs(),
        ]
    ),
    "07_from_fabrication.ipynb": "\n".join(
        [
            'PRESET = "smoke"',
            'FAB_JSON = "data/YF_gapsweep_sepsweep_plus1tethdisp.json"',
            "DEVICE = 3",
            'GDS = "data/YF4_single_device.gds"',
            runs(),
        ]
    ),
    "08_simulation_computer.ipynb": f'PRESET = "smoke"\n{runs()}',
    "09_driven_and_ports.ipynb": 'PRESET = "smoke"\nSAMPLES = 13\nCAVITY_SAMPLES = 7\nRUN_CAVITY = True',
    "10_gratings_and_metasurfaces.ipynb": 'PRESET = "smoke"\nORDER = 2\nANGLES = (30, 50)\nWAVELENGTHS = (1.2, 1.33)'
    "\nRADII = (0.2, 0.24)",
    "11_dissipative_coupling.ipynb": 'PRESET = "smoke"\nGAPS = [20, 150]\nDEVICE = False',
    "12_stress.ipynb": 'PRESET = "smoke"',
    "13_heat.ipynb": 'PRESET = "smoke"\nOPTICAL_HOLES = 8\nTETHERS = (-1.0,)\nPOWERS = [20e-6]\nDEFORMATION = False\n'
    "TOLERANCE = 1e-6",
    "14_heat_in_time.ipynb": 'LEVEL = "smoke"\nWIDTH = 0.19\nQUARTZ_K = 1.29\nSWITCHED = (3e9,)',
    "15_gold_nanoparticles.ipynb": 'LEVEL = "smoke"\nWAVELENGTHS = (0.52,)\nCONDUCTANCES = (70e6,)',
    "16_plasmons.ipynb": 'ANTENNA = "smoke"\nFIXED = (0.92,)\nROD_WAVELENGTHS = (0.87, 0.92, 1.0)\nCELL_WAVELENGTHS = (1.5, 1.62)',
    "17_piezoelectricity.ipynb": 'CUBE = "smoke"\nWAVES = "smoke"\nKH = (1.5,)\nIDT = "smoke"',
    "18_transducers.ipynb": 'BOX = "smoke"\nVACUUM = 0.25\nOMC = "smoke"',
    "devices/zipper.ipynb": "\n".join(
        [
            'PRESET = "smoke"',
            'FAB_JSON = "../data/YF_gapsweep_sepsweep_plus1tethdisp.json"',
            "DEVICE = 3",
            "OPTICAL_HOLES = 8",
            runs(),
        ]
    ),
    "devices/sliced_nanobeam.ipynb": 'PRESET = "smoke"\nNOTCHES = (0.0, 10.0)\nF_MAX = 7e6\nFILM_STRESS = 200e6\nTEETH_CUT = 3',
    "devices/snowflake_chole.ipynb": 'PRESET = "smoke"\nROWS = 4\nSTEPS = 3\nRUN_OPTICS = False\nRUN_CAVITY = False',
    "_3d_view.ipynb": f'PRESET = "smoke"\nOUTPUT = {tempfile.mkdtemp(prefix="phofo_sim_notebook_views_")!r}',
}
NEEDS = {"_3d_view.ipynb": "pyvista"}  # optional packages: without them the notebook is skipped


@pytest.mark.filterwarnings("ignore:Proactor event loop:RuntimeWarning")  # jupyter on Windows, harmless
@pytest.mark.parametrize("name", sorted(QUICK_PARAMETERS))
def test_notebook_runs(name, monkeypatch):
    nbformat = pytest.importorskip("nbformat")
    nbclient = pytest.importorskip("nbclient")
    if name in NEEDS:
        pytest.importorskip(NEEDS[name])
    notebook = nbformat.read(EXAMPLES / name, as_version=4)
    parameter_cells = [c for c in notebook.cells if "parameters" in c.get("metadata", {}).get("tags", [])]
    assert len(parameter_cells) == 1, "each notebook needs one cell tagged 'parameters'"
    parameter_cells[0].source = QUICK_PARAMETERS[name]
    package_root = str(Path(__file__).resolve().parents[2])
    monkeypatch.setenv("PYTHONPATH", os.pathsep.join([package_root, os.environ.get("PYTHONPATH", "")]))
    monkeypatch.setenv("MPLBACKEND", "Agg")
    client = nbclient.NotebookClient(
        notebook, timeout=1800, kernel_name="python3", resources={"metadata": {"path": str((EXAMPLES / name).parent)}}
    )
    client.execute()
    errors = [
        o
        for c in notebook.cells
        if c.cell_type == "code"
        for o in c.get("outputs", [])
        if o.get("output_type") == "error"
    ]
    assert not errors


def _assigned(source):
    """The names a cell of code assigns at its top level."""
    import ast

    names = set()
    for node in ast.parse(source).body:
        targets = node.targets if isinstance(node, ast.Assign) else [getattr(node, "target", None)]
        for target in targets:
            names |= {n.id for n in ast.walk(target) if isinstance(n, ast.Name)} if target is not None else set()
    return names


@pytest.mark.parametrize("name", sorted(QUICK_PARAMETERS))
def test_the_quick_settings_set_every_setting_of_the_notebook(name):
    """The quick settings replace the whole "parameters" cell, so they must set every name it sets (in seconds,
    without running the notebook)."""
    nbformat = pytest.importorskip("nbformat")
    notebook = nbformat.read(EXAMPLES / name, as_version=4)
    cell = next(c for c in notebook.cells if "parameters" in c.get("metadata", {}).get("tags", []))
    missing = _assigned(cell.source) - _assigned(QUICK_PARAMETERS[name])
    assert not missing, f"{name}: the quick settings do not set {sorted(missing)}"


def test_every_notebook_is_tested():
    """A new notebook in examples/ needs its quick settings above."""
    found = {
        p.relative_to(EXAMPLES).as_posix() for p in EXAMPLES.rglob("*.ipynb") if ".ipynb_checkpoints" not in p.parts
    }
    assert found == set(QUICK_PARAMETERS)
