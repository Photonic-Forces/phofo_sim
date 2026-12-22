"""CouplingTable: g0 of pairs of optical and mechanical modes (optomechanics.g0)."""

from __future__ import annotations

from typing import TYPE_CHECKING

import numpy as np

from ..messages import ShowsTable, mesh_status_line
from ..units import FREQUENCY_UNITS, frequency_unit

if TYPE_CHECKING:
    from collections.abc import Iterable, Mapping
    from typing import Any

    from ..mesh.report import MeshReport


def khz(g: complex) -> float:
    """The size of a coupling rate over 2π, in kHz.

    Parameters
    ----------
    g : complex
        A coupling rate, in rad/s.

    Returns
    -------
    float
        ``|g| / 2π`` in kHz.
    """
    return abs(g) / (2 * np.pi) / 1e3


class CouplingTable(ShowsTable):
    """One row per pair of an optical and a mechanical mode.

    Each row is a dict: ``optical``, ``mechanical`` (the mode numbers), ``optical_frequency``,
    ``mechanical_frequency`` (Hz, complex), ``g_mb``, ``g_pe`` (rad/s, complex: their phase is arbitrary, their
    relative sign is not), ``g_eo`` (the electro-optic term of a piezoelectric crystal, 0 elsewhere; its column is
    shown when a row has one), ``g_mb_surface`` (the moving-boundary term from the surface formula, a check),
    ``effective_mass`` (kg, for ``max |u| = 1`` over the full structure), ``x_zpf`` (m, of the point that moves
    most) and ``symmetry_factor`` (0 for a mechanical mode antisymmetric about a mirror plane, whose g0 is then 0).
    g0 does not depend on the mass convention.

    A table of ``g0(..., dissipative=True)`` (``table.dissipative``) has in each row also ``g_mb_qnm``,
    ``g_pe_qnm``, ``g_mb_surface_qnm`` (complex g̃ = (dω̃/dx) x_zpf in rad/s, for the mechanical mode turned real),
    ``g_omega`` = Re g̃ and ``g_kappa`` = -2 Im g̃ of MB plus PE (rad/s: the dispersive and the dissipative
    coupling, dω/dx and dκ/dx times x_zpf, signed) and ``mechanical_phase_residual``; its text adds the columns
    g_ω and g_κ.

    ``table.g0(row)`` etc. give g/2π in Hz; ``table.table()`` shows the rows in kHz with the mesh status above
    them. It works like a list of its rows: ``table[0]`` is the first row, ``len(table)`` the number of rows.

    Parameters
    ----------
    rows : iterable of dict
        The rows, one per pair of modes.
    mesh_report : MeshReport, optional
        The mesh report of the model the modes were solved on. Without it the table says "mesh: unknown".
    settings : dict, optional
        How g0 was computed, shown in the table's header: ``overlap_quadrature_order``,
        ``shape_quadrature_order`` and ``mass_factor``.
    """

    def __init__(
        self,
        rows: Iterable[dict[str, Any]],
        mesh_report: MeshReport | None = None,
        settings: dict[str, Any] | None = None,
    ) -> None:
        self.rows = list(rows)
        self.mesh_report = mesh_report
        self.settings = settings or {}

    def __len__(self) -> int:
        return len(self.rows)

    def __getitem__(self, index: int | slice) -> dict[str, Any] | list[dict[str, Any]]:
        return self.rows[index]

    @property
    def dissipative(self) -> bool:
        """Whether the rows hold the complex coupling (``g0(..., dissipative=True)``)."""
        return bool(self.rows) and all("g_kappa" in row for row in self.rows)

    @staticmethod
    def g0(row: Mapping[str, Any]) -> float:
        """The vacuum coupling rate of one row, moving-boundary, photoelastic and electro-optic terms together.

        Parameters
        ----------
        row : dict
            A row of the table.

        Returns
        -------
        float
            ``|g_MB + g_PE + g_EO| / 2π`` in Hz (g_EO is 0 but in a piezoelectric crystal).
        """
        return abs(row["g_mb"] + row["g_pe"] + row.get("g_eo", 0)) / (2 * np.pi)

    @staticmethod
    def same_sign(row: Mapping[str, Any]) -> bool:
        """Whether the moving-boundary and photoelastic terms of one row add.

        Parameters
        ----------
        row : dict
            A row of the table.

        Returns
        -------
        bool
            True if the MB and PE terms add, False if they partly cancel.
        """
        return bool((row["g_mb"] * np.conj(row["g_pe"])).real > 0)

    def table(self) -> str:
        """The rows as text, the rates over 2π in kHz, with the mesh status above them.

        Returns
        -------
        str
            The mesh status line, a line with the quadrature orders and the mass factor, a header, and a line per
            row: both frequencies, g0, its MB and PE terms and whether they have the same sign, the MB term from
            the surface formula, the effective mass (fg) and x_zpf (fm); the EO term when a row has one; for a
            dissipative table also g_ω and g_κ (signed), with a note when they leave out an EO term beside them. A
            last line names the mechanical modes whose g0 is 0 by symmetry, if any.
        """
        unit = frequency_unit([row["mechanical_frequency"] for row in self.rows], "mechanics")
        dissipative = self.dissipative
        electro_optic = any(row.get("g_eo", 0) != 0 for row in self.rows)
        lines = [
            mesh_status_line(self.mesh_report),
            f"g0/2π in kHz; quadrature orders {self.settings.get('overlap_quadrature_order')} (overlaps), "
            f"{self.settings.get('shape_quadrature_order')} (shape derivative); mass factor "
            f"{self.settings.get('mass_factor')}"
            + ("; g_ω, g_κ: dω/dx and dκ/dx times x_zpf, over 2π (quasinormal modes)" if dissipative else ""),
            f"  {'opt':>3} {'f (THz)':>9} {'mech':>4} {'f (' + unit + ')':>8} {'g0':>8} {'MB':>8} {'PE':>8} "
            f"{'signs':>9} {'MB surf.':>9} {'m_eff (fg)':>10} {'x_zpf (fm)':>10}"
            + (f" {'EO':>8}" if electro_optic else "")
            + (f" {'g_ω':>11} {'g_κ':>11}" if dissipative else ""),
        ]
        for row in self.rows:
            lines.append(
                f"  {row['optical']:>3} {row['optical_frequency'].real / 1e12:>9.3f} {row['mechanical']:>4} "
                f"{row['mechanical_frequency'].real / FREQUENCY_UNITS[unit]:>8.4f} {self.g0(row) / 1e3:>8.2f} "
                f"{khz(row['g_mb']):>8.2f} "
                f"{khz(row['g_pe']):>8.2f} {'same' if self.same_sign(row) else 'opposite':>9} "
                f"{khz(row['g_mb_surface']):>9.2f} {row['effective_mass'] * 1e18:>10.4g} {row['x_zpf'] * 1e15:>10.4g}"
                + (f" {khz(row.get('g_eo', 0)):>8.2f}" if electro_optic else "")
                + (
                    f" {row['g_omega'] / (2 * np.pi) / 1e3:>+11.3f} {row['g_kappa'] / (2 * np.pi) / 1e3:>+11.3f}"
                    if dissipative
                    else ""
                )
            )
        if dissipative and electro_optic:
            lines.append("  (g_ω and g_κ are of MB and PE alone: the EO term is in g0 and its own column only)")
        zero = sorted({row["mechanical"] for row in self.rows if row.get("symmetry_factor") == 0})
        if zero:
            lines.append(f"  (mechanical modes {zero} are antisymmetric about a mirror plane: g0 = 0 by symmetry)")
        return "\n".join(lines)
