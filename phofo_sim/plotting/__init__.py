"""Pictures: cuts through a mesh and through the fields of modes, and 3D views of both::

    model.show_mesh()        the mesh, coloured by element size                      (mesh.py, show_mesh)
    model.show_geometry()    the same cuts coloured by material, with PML and ports  (mesh.py, show_geometry)
    modes.plot()             the field of each mode in planes                        (modes.py, plot_modes)
    modes.animate()          a mode in motion in those planes                        (modes.py, animate_modes)
    plot_mode_volume(v)      Re and Im of 1/Ṽ, the complex mode volume, in planes    (volume.py)
    view3d.show_mesh(model), view3d.plot_mode(...), view3d.animate(...)              (view3d.py, needs pyvista)
    view3d.plot_release(released), view3d.save_html(plotter, "view.html")            (a view as a page to share)

.. For readers of the code; the site lists these itself.

    Where things are, each file building on the ones above it:

        style.py    the common look: tick marks, font sizes, the scale bar, the mesh status under every title
        cuts.py     a mesh cut by a plane: polygons through the elements, segments through the material boundaries
        mesh.py     show_mesh and show_geometry
        modes.py    field_cut (the field of a mode in a plane, as data), plot_modes, animate_modes
        volume.py   plot_mode_volume: maps of 1/Ṽ of optics.ModeVolume
        view3d.py   3D views of a mesh and of a mode, to rotate and zoom (a prototype, with PyVista)

The band diagram is drawn by the result itself (results/bands.py), with the look of style.py.
"""

from . import view3d
from .mesh import feature_kinds, show_geometry, show_mesh
from .modes import animate_modes, field_cut, plot_modes
from .style import draw_scale_bar, inward_ticks, mesh_status
from .volume import plot_mode_volume

__all__ = [
    "animate_modes",
    "draw_scale_bar",
    "feature_kinds",
    "field_cut",
    "inward_ticks",
    "mesh_status",
    "plot_mode_volume",
    "plot_modes",
    "show_geometry",
    "show_mesh",
    "view3d",
]
