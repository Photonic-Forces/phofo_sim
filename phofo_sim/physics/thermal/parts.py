r"""The temperature's space: one H1 field over the thermal regions, or one per part where interfaces cut them.

An interface conductance G (W/(m² K)) on a named face between two thermal regions lets T jump there:

.. math::

    -k_1 \, \partial T_1 / \partial n_1 = G \, (T_1 - T_2) \quad \text{on the face}, \qquad
    \int G \, (T_1 - T_2)(v_1 - v_2) \, dS \ \text{in K}.

The interfaces cut the thermal regions into parts: regions joined by a face that is not an interface are one part.
T is then a compound space with one H1 space per part, each ``definedon`` the regions of its part, and the coupling
above joins them on the interface faces between two parts. Without interfaces it is the one H1 space as before, and
nothing changes.

How the parts read:

* in a region, the field is the component of the region's part (`on`);
* on an outside face (a convective or radiating one), each part's component is zero on the faces of the others, so
  a boundary term is the sum of its terms over the parts (`each`): checked on two blocks, where the integral of the
  sum over their free faces is that of each block's own;
* as one coefficient function, the sum of the components (`scalar`): the temperature in every region and on every
  outside face; on an interface face it is the sum of the two sides, not a temperature.

The interface faces need a name in the mesh, such as the surface of a particle in its medium (``sphere.faces.name =
"gold_water"`` before ``Glue``): Model.from_mesh lets internal faces have any name.
"""

from __future__ import annotations

from typing import TYPE_CHECKING, Any

import numpy as np
from ngsolve import BND, H1, BitArray, FESpace, GridFunction, ds
from ngsolve.comp import Region

from ..problem import wrap_periodic

if TYPE_CHECKING:
    from collections.abc import Iterable, Mapping, Sequence

    from ngsolve import CoefficientFunction, Mesh
    from numpy.typing import NDArray

    from ..problem import BlochCondition


class Parts:
    """The parts of the thermal regions between interfaces, and the space of T over them.

    Parameters
    ----------
    mesh : ngsolve.Mesh
        The mesh.
    regions : iterable of str
        The thermal regions.
    interfaces : dict of str to float, optional
        ``{boundary: G}``: the interface conductance G in W/(m² K) of named faces between two thermal regions.

    Attributes
    ----------
    regions : list of str
        The thermal regions.
    interfaces : dict of str to float
        The interface conductances, as ``{boundary: G}``.
    groups : list of list of str
        The regions of each part, sorted; one part without interfaces.
    sides : dict of str to list of (int, int, ngsolve.comp.Region)
        For each interface, the pairs of parts its faces lie between, with the faces between them.

    Raises
    ------
    ValueError
        If an interface's G is not above 0; if an interface names a face that does not lie between two thermal
        regions; or if the two sides of an interface face are joined elsewhere by a face that is not an interface (T
        could not jump there).
    """

    def __init__(self, mesh: Mesh, regions: Iterable[str], interfaces: Mapping[str, float] | None = None) -> None:
        self.mesh, self.regions = mesh, sorted(regions)
        self.interfaces = {name: float(g) for name, g in (interfaces or {}).items()}
        for name, g in self.interfaces.items():
            if not g > 0:
                raise ValueError(f"The interface {name!r} has G = {g:g}: an interface conductance is above 0.")
        names, thermal = list(mesh.GetMaterials()), set(self.regions)
        faces = []  # (index, name, region in, region out) of every face between two thermal regions
        for index in range(mesh.ngmesh.GetNFaceDescriptors()):
            face = mesh.ngmesh.FaceDescriptor(index + 1)
            sides = [names[d - 1] if d > 0 else None for d in (face.domin, face.domout)]
            if face.bcname in self.interfaces and not all(side in thermal for side in sides):
                raise ValueError(
                    f"The interface {face.bcname!r} has a face between {sides[0]!r} and {sides[1]!r}: an interface "
                    f"lies between two thermal regions ({self.regions})."
                )
            if all(side in thermal for side in sides) and sides[0] != sides[1]:
                faces.append((index, face.bcname, *sides))
        parent = {region: region for region in self.regions}

        def root(region):
            while parent[region] != region:
                region = parent[region]
            return region

        for _, name, inside, outside in faces:
            if name not in self.interfaces:
                parent[root(inside)] = root(outside)
        grouped: dict[str, list[str]] = {}
        for region in self.regions:  # sorted, so each group is sorted and the groups go by their first region
            grouped.setdefault(root(region), []).append(region)
        self.groups = sorted(grouped.values())
        self._index = {region: i for i, group in enumerate(self.groups) for region in group}
        pairs: dict[str, dict[tuple[int, int], list[int]]] = {name: {} for name in self.interfaces}
        for index, name, inside, outside in faces:
            if name not in self.interfaces:
                continue
            i, j = self._index[inside], self._index[outside]
            if i == j:
                raise ValueError(
                    f"The interface {name!r} lies between {inside!r} and {outside!r}, which other faces join: T cannot "
                    f"jump across it. Name every face between the two sides as the interface."
                )
            pairs[name].setdefault((min(i, j), max(i, j)), []).append(index)
        self.sides = {}
        for name, by_pair in pairs.items():
            self.sides[name] = []
            for (i, j), indices in sorted(by_pair.items()):
                mask = BitArray(len(mesh.GetBoundaries()))
                mask.Clear()
                for index in indices:
                    mask.Set(index)
                self.sides[name].append((i, j, Region(mesh, BND, mask)))

    @property
    def single(self) -> bool:
        """True if T is one H1 space: no interfaces."""
        return not self.interfaces

    def part(self, region: str) -> int:
        """The number of the part a thermal region is in.

        Parameters
        ----------
        region : str
            A thermal region.

        Returns
        -------
        int
            Its index into `groups`.
        """
        return self._index[region]

    def space(
        self, order: int, fixed: Sequence[str] = (), bloch: BlochCondition | None = None, complex: bool = True
    ) -> FESpace:
        """The space of T: H1 on the thermal regions, or a compound of one H1 space per part.

        Parameters
        ----------
        order : int
            The element order.
        fixed : sequence of str, default ()
            The boundaries with T = 0 (Dirichlet).
        bloch : BlochCondition, optional
            The periodic faces of a cell.
        complex : bool, default True
            A complex space (for K - iΩC); False for the real one of a rise.

        Returns
        -------
        ngsolve.FESpace
            The space.
        """
        mesh, dirichlet = self.mesh, "|".join(fixed)

        def h1(regions):
            where = mesh.Materials("|".join(regions))
            return wrap_periodic(H1(mesh, order=order, complex=complex, definedon=where, dirichlet=dirichlet), bloch)

        if self.single:
            return h1(self.regions)
        return FESpace([h1(group) for group in self.groups])

    def on(self, field: Any, region: str) -> Any:
        """The field in a region: its part's component.

        Parameters
        ----------
        field : ngsolve.GridFunction, trial or test function, or tuple of them
            A field of `space`, or its trial or test function (a tuple for a compound space).

        region : str
            A thermal region.

        Returns
        -------
        ngsolve.GridFunction or ngsolve.comp.ProxyFunction
            The field itself without interfaces; its component in the region's part with them.
        """
        if self.single:
            return field
        if isinstance(field, GridFunction):
            return field.components[self._index[region]]
        return field[self._index[region]]

    def each(self, field: Any) -> list[Any]:
        """The components of a field, one per part: for terms on outside faces, summed over the parts.

        Parameters
        ----------
        field : ngsolve.GridFunction, trial or test function, or tuple of them
            A field of `space`, or its trial or test function.

        Returns
        -------
        list
            ``[field]`` without interfaces, the components with them.
        """
        if self.single:
            return [field]
        if isinstance(field, GridFunction):
            return list(field.components)
        return list(field)

    def scalar(self, field: GridFunction) -> CoefficientFunction:
        """The field as one coefficient function: the sum of its components.

        It is the temperature in every region and on every outside face; on an interface face it is the sum of
        the two sides.

        Parameters
        ----------
        field : ngsolve.GridFunction
            A field of `space`.

        Returns
        -------
        ngsolve.GridFunction or ngsolve.CoefficientFunction
            The field itself without interfaces.
        """
        if self.single:
            return field
        components = list(field.components)
        total = components[0]
        for component in components[1:]:
            total = total + component
        return total

    def coupling(self, u: Any, v: Any, scale: float = 1e-12, weight: Any = None) -> Any:
        """The interface term ∫ G (u_i - u_j)(v_i - v_j) dS over every interface, times `scale`.

        Parameters
        ----------
        u : trial function or ngsolve.GridFunction
            The trial function of `space`, or a field of it (for a residual).
        v : test function
            The test function of `space`.
        scale : float, default 1e-12
            The µm scaling of a face term.
        weight : ngsolve.CoefficientFunction, optional
            A factor on G: the stepper's γh (a Parameter), or ``Parameter(0)`` for a form that needs only the
            coupling's sparsity pattern.

        Returns
        -------
        ngsolve.comp.SumOfIntegrals or None
            The term to add to a form; None without interfaces.
        """
        terms = None
        us, vs = self.each(u), self.each(v)
        for name, sides in self.sides.items():
            g = self.interfaces[name] * scale
            g = g if weight is None else weight * g
            for i, j, faces in sides:
                term = g * (us[i] - us[j]) * (vs[i] - vs[j]) * ds(definedon=faces)
                terms = term if terms is None else terms + term
        return terms

    def vertices(self, space: FESpace) -> NDArray[np.intp]:
        """The DOF of the vertex values in `space`: the first ``mesh.nv`` DOF of each part's H1 space.

        Parameters
        ----------
        space : ngsolve.FESpace
            A space made by `space`.

        Returns
        -------
        ndarray of int
            The indices; a vertex outside a part holds 0 there.
        """
        nv = self.mesh.nv
        if self.single:
            return np.arange(nv)
        return np.concatenate([space.Range(i).start + np.arange(nv) for i in range(len(self.groups))])

    def describe(self) -> str:
        """The interfaces and parts, for the one-line description of a problem; '' without interfaces.

        Returns
        -------
        str
            The text.
        """
        if self.single:
            return ""
        return f", interfaces {self.interfaces} between parts {self.groups}"
