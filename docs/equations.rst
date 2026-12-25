FEM basics
==========

The method and the equations behind phofo_sim. Every equation here is solved with the finite-element method
(FEM), explained first on a string and then for a device. The later sections give the equations in the order of a
simulation, each with a link to the reference page that has the weak form, the boundary conditions, the units and
the choices made in the code. Those pages are the docstrings of the files that assemble the equations, so they stay
next to the code they describe. The papers and textbooks cited are listed at the end, under `References`_.

Every computation is one of three kinds:

- an **eigenproblem**, :math:`A x = \lambda M x`, for the optical, mechanical and thermal modes;
- a **linear solve**, :math:`(A - \lambda M) \, x = b`, for the response to a source, the release of a stress, or
  the temperature rise from absorbed light;
- an **integral over fields that are already solved**, for the coupling :math:`g_0`, a photothermal force, or the
  thermal shift of a mode.

Throughout, lengths are in µm, frequencies :math:`f` in Hz (not :math:`\omega = 2 \pi f`), material constants in
SI units, and the time dependence is :math:`e^{-i \omega t}`. A loss shows up as an imaginary part of the
frequency, and :math:`Q = \mathrm{Re} f / (2 \, |\mathrm{Im} f|)`. See :doc:`units <api/phofo_sim.units>`.


The method on a string
----------------------

A differential equation holds at every point, while a computer stores a finite list of numbers. The finite-element
method writes the unknown function as a sum of simple functions on a mesh, which turns the differential equation
into a matrix equation for the coefficients of that sum. A string is the simplest case that shows every step. For
the method in general, see [StrangFix2008]_ or, as a gentler introduction, [LarsonBengzon2013]_.

A string of length :math:`L`, held at both ends, vibrates in the modes of

.. math::

    -u''(x) = k^2 \, u(x), \qquad u(0) = u(L) = 0,

which are the sines with :math:`k_n = n \pi / L`.

**The weak form.** We multiply the equation by any function :math:`v` that is zero at the ends, integrate over the
string, and integrate the left side by parts. The boundary term :math:`u' v` vanishes at both ends, which leaves

.. math::

    \int_0^L u' \, v' \, dx = k^2 \int_0^L u \, v \, dx \qquad \text{for every } v.

Nothing has been approximated yet, since a function that satisfies this for every :math:`v` solves the original
equation. The weak form does ask less of :math:`u`, though. It contains one derivative where the equation has two,
so functions with kinks are allowed, and a function made of straight pieces is good enough.

**The mesh and the basis.** We cut the string into elements of length :math:`h`, with a node between each pair.
Every inner node :math:`j` gets a hat function :math:`\varphi_j`, which is 1 at its own node, 0 at every other
node, and linear in between. The sum

.. math::

    u(x) = \sum_j x_j \, \varphi_j(x)

is then the piecewise-linear function with the value :math:`x_j` at node :math:`j`. These coefficients are the
unknowns, a few numbers in place of a whole function.

.. figure:: figures/fem_string.svg
   :alt: The hat functions of a string cut into five elements, and its first mode as a sum of them.
   :width: 640

   A string of five elements. Above: the hat functions, one for each inner node. Below: the first mode, exact and
   as the sum of the hats with the coefficients :math:`x_1` to :math:`x_4`.

**The matrices.** We put the sum into the weak form and take each hat function in turn as :math:`v`. This gives one
equation per inner node, together :math:`A x = \lambda M x`, with :math:`\lambda = k^2`, :math:`x` the vector of
coefficients, and

.. math::

    A_{ij} = \int \varphi_j' \, \varphi_i' \, dx, \qquad M_{ij} = \int \varphi_j \, \varphi_i \, dx.

A hat overlaps only itself and its two neighbours, so each row has three entries. For the five elements of the
figure,

.. math::

    A = \frac{1}{h} \begin{pmatrix} 2 & -1 & & \\ -1 & 2 & -1 & \\ & -1 & 2 & -1 \\ & & -1 & 2 \end{pmatrix},
    \qquad
    M = \frac{h}{6} \begin{pmatrix} 4 & 1 & & \\ 1 & 4 & 1 & \\ & 1 & 4 & 1 \\ & & 1 & 4 \end{pmatrix}.

Whatever the equation, :math:`A` is called the stiffness matrix and :math:`M` the mass matrix.

**The answer.** The eigenvectors of these matrices are the exact sines, sampled at the nodes. The eigenvalues are
not exact,

.. math::

    \lambda_n = \frac{6}{h^2} \, \frac{1 - \cos k_n h}{2 + \cos k_n h}
              = k_n^2 \left( 1 + \frac{(k_n h)^2}{12} + \ldots \right),

and three properties of this result carry over to any device ([StrangFix2008]_, ch. 6):

- The error is set by :math:`k_n h`, the size of an element compared with the wavelength. The first mode in the
  figure has ten elements per wavelength, and its eigenvalue is 3.3% too high (its frequency 1.6%). The fourth mode
  has two and a half, and its eigenvalue is 44% too high.
- The error falls as a power of the element size, here :math:`h^2`, so halving the elements divides it by four.
- The computed frequencies lie above the exact ones, because a string restricted to straight pieces is stiffer than
  the real one.


From the string to a device
---------------------------

A device is solved in the same steps, with five differences.

The mesh consists of tetrahedra, made by Netgen [Schoberl1997]_, which can fill any shape. Their faces lie on the
interfaces between materials, and along a round hole the elements are curved, so that the hole stays round in the
mesh.

The basis functions are polynomials on each element (NGSolve [Schoberl2014]_), of order 2 unless a solve sets
another (the thin films use 3). The straight pieces of the string become curved ones, and the order :math:`p` and
the element size :math:`h` together set the accuracy.

The type of element depends on the field. The mechanical displacement and the temperature are continuous, and so
are their basis functions, like the hats. The electric field is not continuous. At a silicon surface its normal
component jumps by the ratio of the permittivities, a factor of 12, and only its tangential component is the same
on both sides. The optical solver therefore uses edge elements (Nédélec elements, the space H(curl)) [Nedelec1980]_,
whose unknowns belong to the edges and faces of the mesh and fix the tangential field there, leaving the normal
component free to jump. Continuous elements for the electric field would produce spurious modes ([Boffi2010]_,
[Monk2003]_).

Boundary conditions come in two kinds. Integration by parts leaves a term on the boundary, as at the ends of the
string. A condition that fixes the field there is imposed by removing the boundary unknowns, as for the held ends of
the string, a perfect electric conductor, a clamped surface or a fixed temperature. The other kind needs no work:
where no unknown is fixed, the weak form itself makes the other factor of the boundary term zero. Examples are a
free end of the string, a perfect magnetic conductor, a free surface and an insulated one. These are the natural
conditions. An interface between two materials inside the mesh needs no condition either.

The integrals over each element are computed numerically. For the optical and mechanical problems the quadrature
rule is of order :math:`2p + 2`, which keeps its error far below that of the mesh.

The matrices have up to millions of rows but stay sparse, since two basis functions overlap only when they share an
element.

For the optical problem the steps are as follows. We multiply the wave equation
:math:`\nabla \times \nabla \times E = k^2 \varepsilon E` by a test field :math:`v` and integrate by parts. The
field :math:`E` is a mode when, for every :math:`v`,

.. math::

    a(E, v) = k^2 \, m(E, v), \qquad \text{with} \quad
    a(E, v) &= \int (\nabla \times E) \cdot (\nabla \times v) \, dx, \\
    m(E, v) &= \int \varepsilon \, E \cdot v \, dx.

Writing the field as a sum of the basis functions of the mesh, :math:`E = \sum_j x_j \varphi_j`, and taking each
:math:`\varphi_i` in turn as the test field, we get :math:`A x = \lambda M x` with

.. math::

    A_{ij} = a(\varphi_j, \varphi_i), \qquad M_{ij} = m(\varphi_j, \varphi_i).

So :math:`A` and :math:`M` are the matrices of the two integrals, and :math:`x` holds the coefficients of the
field. In the reference, an integral labelled "A:" or "M:" stands for the matrix it gives in this way.

No complex conjugate appears in these integrals. With an absorbing layer the matrices are therefore complex
symmetric, :math:`A = A^T`, not Hermitian, and the modes are normalized to :math:`x^T M x = 1`
(:doc:`solve/eigen/modes.py <api/phofo_sim.solve.eigen.modes>`).


What sets the accuracy
----------------------

**Element size and order.** For a smooth field the error of a frequency falls as :math:`h^{2p}` [Boffi2010]_, so at
order 2, halving the elements divides the error by sixteen. In the :doc:`validation <validation>`, halving the
elements of an elastic box at order 3 lowered the error 67 times, against :math:`2^6 = 64` predicted. Where the
field is smooth, a higher order is the cheaper route to a small error.

**Geometry.** A 50 nm web between two holes, or the gap of a zipper, needs elements of its own size, regardless of
the wavelength. The mesh presets (:func:`phofo_sim.mesh.preset`) set the element sizes by region and by feature, and
the :doc:`mesh report <api/phofo_sim.mesh.report>` checks the resulting mesh against them.

**Sharp edges.** The :math:`h^{2p}` rule assumes a smooth field. At a sharp dielectric edge the electric field is
not smooth, and neither is the stress in an inner corner of a solid. The error falls more slowly there, so the mesh
has to be finer at such edges, or the corner drawn with the radius it has on the chip.

**Open boundaries.** A radiation :math:`Q` depends more on the absorbing layer than on the mesh. For the Mie sphere
of the validation, the layer has to be thick or strong enough, and the mesh hardly matters.

**Solver.** The eigensolver adds no error of this size, and every mode comes back with its residual.

To know the error of a result, refine the mesh and see what changes. Notebook 4 does this
(:doc:`tutorial/04_mesh_convergence`, :func:`~phofo_sim.convergence`), and the :doc:`validation <validation>` does
it for the benchmark devices, where the "smoke" preset is enough for 0.1% in the frequencies and about 0.5% in
:math:`g_0`.

**Cost.** The number of unknowns grows as :math:`1 / h^3`, and the memory of the factorization grows faster than
the number of unknowns. A mirror plane of the structure halves the model. Every mode is even or odd about the
plane, so each of the two classes can be solved on one half, with its own boundary condition on the plane. Three
mirror planes leave an eighth of the structure.


Optical modes
-------------

The electric field of a mode at frequency :math:`f`, in non-magnetic materials of relative permittivity
:math:`\varepsilon`, satisfies

.. math::

    \nabla \times \nabla \times E = k^2 \varepsilon E, \qquad k = 2 \pi f / c.

The eigenvalue is :math:`\lambda = k^2`, in µm⁻². Every outer boundary is a perfect electric conductor
(tangential :math:`E = 0`) or a perfect magnetic conductor (tangential :math:`H = 0`). On a mirror plane of the
structure, these two conditions select the two symmetry classes of modes.

- The weak form, the conditions and the elements: :doc:`optics/forms.py <api/phofo_sim.physics.optics.forms>`.
- The modes of a model: :func:`optics.solve <phofo_sim.optics.solve>`.
- The symmetry classes and their names: :doc:`model <api/phofo_sim.model>`.


Mechanical modes
----------------

The displacement :math:`u` of a mode at angular frequency :math:`\omega = 2 \pi f`, in solids of stiffness
:math:`C` and density :math:`\rho`, satisfies

.. math::

    -\nabla \cdot \sigma = \rho \, \omega^2 u, \qquad \sigma = C : S, \qquad
    S = \tfrac{1}{2} \left( \nabla u + \nabla u^T \right).

The eigenvalue is :math:`\lambda = \omega^2 / 10^{12}`, which is what the equation gives with lengths in µm and
constants in SI units. Only the solids carry unknowns. An outer boundary of a solid is symmetric (no normal
displacement), antisymmetric (no tangential displacement), clamped or free.

- The weak form and the four conditions: :doc:`mechanics/forms.py <api/phofo_sim.physics.mechanics.forms>`.
- Mirror planes that are not along the axes: :doc:`constraints <api/phofo_sim.mechanics.constraints>`.
- The modes of a model: :func:`mechanics.solve <phofo_sim.mechanics.solve>`.


Open boundaries
---------------

Light and mechanical waves leave a cavity, but the mesh has to end somewhere. A perfectly matched layer (PML)
[Berenger1994]_ absorbs whatever reaches it without reflection. Inside the layer the coordinates are continued into
the complex plane [ChewWeedon1994]_. Beyond the position :math:`x_0` where the layer starts,

.. math::

    x \; \to \; x + \alpha \, (x - x_0),

with an imaginary strength :math:`\alpha` (2i for optics and i for mechanics, unless a structure sets otherwise). An
outgoing wave :math:`e^{i k x}` then decays as :math:`e^{-k \, |\alpha| \, (x - x_0)}` inside the layer, and almost
nothing reaches the outer wall. A radial layer does the same in the distance from the origin.

The eigenfrequencies become complex. Their imaginary part is the rate at which the mode leaks, and gives the
radiation :math:`Q`.

- Where the layers are and how strong they are: :class:`~phofo_sim.PMLSpec`.

**The complex mode volume.** A leaky mode, :math:`\tilde\omega = \omega - i \kappa / 2`, grows far from the
cavity, so :math:`\int \varepsilon |E|^2` has no finite value. With the PML the unconjugated
:math:`N = \int \varepsilon \, E \cdot E \, dV` does, and gives the mode volume at a point :math:`r` for a dipole
along :math:`u` [Wu2021]_,

.. math::

    \tilde V(r, u) = \frac{N}{\varepsilon(r) \, [E(r) \cdot u]^2}, \qquad
    \Delta\tilde\omega = -\frac{\tilde\omega \, \alpha}{2 \tilde V(r, u)},

complex: :math:`\mathrm{Re} \tilde V` is the usual volume of a high-:math:`Q` mode, and the second formula is the
shift of the complex frequency by a small particle of polarizability :math:`\alpha` at :math:`r`. A dielectric
particle lowers :math:`\omega`, and raises or lowers :math:`\kappa` as the sign of
:math:`\mathrm{Im}(1/\tilde V)` says [Cognee2019]_.

- Ṽ at points and in planes, and the shift: :doc:`optics.mode_volume <api/phofo_sim.optics.mode_volume>`,
  :class:`optics.ModeVolume <phofo_sim.optics.ModeVolume>`.


Periodic cells
--------------

A mirror cell of a nanobeam, or a unit cell of a 2D crystal, stands for the infinite crystal. At each wavevector
:math:`k` the field is Bloch-periodic,

.. math::

    u(r + T) = e^{i k \cdot T} \, u(r)

for every lattice vector :math:`T`, with :math:`u` the electric field or the displacement. The equations are the
optical and mechanical ones above, with this condition on the periodic faces, and the matrices are then Hermitian.
Solving at a list of wavevectors gives the bands [Joannopoulos2008]_.

- The bands and the paths through the Brillouin zone: :doc:`bloch <api/phofo_sim.bloch>`,
  :func:`bloch.solve <phofo_sim.bloch.solve>`.


Stress
------

**Release.** A film lies on its substrate with a uniform stress :math:`\sigma_0`. Etching a structure free creates
free surfaces, and the structure deforms by :math:`u_s` until the stress

.. math::

    \sigma = \sigma_0 + C : S(u_s)

exerts no traction on any of them. That is one linear solve. A temperature rise :math:`T` in a solid with expansion
coefficient :math:`\alpha` is the same problem with :math:`\sigma_0 = -C : (\alpha T I)`. Where the released
structure bends or buckles, a stiffened or a geometrically nonlinear release is used instead.

- The three releases: :doc:`mechanics/release.py <api/phofo_sim.physics.mechanics.release>`,
  :func:`mechanics.release <phofo_sim.mechanics.release>`.

**Modes under stress.** A static stress adds one term to the mechanical stiffness, the geometric stiffness
([Bathe2014]_, ch. 6),

.. math::

    a(u, v) = \int \sigma(u) : S(v) \, dx + \int \sigma_{jl} \, \partial_j u_k \, \partial_l v_k \, dx,

with :math:`\sigma(u)` the stress of the vibration and :math:`\sigma_{jl}` the static one. For a string under
tension, the second term alone gives the string's wave equation. The energy stored against the static stress is
lossless, which gives the dissipation dilution of a mode [Fedorov2019]_,

.. math::

    Q = D_Q \, Q_\mathrm{int}, \qquad D_Q = 1 + W_\mathrm{geometric} / W_\mathrm{elastic}.

- The term and the dilution: :doc:`prestress <api/phofo_sim.mechanics.prestress>`,
  :func:`mechanics.dilution <phofo_sim.mechanics.dilution>`.

**Thin films.** A 50 nm membrane that is a millimetre across is not meshed as a solid but modelled as a plate,
meshed in the plane with the thickness :math:`h` as a parameter. The deflection :math:`w` satisfies

.. math::

    \omega^2 \int \rho h \, w v \, dA
        = \int \kappa(v) \cdot \frac{h^3}{12} Q \cdot \kappa(w) \, dA
        + \int h \, \sigma_{ab} \, \partial_a w \, \partial_b v \, dA,

which is bending plus the geometric stiffness of the released stress, with :math:`\kappa` the curvatures and
:math:`Q` the plane-stress stiffness.

- The plate, its release and its modes: :doc:`film <api/phofo_sim.mechanics.film>`,
  :doc:`film/modes.py <api/phofo_sim.mechanics.film.modes>`,
  :doc:`film/release.py <api/phofo_sim.physics.mechanics.film.release>`.


Optomechanical coupling
-----------------------

The coupling :math:`g_0` is the shift of the optical frequency per zero-point amplitude of the mechanical mode
([Eichenfield2009]_, [Chan2012]_),

.. math::

    g_0 = \frac{d\omega}{dx} \, x_\mathrm{zpf}, \qquad
    x_\mathrm{zpf} = \sqrt{\frac{\hbar}{2 \, m_\mathrm{eff} \, \Omega}}, \qquad
    m_\mathrm{eff} = \frac{\int \rho \, |u|^2 \, dV}{\max |u|^2}.

The effective mass is referred to the point of largest displacement, with the integral over the full structure.
The coupling has two contributions, both integrals over the two modes. In the **moving-boundary** contribution, the
interfaces between materials move with the displacement :math:`u` [Johnson2002]_,

.. math::

    \frac{d\omega}{\omega} = -\frac{1}{2} \,
        \frac{\oint (u \cdot n) \left[ \Delta\varepsilon \, |E_t|^2 - \Delta(1/\varepsilon) \, |D_n|^2 \right] dA}
             {\int \varepsilon \, |E|^2 \, dV},

and in the **photoelastic** contribution, the strain :math:`S` changes the permittivity inside the solids,

.. math::

    \frac{d\omega}{\omega} = -\frac{1}{2} \,
        \frac{\int E^* \cdot \Delta\varepsilon \cdot E \, dV}{\int \varepsilon \, |E|^2 \, dV}, \qquad
    \Delta\varepsilon = -\varepsilon^2 \, p \, S.

The reported moving-boundary value is not this surface integral but the derivative of the discrete eigenvalue as
the mesh moves, which needs no normals and no fields at sharp edges. The surface integral is computed alongside it
as a check.

- Both contributions, the two methods and the mirror symmetry:
  :doc:`optomechanics/g0.py <api/phofo_sim.physics.optomechanics.g0>`,
  :func:`optomechanics.g0 <phofo_sim.optomechanics.g0>`.


Heat
----

The temperature rise :math:`T` above the bath, for an absorbed power density :math:`q` that varies as
:math:`e^{-i \Omega t}`, satisfies

.. math::

    -i \Omega \, \rho c_p \, T - \nabla \cdot (k \nabla T) = q.

With :math:`\Omega = 0` this gives the steady temperature. Without a source it is an eigenproblem,
:math:`K T = (1 / \tau) \, C T`, for the thermal modes and their time constants :math:`\tau`. The source is where
the light is absorbed, :math:`q \propto \varepsilon \, |E|^2` in the solids, normalized to one watt.

- The weak form and the conditions: :doc:`thermal/forms.py <api/phofo_sim.physics.thermal.forms>`.
- The solves: :func:`thermal.heat <phofo_sim.thermal.heat>`, :func:`thermal.respond <phofo_sim.thermal.respond>`,
  :func:`thermal.modes <phofo_sim.thermal.modes>`; :doc:`thermal/solve.py <api/phofo_sim.thermal.solve>`.
- Sources, and constants that change with temperature: :doc:`sources <api/phofo_sim.thermal.sources>`,
  :doc:`curves <api/phofo_sim.thermal.curves>`.

**Faces and interfaces.** A face is insulating unless it is given a condition: a fixed temperature, a convective
loss :math:`-k \, \partial T / \partial n = h T`, or radiation to surroundings at the bath temperature
:math:`T_0`,

.. math::

    -k \, \frac{\partial T}{\partial n} = \epsilon \sigma \left[ (T_0 + T)^4 - T_0^4 \right]
        \approx 4 \epsilon \sigma T_0^3 \, T.

The linear solves use the linearized form; the steady state at a power and the stepper in time keep the full
:math:`T^4` term. Between two materials the temperature may jump across an interface of conductance :math:`G`
[Cahill2003]_,

.. math::

    -k_1 \, \frac{\partial T_1}{\partial n_1} = G \, (T_1 - T_2),

which the temperature field allows by being a separate field on each side.

- The conditions: :doc:`thermal/forms.py <api/phofo_sim.physics.thermal.forms>`; the interfaces:
  :doc:`parts <api/phofo_sim.thermal.parts>`.

**Heat in time.** For an absorbed power :math:`P(t)` with a fixed shape :math:`\hat q` (one watt), the discrete
equation is :math:`C \, \dot T + K T = P(t) \, b`. Three routes solve it.

*A reduced model.* A few solves :math:`(K + s_j C) \, x_j = b` at real shifts :math:`s_j` across the times of
interest span a small space. Projected onto it, the equation decouples into modes with rates :math:`\lambda_k`
and weights :math:`\beta_k`, and the response to any pulse is a sum of closed forms,

.. math::

    T(t) = \sum_k \phi_k \, \beta_k \int_0^t P(t') \, e^{-\lambda_k (t - t')} \, dt'.

The model is checked against full solves between its shifts and refined until it meets a tolerance; because
:math:`K` and :math:`C` are symmetric and positive, it is stable whatever its space [Odabasioglu1998]_. The steady
state under an endless pulse train follows from the same sum.

*The inverse Laplace transform.* With :math:`\hat T(s) = (K + s C)^{-1} b \, \hat P(s)`,

.. math::

    T(t) = \frac{1}{2 \pi i} \int_\Gamma e^{st} \, \hat T(s) \, ds

on a Talbot contour [Trefethen2006]_, which takes about twelve complex solves per time and has no time step and
no basis. It is the check of the other two routes.

*Steps in time.* Where the constants follow the temperature the equation is nonlinear, and it is stepped in the
heat :math:`H(T) = \int \rho c_p \, dT`, so that the heat absorbed, stored and lost adds up within every step,
with an implicit Runge-Kutta method of third order and an adaptive step [KennedyCarpenter2016]_.

- The pulses and their responses: :doc:`pulses <api/phofo_sim.thermal.pulses>`.
- The reduced model: :func:`thermal.reduce <phofo_sim.thermal.reduce>`,
  :doc:`reduced <api/phofo_sim.thermal.reduced>`; the inverse transform:
  :func:`thermal.invert <phofo_sim.thermal.invert>`, :doc:`laplace <api/phofo_sim.thermal.laplace>`; the stepper:
  :func:`thermal.transient <phofo_sim.thermal.transient>`,
  :doc:`thermal/transient.py <api/phofo_sim.physics.thermal.transient>`.

**The photothermal force.** The thermal strain :math:`\alpha T` of the heated structure drives a mechanical mode
:math:`u` [Primo2021]_ with

.. math::

    F(\Omega) = \int S(u^*) : C : (\alpha \hat{T} I) \, dV \qquad \text{(N per watt absorbed)},

where :math:`\hat{T}` is the temperature per watt. Because the heat lags behind the light, this force is delayed,
which gives a backaction on the mode in addition to that of radiation pressure [Restrepo2011]_.

- The force, per watt and per photon, and the backaction:
  :doc:`optomechanics/photothermal.py <api/phofo_sim.physics.optomechanics.photothermal>`,
  :func:`optomechanics.photothermal <phofo_sim.optomechanics.photothermal>`,
  :func:`optomechanics.backaction <phofo_sim.optomechanics.backaction>`.

**The thermo-optic shift.** The heated structure shifts its own optical mode through the refractive index,

.. math::

    \frac{d\omega}{\omega} = -\frac{\int \varepsilon \, (\Delta n / n) \, |E|^2}{\int \varepsilon \, |E|^2},

and through its thermal deformation, which shifts the mode in the same way as a mechanical displacement. Given the
shift as a function of absorbed power, the steady states of a driven cavity follow, including their bistability
[Carmon2004]_.

- The shift, the steady states and a laser scan: :doc:`thermo_optic <api/phofo_sim.thermal.thermo_optic>`.

**A particle that absorbs more as it heats.** A particle in a beam of intensity :math:`I` absorbs
:math:`P = I \, \sigma_\mathrm{abs}(T)` and heats by :math:`\Delta T(P)`. Its steady states are the
temperatures where the two cross, :math:`T - T_0 = \Delta T(I \, \sigma_\mathrm{abs}(T))`; where
:math:`\sigma_\mathrm{abs}` rises with temperature there may be two stable ones at one intensity [Duh2020]_. In
time, each mode of the reduced model relaxes towards its share of the heating at the present absorbed power.

- The steady states and the particle in time: :doc:`particle <api/phofo_sim.thermal.particle>`.


Driven response
---------------

A source at a given frequency adds a right-hand side to the same equations, a current density :math:`J` for the
optical problem and a force density :math:`f` for the mechanical one,

.. math::

    \nabla \times \nabla \times E - (\omega / c)^2 \, \varepsilon E = i \omega \mu_0 J, \qquad
    -\nabla \cdot \sigma - \rho \, \omega^2 u = f.

In matrix form this is :math:`(A - \lambda M) \, x = b`, with one factorization per frequency. The solution is a sum
over the eigenmodes,

.. math::

    x(\lambda) = \sum_n \frac{x_n \, (x_n^T b)}{\lambda_n - \lambda},

so a response can be decomposed into modes, or its resonances found from a rational fit without an eigensolve
[Nakatsukasa2018]_. A port launches a guided mode into a waveguide and measures the reflected and transmitted
power.

- The sources and their units: :doc:`driven/sources.py <api/phofo_sim.solve.driven.sources>`,
  :func:`driven.solve <phofo_sim.driven.solve>`.
- Modes and resonances of a response: :doc:`modal <api/phofo_sim.modal>`,
  :func:`modal.project <phofo_sim.modal.project>`, :func:`modal.aaa <phofo_sim.modal.aaa>`.
- Ports: :doc:`driven/ports.py <api/phofo_sim.driven.ports>`.
  The mode of a uniform waveguide from its cross-section alone:
  :doc:`driven/cross_section.py <api/phofo_sim.solve.driven.cross_section>`.

**A plane wave.** For a particle lit by a plane wave, the unknown is the scattered field. The incident field
:math:`E_b` solves Maxwell's equations in the background :math:`\varepsilon_b` (a homogeneous medium, or two
half-spaces with the Fresnel reflection and transmission at normal incidence), and the particle acts on it as the
current :math:`J = -i \omega \varepsilon_0 \, (\varepsilon - \varepsilon_b) \, E_b`. The absorbed and the
extinguished power are volume integrals over the particle [BohrenHuffman1983]_,

.. math::

    P_\mathrm{abs} = \frac{\omega \varepsilon_0}{2} \int \mathrm{Im}(\varepsilon) \, |E|^2 \, dV, \qquad
    P_\mathrm{ext} = \frac{\omega \varepsilon_0}{2} \,
        \mathrm{Im} \int (\varepsilon - \varepsilon_b) \, E \cdot E_b^* \, dV,

and the cross sections are these over the incident intensity. The density of the absorbed power is the heat
source of the thermal solves.

- The plane wave, the cross sections and the heat source:
  :doc:`driven/plane_wave.py <api/phofo_sim.solve.driven.plane_wave>`,
  :func:`driven.plane_wave <phofo_sim.driven.plane_wave>`.


Solving the matrices
--------------------

An eigenproblem has up to millions of unknowns, of which only the few modes near a target frequency are wanted.
The matrix :math:`A - \sigma M` is factorized once, for a shift :math:`\sigma` at that frequency. An iteration
(ARPACK [Lehoucq1998]_) then finds the largest eigenvalues :math:`\mu` of

.. math::

    (A - \sigma M)^{-1} M, \qquad \lambda = \sigma + 1 / \mu,

which correspond to the :math:`\lambda` closest to the shift. Every mode comes back with its residual
:math:`|A x - \lambda M x| \, / \, |A x|`, and a mode with a residual above 10⁻⁶ is flagged as not converged. A
driven solve has its own residual, :math:`|(A - \lambda M) \, x - b| \, / \, |b|`.

- The eigensolver and the factorization: :doc:`linalg/eigen.py <api/phofo_sim.linalg.eigen>`,
  :doc:`linalg <api/phofo_sim.linalg>`.


References
----------

Textbooks on the method

.. [StrangFix2008] G. Strang and G. J. Fix, *An Analysis of the Finite Element Method*, 2nd ed. (Wellesley-Cambridge
   Press, 2008; 1st ed. Prentice-Hall, 1973).
.. [LarsonBengzon2013] M. G. Larson and F. Bengzon, *The Finite Element Method: Theory, Implementation, and
   Applications* (Springer, 2013), `doi:10.1007/978-3-642-33287-6 <https://doi.org/10.1007/978-3-642-33287-6>`__.
.. [Monk2003] P. Monk, *Finite Element Methods for Maxwell's Equations* (Oxford University Press, 2003),
   `doi:10.1093/acprof:oso/9780198508885.001.0001 <https://doi.org/10.1093/acprof:oso/9780198508885.001.0001>`__.
.. [Bathe2014] K.-J. Bathe, *Finite Element Procedures*, 2nd ed. (K.-J. Bathe, Watertown, MA, 2014).
.. [Joannopoulos2008] J. D. Joannopoulos, S. G. Johnson, J. N. Winn and R. D. Meade, *Photonic Crystals: Molding the
   Flow of Light*, 2nd ed. (Princeton University Press, 2008),
   `ab-initio.mit.edu/book <http://ab-initio.mit.edu/book/>`__.

Numerical methods and software

.. [Boffi2010] D. Boffi, "Finite element approximation of eigenvalue problems", Acta Numerica 19, 1–120 (2010),
   `doi:10.1017/S0962492910000012 <https://doi.org/10.1017/S0962492910000012>`__.
.. [Nedelec1980] J.-C. Nédélec, "Mixed finite elements in ℝ³", Numer. Math. 35, 315–341 (1980),
   `doi:10.1007/BF01396415 <https://doi.org/10.1007/BF01396415>`__.
.. [Berenger1994] J.-P. Bérenger, "A perfectly matched layer for the absorption of electromagnetic waves",
   J. Comput. Phys. 114, 185–200 (1994), `doi:10.1006/jcph.1994.1159 <https://doi.org/10.1006/jcph.1994.1159>`__.
.. [ChewWeedon1994] W. C. Chew and W. H. Weedon, "A 3D perfectly matched medium from modified Maxwell's equations
   with stretched coordinates", Microw. Opt. Technol. Lett. 7, 599–604 (1994),
   `doi:10.1002/mop.4650071304 <https://doi.org/10.1002/mop.4650071304>`__.
.. [Lehoucq1998] R. B. Lehoucq, D. C. Sorensen and C. Yang, *ARPACK Users' Guide* (SIAM, 1998),
   `doi:10.1137/1.9780898719628 <https://doi.org/10.1137/1.9780898719628>`__.
.. [Nakatsukasa2018] Y. Nakatsukasa, O. Sète and L. N. Trefethen, "The AAA algorithm for rational approximation",
   SIAM J. Sci. Comput. 40, A1494–A1522 (2018), `doi:10.1137/16M1106122 <https://doi.org/10.1137/16M1106122>`__.
.. [Schoberl1997] J. Schöberl, "NETGEN: an advancing front 2D/3D-mesh generator based on abstract rules", Comput.
   Visual. Sci. 1, 41–52 (1997), `doi:10.1007/s007910050004 <https://doi.org/10.1007/s007910050004>`__.
.. [Schoberl2014] J. Schöberl, "C++11 implementation of finite elements in NGSolve", ASC Report 30/2014, TU Wien
   (2014); NGSolve at `ngsolve.org <https://ngsolve.org>`__.

Physics

.. [Johnson2002] S. G. Johnson et al., "Perturbation theory for Maxwell's equations with shifting material
   boundaries", Phys. Rev. E 65, 066611 (2002),
   `doi:10.1103/PhysRevE.65.066611 <https://doi.org/10.1103/PhysRevE.65.066611>`__.
.. [Eichenfield2009] M. Eichenfield et al., "Modeling dispersive coupling and losses of localized optical and
   mechanical modes in optomechanical crystals", Opt. Express 17, 20078 (2009),
   `doi:10.1364/OE.17.020078 <https://doi.org/10.1364/OE.17.020078>`__.
.. [Chan2012] J. Chan et al., "Optimized optomechanical crystal cavity with acoustic radiation shield", Appl. Phys.
   Lett. 101, 081115 (2012), `doi:10.1063/1.4747726 <https://doi.org/10.1063/1.4747726>`__.
.. [Fedorov2019] S. A. Fedorov et al., "Generalized dissipation dilution in strained mechanical resonators",
   Phys. Rev. B 99, 054107 (2019), `doi:10.1103/PhysRevB.99.054107 <https://doi.org/10.1103/PhysRevB.99.054107>`__.
.. [Wu2021] T. Wu, M. Gurioli and P. Lalanne, "Nanoscale light confinement: the Q's and V's", ACS Photonics 8,
   1522 (2021), `doi:10.1021/acsphotonics.1c00336 <https://doi.org/10.1021/acsphotonics.1c00336>`__.
.. [Cognee2019] K. G. Cognée et al., "Mapping complex mode volumes with cavity perturbation theory", Optica 6, 269
   (2019), `doi:10.1364/OPTICA.6.000269 <https://doi.org/10.1364/OPTICA.6.000269>`__.
.. [Primo2021] A. G. Primo et al., "Accurate modeling and characterization of photothermal forces in
   optomechanics", APL Photonics 6, 086101 (2021),
   `doi:10.1063/5.0055201 <https://doi.org/10.1063/5.0055201>`__.
.. [Restrepo2011] J. Restrepo, J. Gabelli, C. Ciuti and I. Favero, "Classical and quantum theory of photothermal
   cavity cooling of a mechanical oscillator", C. R. Physique 12, 860–870 (2011),
   `doi:10.1016/j.crhy.2011.02.005 <https://doi.org/10.1016/j.crhy.2011.02.005>`__.
.. [Cahill2003] D. G. Cahill et al., "Nanoscale thermal transport", J. Appl. Phys. 93, 793–818 (2003),
   https://doi.org/10.1063/1.1524305.
.. [Odabasioglu1998] A. Odabasioglu, M. Celik and L. T. Pileggi, "PRIMA: passive reduced-order interconnect
   macromodeling algorithm", IEEE Trans. Comput.-Aided Des. 17, 645–654 (1998), https://doi.org/10.1109/43.712097.
.. [Trefethen2006] L. N. Trefethen, J. A. C. Weideman and T. Schmelzer, "Talbot quadratures and rational
   approximations", BIT Numer. Math. 46, 653–670 (2006).
.. [KennedyCarpenter2016] C. A. Kennedy and M. H. Carpenter, "Diagonally implicit Runge-Kutta methods for ordinary
   differential equations. A review", NASA/TM-2016-219173 (2016).
.. [Duh2020] Y.-S. Duh et al., "Giant photothermal nonlinearity in a single silicon nanostructure", Nat. Commun.
   11, 4101 (2020).
.. [BohrenHuffman1983] C. F. Bohren and D. R. Huffman, *Absorption and Scattering of Light by Small Particles*
   (Wiley, 1983).
.. [Carmon2004] T. Carmon, L. Yang and K. J. Vahala, "Dynamical thermal behavior and thermal self-stability of
   microcavities", Opt. Express 12, 4742 (2004),
   `doi:10.1364/OPEX.12.004742 <https://doi.org/10.1364/OPEX.12.004742>`__.
