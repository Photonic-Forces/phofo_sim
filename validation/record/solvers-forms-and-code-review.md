# Solvers, forms and code review

Part of the [validation record](../../VALIDATION.md), which has the summary, what is open and the contents.

## Apple Accelerate as the direct solver

**Result.** Accelerate's LDLᵀ and LDLᴴ with METIS are the Mac's direct solver: the smoke benchmarks 3 to 6 times
faster at a third to two thirds of the memory, the default tests 68 s to 20 s.

**12 November 2026.** MacBook (8 + 4 cores), no MKL, 8 NGSolve threads. Test matrices: the shifted matrix A − σM
of the first factorization of two smoke benchmarks. Memory is the growth of the process's physical footprint
while factorizing.

**`mie_sphere`: complex symmetric, HCurl order 3 with a PML, 248,692 unknowns, 26.6M nonzeros**

| | factorize | one solve | memory | residual |
| --- | --- | --- | --- | --- |
| `sparsecholesky` (the Mac's path until now) | 88.8 s | 193 ms | 13.5 GB | 1.5e-11 |
| Accelerate LDLᵀ, METIS (the `accelerate` backend) | 15.2 s | 149 ms | 5.0 GB (4.2 predicted) | 4.2e-12 |
| Accelerate LDLᵀ, AMD (its default ordering) | 47.7 s | 229 ms | 8.5 GB | 2.7e-12 |
| Accelerate LU, METIS (the matrix taken as general) | 14.2 s | 215 ms | 9.9 GB (6.6 predicted) | 1.8e-12 |
| MUMPS 5.8.2, symmetric, METIS, 8 threads | 12.1 s | 194 ms | 5.2 GB | 4.8e-12 |

**`safavi_naeini2014.run_unit_cell`: Hermitian (Bloch), HCurl, 26,670 unknowns, 1.7M nonzeros**

| | factorize | one solve | memory | residual |
| --- | --- | --- | --- | --- |
| UMFPACK (`sparsecholesky` cannot take a Hermitian matrix) | 3.28 s | 83 ms | 1.12 GB | 2.1e-13 |
| Accelerate LDLᴴ, METIS (the `accelerate` backend) | 0.34 s | 10 ms | 0.30 GB (0.25 predicted) | 6.5e-13 |
| Accelerate LU, METIS | 0.53 s | 7 ms | 0.54 GB (0.37 predicted) | 1.6e-12 |
| MUMPS, unsymmetric (it has no Hermitian type) | 0.45 s | 11 ms | 0.55 GB | 7.5e-13 |

- **METIS ordering** is what makes Accelerate fast (AMD: 3 times slower). Multithreaded METIS and static pivoting
  gained nothing.
- **MUMPS** is level with Accelerate on the symmetric matrix; it would add a conda dependency and has no Hermitian
  type, so it was not taken. Its block low-rank compression saved at most 12% of the memory, with a residual of
  2e-6.
- **The LU prediction is low** (measured 1.19 to 1.50 times it), so `accelerate.LU_MEMORY_MARGIN = 1.5` multiplies
  it before `ps.limit_memory` is checked.
- **Threads.** Accelerate takes its thread count from `VECLIB_MAXIMUM_THREADS` at numpy's import and has no call
  to change it. Its work runs in `dispatch_apply`, which narrows when nested in another, so the shim nests it
  (`accelerate.nesting`) and `ps.limit_threads` is followed: 24.7 s on 1 thread, 16.9 s on 2, 15.2 s on 4, 14.3 s
  on 12. It gains little beyond 2 to 4 threads and never keeps more than 3.5 cores busy.

**Smoke benchmarks before and after**, as `backend="auto"` runs them, total time and peak footprint:

| | largest matrix | before | after |
| --- | --- | --- | --- |
| `mie_sphere` | 248,692, complex symmetric | `sparsecholesky`, 105.3 s, 16.7 GB | 24.5 s, 7.0 GB |
| `safavi_naeini2014` unit cell (12 factorizations) | 26,670, Hermitian | UMFPACK, 39.0 s, 1.62 GB | 6.2 s, 0.49 GB |
| `chan2012` unit cell (10 factorizations) | 15,867, Hermitian | UMFPACK, 4.8 s, 0.45 GB | 1.4 s, 0.29 GB |
| `elastic_box` | 8,409, complex symmetric | `sparsecholesky`, 0.5 s | 0.5 s |
| default tests (4 threads) | | 68 s | 20 s |

All pass before and after, with the same band edges.

**Bloch with a PML (general matrices)**: the [Chen 2026](https://doi.org/10.1038/s41467-025-67956-2) mirror cell at smoke, the matrix of a wavevector inside
the zone, through `direct.factorize`. In brackets Accelerate's prediction and what is checked (1.5 times it).

| | | factorize | one solve | memory | residual |
| --- | --- | --- | --- | --- | --- |
| mechanics, 4 rows, 128,497 unknowns | UMFPACK | 3.66 s | 261 ms | 1.91 GB | 5.1e-15 |
| | `accelerate` (LU) | 1.73 s | 9 ms | 1.47 GB (1.24, 1.86) | 3.0e-14 |
| optics, 1 row, 258,912 unknowns | UMFPACK | stopped: above 21 GB after 1.5 min | | | |
| | `accelerate` (LU) | 9.4 s | 67 ms | 7.36 GB (5.48, 8.22) | 3.2e-12 |
| optics, 2 rows, 479,382 unknowns, at Γ | `accelerate` (LU) | 21.7 s | 106 ms | 14.5 GB (11.29, 16.93) | 7.3e-12 |

- With `ps.limit_memory(12)` the 2-row optics stopped before it factorized, as it should.
- At Γ that matrix is complex symmetric to 3e-17 although the problem declares it general: LDLᵀ would take half
  the memory there. Not used yet.
- Not measured: anything above smoke level, and Accelerate running out of memory.

## cuDSS as the direct solver

**Result.** NVIDIA cuDSS on a workstation's GeForce RTX 3080 (10 GB) solves 5.7 to 6.5 times faster than MKL PARDISO on
16 threads of a free machine, but factorizes no faster (4.5 s for 4.0, 9.7 s for 7.7); the 6-mode eigensolve of the
chan2012 optics at 253k and 394k unknowns takes 1.6 to 1.7 times less, 1.1 to 1.2 times with the factorization, with
the same eigenvalues to 2e-12. (The 10 to 12 times of 15 December were against PARDISO on a loaded machine, below.) It
is the opt-in backend `backend="cudss"` (linalg/cudss.py): it needs nvmath-python and room for the factor in the GPU's
memory, about 700k optical unknowns on that card.

**22 December 2026, the machine free.** The same check, 16 threads, phofo_sim 0.3.0, nothing else running:

| chan2012 | factorize | one solve | eigensolve (6 modes, 41 solves) | factorize + eigensolve |
| --- | --- | --- | --- | --- |
| optics, smoke, 253,347 unknowns: PARDISO | 4.02 s | 68.3 ms | 5.34 s | 9.4 s |
| cuDSS, double | 4.47 s | 11.9 ms | 3.24 s | 7.7 s |
| optics, medium, 394,458 unknowns: PARDISO | 7.70 s | 125.7 ms | 9.56 s | 17.3 s |
| cuDSS, double | 9.71 s | 19.3 ms | 5.51 s | 15.2 s |
| mechanics, smoke, 37,226 unknowns: PARDISO | 0.40 s | 7.8 ms | 0.80 s | 1.2 s |
| cuDSS, double | 0.64 s | 2.0 ms | 0.51 s | 1.2 s |

- **The speed-ups of 15 December, in the table and bullets below, are too high.** Four other runs of 4 threads each
  were running on the workstation's 16 cores that evening, beside a check that asked for 16 itself. PARDISO's solve
  took 134.5 ms then and 68.3 ms now (medium: 281.5 and 125.7 ms), cuDSS's 13.7 and 11.9 ms (24.2 and 19.3 ms). cuDSS's
  factorization was also timed without the symmetry test and the test solve that PARDISO's time included; now both go
  through `direct.factorize`. The medium run's 9.71 s also holds the first use of the GPU in its process (at smoke that
  fell on a 50 × 50 matrix, whose factorization took 1.3 s).
- The six optical eigenvalues are at most 2.0e-12 (smoke) and 1.3e-12 (medium) apart (relative, in λ), the mechanical
  ones 8.4e-15.
- `tests/test_cudss.py` on the workstation: 13 of 13.
- **A 3D mechanical supercell** (script not included: 87,997 elements, 451,774 unknowns, real symmetric, 9 followed
  modes, 16 threads): one evaluation with its gradient 139 s with cuDSS, 159 s with PARDISO, 1.14 times faster; its 10
  factorizations 55 s for 62, the factor 2.1 GB for 3.0. The frequency differs by 1.7e-5 Hz, the gradients by 8.4e-13.

**15 December 2026, beside four other runs.** The workstation, nvmath-python 1.1.0 (`pip install nvmath-python[cu13]`),
NVIDIA driver 610.62. `speed_check/run_gpu_check.py` factorizes the shifted matrix A − σM of `run_perf_check.py`'s
chan2012 cavity three ways, one after the other, and runs the eigensolver's own shift-invert ARPACK
(`eigen._arpack_shift_invert`) with each. The GPU memory is nvidia-smi's after the factorization.

**chan2012 optics, x pec, y pec, z pmc, near 194 THz: complex symmetric**

| | factorize | one solve | eigensolve (6 modes, 41 solves) | factorize + eigensolve | GPU memory |
| --- | --- | --- | --- | --- | --- |
| smoke, 253,347 unknowns: PARDISO | 5.80 s | 134.5 ms | 10.30 s | 16.1 s | |
| cuDSS, double | 4.07 s | 13.7 ms | 3.68 s | 7.8 s | 2.42 GB (2.42 predicted) |
| medium, 394,458 unknowns: PARDISO | 10.22 s | 281.5 ms | 20.86 s | 31.1 s | |
| cuDSS, double | 6.57 s | 24.2 ms | 6.54 s | 13.1 s | 4.24 GB (4.00 predicted) |

- **The six modes are the same** with both, from Q 4 to Q 6.3e5: at most 2.4e-12 apart (relative, in λ), and their
  residuals 1e-11 with cuDSS against 1e-13 with PARDISO, which refines each solve. One solve's residual: 1.5e-12 and
  4.0e-11 (PARDISO 1.4e-12 and 3.2e-12).
- **The solves are the gain.** A solve reads the whole factor, and the GPU's memory is many times faster than the
  CPU's. A factorization gains less: 1.9 and 2.7 s of cuDSS's are its analysis, on the CPU.
- **ARPACK's own work is now most of the time.** An ARPACK step took 90 and 159 ms with cuDSS, of which the solve was
  14 and 24 ms: the rest is the orthogonalization and the product with M. More modes, with more solves, gain more; 6
  modes is the low end.
- **The prediction** of the GPU memory by cuDSS's analysis was 0 to 6% below what nvidia-smi showed: linalg/cudss.py
  checks 1.1 times it plus 0.5 GB against the free memory before it factorizes, and falls back to the CPU backends if
  it does not fit.
- **Mechanics** at smoke (37,226 unknowns, complex symmetric with its absorbing layer): 1.9 s with PARDISO, 1.3 s with
  cuDSS, the same eigenvalues to 6e-15. Too small to matter.
- **Single precision lost.** On a GeForce card double precision runs at 1/64 of single. cuDSS in single precision
  factorized the smoke optics in 0.26 s (2.24 s in double), but each solve, refined in double to a residual of 1e-12,
  took 347 ms (the CPU's product with A in each step) and the eigensolve 56 s (its ARPACK lines used SciPy's
  generalized mode, which takes M as an inner product and gives wrong pairs when M is complex symmetric: only its
  factorizations and solves are cited). linalg/cudss.py works in double precision only.
- **NGSolve's own GPU support** (`ngsolve.gpu`, 6.2.2607) does not help here: it applies sparse matrices and
  preconditioners on the GPU for iterative solvers, on real positive definite examples; its factorizations run on the
  CPU, and it has no eigensolver.
- **Another workstation's RTX A400** (4 GB, double precision at 1/64 of 2.7 TFLOPS) is too small and slow to be worth
  it.
- **The backend through `direct.factorize`** passed its tests on the workstation with the RTX 3080
  (tests/test_cudss.py, 11 of 11): the four kinds solve strongly indefinite 400 × 400 matrices to below 1e-10, and the
  count of negative eigenvalues of a real symmetric one is exact. Elsewhere the four tests on the GPU skip and the
  other seven run on a stand-in.
- Not measured: a whole run with `backend="cudss"`, and more modes.

## PARDISO

**Result.** The direct call to MKL PARDISO stays the default (NGSolve's own call with its defaults factorizes 9
times slower); scaling and matching stay off on `mtype 6` (no perturbed pivots on a cavity of 1M unknowns); the
Hermitian type needs Bunch-Kaufman pivoting (`iparm[20] = 1`).

### PARDISO through NGSolve

**12 November 2026.** Office desktop. NGSolve calls MKL PARDISO from Python (`ngsolve/solvers/mkl_pardiso.py`) and
reads settings from the flags of `matrix.Inverse`. Test matrix: H1 of order 3 on the unit cube, ∇u·∇v − (400 +
3i) u v, complex symmetric and indefinite, 162,026 unknowns, 7.7M nonzeros.

| | factorize | one solve | peak memory | residual |
| --- | --- | --- | --- | --- |
| direct call (`mtype 6`) | 5.7 s | 116 ms | 1.72 GB | 5.4e-14 |
| NGSolve, its defaults (`mtype 13`, minimum degree, `iparm[7] = 16`) | 49.9 s | 1620 ms | 5.83 GB | 1.1e-14 |
| the same outside a `TaskManager` (MKL then gets 1 thread) | 101.5 s | 805 ms | 5.75 GB | 1.1e-14 |
| `symmetric=True` | 22.7 s | 990 ms | 3.09 GB | 1.5e-14 |
| `symmetric=True, refinement=0` | 22.2 s | 233 ms | 3.09 GB | 6.6e-14 |
| and `ordering="parallel_metis", iparm9=8, iparm10=0` | 5.7 s | 108 ms | 1.62 GB | 5.4e-14 |

- `iparm12` (matching) as a flag has no effect, NGSolve has no flag for the Hermitian type, and it runs analysis
  and factorization in one call. `solvers/ngsolve_pardiso.py` (not included) added those.
- Through `direct.factorize`, complex symmetric (`mtype 6`) and Hermitian (`mtype −4`) alike: the `mkl` and
  `ngsolve_pardiso` backends factorize in the same time (6.2 and 6.4 s) with the same 84,245,905 factor nonzeros
  and residuals (5e-14, 3e-12). No perturbed pivots.
- The direct call stays the default. Not measured on a cavity model or a simulation computer.

### PARDISO scaling and matching on `mtype 6`

**9 November 2026.** `tests/manual/pardiso_scaling.py` (not included) on the [Chan 2012](https://doi.org/10.1063/1.4747726) cavity, in place
of the Ren2020 cavity: any large, strongly indefinite cavity matrix answers the question. Full
size on a workstation: medium, tetrahedral PML box, 111,776 elements, 1,026,405 unknowns.

| scaling and matching | perturbed pivots | solve residual | factor s | factor GB | ARPACK solves | max mode residual |
| --- | --- | --- | --- | --- | --- | --- |
| off | 0 | 1.8e-13 | 118.5 | 16.26 | 66 | 3.8e-12 |
| on | 0 | 1.8e-13 | 135.1 | 17.07 | 66 | 4.5e-12 |

The 8 frequencies agree to 2.0e-14. The same at smoke (188,436 unknowns): 0 perturbed pivots either way. Turning
them on only costs time (14%) and memory (5%), so **`scaling_and_matching` stays off by default** for type 6. The
factorization report still counts perturbed pivots, so a matrix that needs them will show it.

### Bloch forms and PARDISO pivoting

**6 November 2026.**

- The Bloch forms are Hermitian to round-off: A − σM of the Chan cell at k = 0.3 π/a has relative Hermitian
  asymmetry 1.1e-17 and complex-symmetric asymmetry 0.55. At Γ and X the matrices are real and both kinds hold.
- **Finding: PARDISO's Hermitian type (−4) factorized indefinite matrices wrongly** with `iparm[20] = 0` (1×1
  pivots only): solve residual 12, against 4e-13 with the general type 13. With `iparm[20] = 1` (Bunch-Kaufman,
  MKL's default) it is 4.7e-13. No error and no perturbed pivots were reported; the solve-residual check after
  factorizing caught it. Regression test: `test_pardiso_solves_strongly_indefinite_matrices`.

## Faster paths of 7 December 2026

**Result.** The eight changes marked **speed** in CHANGELOG.md give the same numbers and are faster or lighter where
measured. The sums over thermal modes are 51 and 86 times faster and a driven sweep 1.85 times; the others 1.2 to 1.4
times at this size. A mode solve holds 1.1 GB less when PARDISO starts at 0.4 million unknowns, and 14.1 GB less at
5.9 million (the Chen 2026 cavity). The optical solves of the Ortiz benchmark
halve. Not faster: one continuation of a displacement into the air. `thermal.heat` is 2.1 and 3.0 times faster
than the earlier code on a workstation (15 December), on a bar meshed at order 3 against order 2. The other paths are timed at
0.4 million optical unknowns only.

**7 December 2026.** The workstation, 32 threads. `speed_check/run_perf_check.py --design
chan2012 --preset medium`: each path
as it was and as it is, on the same matrices and modes in one process. The Chan 2012 cavity at medium: 36,994
elements, 394,458 optical unknowns in the class x pec, y pec, z pmc, 66,471 mechanical.

| path | before | after | ratio | largest difference |
| --- | --- | --- | --- | --- |
| a real matrix (the mechanics' stiffness) factorized: PARDISO type 6, then −2 | 1.15 s, 0.49 GB | 0.86 s, 0.32 GB | 1.33 | 1.3e-14 |
| g0's extension into the air, assembled and factorized | 2.22 s, 0.83 GB | 1.59 s, 0.24 GB | 1.39 | 6.1e-15 |
| one displacement continued with it | 0.19 s | 0.22 s | 0.83 | 6.1e-15 |
| g0 of 4 optical modes with 4 mechanical modes, a call each: a Coupling each, then one shared | 19.79 s | 15.87 s | 1.25 | 1.5e-16 |
| a sweep of 8 shifts of the optical matrix (`ShiftedSolver`) | 60.23 s | 32.49 s | 1.85 | 1.8e-15 |
| `thermo_optic.shift_curve` at 3 powers | 25.80 s | 22.11 s | 1.17 | 4.5e-13 |
| the forces of 100 thermal modes | 7.63 s | 0.15 s | 51 | 5.8e-15 |
| the couplings of 100 thermal modes | 6.90 s | 0.08 s | 86 | 1.3e-15 |
| held when PARDISO starts on A − σM (a factorization of 4.94 GB) | 3.09 GB | 1.99 GB | | the same factor |

- **Held when PARDISO starts, at the largest cavity's size**: 15 December 2026 on the workstation at 8 threads.
  The Chen 2026 cavity at smoke, 5,917,629 optical unknowns: 36.34 GB held before, 22.20 GB now, 14.14 GB less, of
  which A − σM as a scipy matrix is 7.56 GB. The factorization was predicted at 91.36 GB and used 91.16 GB (583 s,
  residual 9.0e-11), so a solve of this size peaks near 113 GB instead of 128 GB.
- **`thermal.heat`**, cold silicon at 10 K on the heated bar, 15 December 2026 on the workstation at 8 threads:
  0.83 s and 1.03 s at 2e-6 and 2e-5 W, against 1.76 s and 3.14 s with
  the earlier code. Not the same problem: the bar is now meshed at order 3 (3,407 unknowns), before at order 2
  (1,165), so today's code is 2.1 and 3.0 times faster on 2.9 times the unknowns. The largest rises agree to 4e-8
  and 7e-6 between the two orders.
- **Ortiz 2024**, `photothermal/run_ortiz2024_cavity.py` at smoke and full
  ([Ortiz 2024 crystal](photothermal-forces-and-thermo-optics.md#ortiz-2024-crystal)): with one mesh and one optical solve for air and vacuum, every
  compared number of 24 November comes back in each printed digit, in air and in vacuum. The optical solves take
  107 s for 221 s at smoke and 836 s for 1714 s at full (3.86 million unknowns). g0 of its 6 pairs takes 12 s for
  17 s and 42 s for 79 s, the code of 24 November against today's.
- **The driven benchmarks at full level**, `driven/run_driven_benchmarks.py --level full`, against the run of
  20 November: all four pass. The dipole's powers, the straight waveguide's transmission, reflection and phase and the cavity's pole, Q,
  peak and width are the same in every printed digit; the numbers that measure an error against 0 keep their
  size; the Mie sphere's AAA numbers agree within the fit's error (Q 4666.55421 for 4666.55423). Whole cases,
  the code of 20 November against today's: 7 s for 17 s (dipole), 23 s for 43 s (Mie sphere), 546 s for 597 s
  (straight waveguide), 1409 s for 1764 s (cavity, 1.1 million unknowns).
  The Mie sphere failed on 20 November on its mode-shape tolerance (7.5e-7 against 1e-7); that tolerance is 1e-5
  now, the number is the same.
- **Chen 2026 cavity**, `snowflake_cavities/run_snowflake_cavities.py --only chen-grading0.6-pe` (5.9 million
  optical unknowns), against the run
  of 13 November ([The cavities on the new default mesh](snowflake-c-hole-cavities-and-cells.md#the-cavities-on-the-new-default-mesh)): f_o and f_m the
  same in all 17 digits, Q_o to 3e-10, g_PE to 1e-13, g_MB to 8e-15, g0 to 4e-14 (985.3088 kHz). The effective mass
  of the main mode is 62.53 fg for 66.08 fg and its x_zpf 3.625 fm for 3.526 fm: that is the change of
  `largest_displacement` of 7 December (CHANGELOG.md), not one of these. The times do not compare: this run solved
  both optical x classes, and the log of 13 November has no time for each solve. With ARPACK's vectors counted the
  solve passed its limit (247 GB); what the process held at this size was not printed.
- **Real arithmetic in the eigensolver, now opt-in** (`eigen.solve(..., real_arithmetic=True)`, CHANGELOG.md of 16
  December 2026): less memory, slower solves. 17 December 2026 on the workstation (`speed_check/run_real_eigen_check.py
  --threads 4 16`, not included, when the real path was still the
  default). A 3D mechanical supercell at k = 0, smoke mesh: 73,297 elements, 390,813 unknowns, a Bloch condition at Γ that declares the real
  matrices Hermitian. Medians of 3, each way alternately in one process:

  | 391k supercell, the workstation | 4 threads: Hermitian → real | 16 threads: Hermitian → real |
  | --- | --- | --- |
  | factor | 2.83 → 1.82 GB (0.64) | 3.03 → 1.95 GB (0.65) |
  | predicted, with ARPACK's vectors | 3.16 → 2.14 GB | 3.36 → 2.28 GB |
  | factorization | 7.47 → 6.28 s (1.19 times faster) | 4.13 → 3.80 s (1.09) |
  | one solve, a complex b | 138 → 166 ms (0.83 times as fast) | 82 → 101 ms (0.81) |
  | mode solve: its factorization | 8.73 → 8.72 s | 5.33 → 5.06 s |
  | mode solve: ARPACK, 112 solves | 22.96 → 26.51 s | 14.94 → 17.34 s |
  | mode solve, total | 34.55 → 38.34 s (+11%) | 21.79 → 23.90 s (+10%) |

  The 17 frequencies the same to 6.7e-16 and the residuals alike (1e-13). ARPACK's vectors are complex, so a real factor
  solves their real and imaginary parts one after the other and reads the factor twice; the solves are bound by memory
  bandwidth, and 2 × 1.82 GB read costs more than 2.83 GB once. With 112 solves per factorization that outweighs the
  faster factorization, whose analysis does not change. Hence opt-in: for a mode solve whose factor's memory binds. A
  factorization with few solves (a release, the adjoints of a design optimization) gains both ways. The
  "numerical factorization 3 times faster" (15 December, office desktop) was PARDISO's numerical phase alone. Passing
  both parts as two columns of one call, which reads the factor once, was slower on the office desktop ([Leijssen 2017](https://doi.org/10.1038/ncomms16024)'s
  mechanics at smoke, 530,307 unknowns: 392 ms per solve against 344 ms in two calls and 287 ms on the complex factor,
  medians of 6); not timed on a simulation computer. On the office desktop, the same mechanics: factorization 12.2-14.3
  s → 8.7-10.0 s, factor 3.80 → 2.39 GB, ARPACK 16.4-17.7 s → 18.6-20.7 s, the whole solve 30-34 s either way;
  frequencies the same to 4.8e-10.
- **Seen in passing**: the cavity at 295 K heated by more than 5 K takes silicon's heat capacity above 300 K, beyond
  Desai's table (Desai, [J. Phys. Chem. Ref. Data 15, 967 (1986)](https://doi.org/10.1063/1.555761)): extrapolated, with
  a warning for each sampling of the curve. Since then (7 December) the heat capacity above 300 K is Desai's
  high-temperature table (CHANGELOG.md). The curves of this run reached 309.5 K, where the extrapolated c_p was 0.25%
  above the table's; the shift is a static rise, which does not use c_p. The curve shows the first warning of a sampling
  only: behind this one was that of the index fit of Frey (Frey et al., [Proc. SPIE 6273, 790
  (2006)](https://doi.org/10.1117/12.672850)), which ends at 300 K too and gives dn/dT above it: 1.828e-4 1/K at 310 K,
  and not usable from about 315 K (2.4e-4 there; one of the fit's resonance wavelengths passes 1.55 µm at 319 K). Since
  8 December n and dn/dT above 300 K follow Li 1980 (Li, [J. Phys. Chem. Ref. Data 9, 561
  (1980)](https://doi.org/10.1063/1.555624); CHANGELOG.md); for this run, with its curves to 309.5 K, the rise of n from
  295 K differs by 0.1%.

## NGSolve's TaskManager with 2 threads on Windows

**Result.** With `ps.limit_threads(2)` small models ran up to 30 times slower than with 1 or 4 threads. There are two
causes, both in NGSolve's TaskManager on Windows (ngsolve 6.2.2608), and both are waits that last a whole timer tick
of 15.6 ms. netgen's volume step in a TaskManager with 2 threads took 6.7 s for a box of 30 elements against 0.014 s
on 1 thread, and 12 s for 2,146 elements against 0.15 s. Its `nthreads` changed nothing: the TaskManager's thread
count did. With 3 or 4 threads the step took 0.1 to 0.5 s on the same boxes. The meshes with holes (the three-hole
beam, a snowflake cell, a metasurface cell) were not slow, and 2 threads gained them nothing (0.16 to 0.34 s either
way). Assemblies in a 2-thread TaskManager took half the time of 1 thread at the median, but stalled now and then
for up to 1.2 s. Since 21 December `meshing._mesh_volume` meshes the volume outside a TaskManager when 2 threads or
fewer are allowed, and gives the same mesh (the three-hole beam and the snowflake cell vertex for vertex against 4
threads). `ps.limit_threads` also asks Windows for 1 ms ticks in the process (`timeBeginPeriod(1)`); Windows ends the
request when the process ends. `test_piezo.py` at 2 threads took 25 to 35 s and now takes 12.7 s (15.8 s on 1 thread).
`test_a_stiffened_shear_wave_in_a_bloch_cell` took 6.7 s and now takes 0.34 s (0.31 s on 1 thread).

**21 December 2026.** Office desktop (8 cores, idle), `PHOFO_SIM_TEST_THREADS` or
`ngsolve.SetNumThreads` as stated.

| what | 1 thread | 2 threads | 2 threads, 1 ms ticks | 4 threads | 4 threads, 1 ms ticks |
| --- | --- | --- | --- | --- | --- |
| netgen's volume step, box of 30 elements, in a TaskManager | 0.014 s | 6.7 s | 0.87 s | 0.08 to 0.17 s | — |
| the same outside a TaskManager | 0.014 s | 0.013 s | — | — | — |
| 40 assemblies (VectorH1, p = 2, 2,030 elements), all | 4.2 s | 7.1 to 7.7 s | 2.7 to 3.0 s | 1.43 s | 1.25 s |
| the same, the slowest one | 0.11 s | 1.2 s | 0.10 to 0.12 s | 0.19 s | 0.04 s |
| `piezo.static` on the electroded plate of `test_piezo.py` | 0.25 s | 0.79 s | 0.26 s | 0.15 to 0.27 s | — |

The 1 ms ticks are what show the cause: they shorten exactly the waits, nothing else. MKL is not involved: PARDISO's
calls took the same time with 1 and 2 threads, and `MKL_THREADING_LAYER=SEQUENTIAL` did not remove the stalls. The
TaskManager's workers sleep only while suspended (`SuspendWorkers` in ngcore's `taskmanager.hpp`, 1000 µs a wait),
which netgen's mesher does; the stalls of the assembly were not traced further. An open question for a simulation
computer: Windows 11 may refuse 1 ms ticks to a process with no visible window (a script or a Jupyter kernel); a
2-thread run there would show it.

## Quadrature of the mechanical eigenproblem

**Result.** Both physics assemble with a rule of order 2p + 2: 7e-10 from a far higher rule at p = 2, where
NGSolve's default for the mechanics gives 4e-5 on curved elements. Either is far below a smoke mesh's error.

**9 November 2026.** Both physics now assemble with one explicit rule of order 2p + 2 (p the element order).
NGSolve's default for the mechanics is order 2p − 2 for A and 2p for M, with nothing added for curved elements:
exact on straight elements, not on curved ones. Chan 2012 mirror cell, smoke (1,480 elements, curve order 2),
mechanical frequencies at Γ and X relative to an order 2p + 6 rule:

| rule | p = 2 (2,659 unknowns) | p = 3 (8,225 unknowns) |
| --- | --- | --- |
| NGSolve default (2p − 2 for A, 2p for M) | 4.1e-5 | 4.5e-7 |
| 2p | 1.5e-8 | 5.7e-9 |
| 2p + 2 (the rule used) | 6.6e-10 | 2.0e-12 |
| 2p + 4 | 1e-13 | 1e-14 |

- For scale: p = 2 and p = 3 on the same mesh differ by 0.5%. The default rule's error is a hundred times below
  the discretization error of a smoke mesh.
- Cost, 2 threads: the rule changes only the assembly (0.067 s for 0.051 s at p = 2, 7% of the solve; faster than the
  default at p = 3, not explained).
- The "17%" of `linalg/operators.py`: A − σM assembled as one form takes a higher default order for its strain terms
  than A alone. On this cell the two differ by 2.3e-5, and by 1.5e-16 with the same explicit rule. So the cause is the
  quadrature; the 17% itself is from the group's earlier code.
- Not measured: finer meshes and curve order 3.

## Symmetry of the forms

**Result: pass.** Every form is symmetric of its declared kind to 2e-17 and fails the other kind by 2e-3 or more.

**6 November 2026.** `form_asymmetries/run_form_asymmetries.py`. Coarse meshes, order 2. "As declared" is the
relative asymmetry for the declared kind (must be below 1e-10); "other kind" is the same matrix tested as the
other kind, which must clearly fail.

| form | declared | as declared | other kind |
| --- | --- | --- | --- |
| optics A, Cartesian PML | complex symmetric | 8.1e-18 | 2.8e-3 |
| optics M, Cartesian PML | complex symmetric | 1.7e-17 | 4.8e-3 |
| mechanics A, PML, Si at 0° | complex symmetric | 1.3e-17 | 1.0e-2 |
| mechanics M, PML | complex symmetric | 1.6e-17 | 1.3e-2 |
| mechanics A, PML, Si at 30° | complex symmetric | 8.7e-18 | 4.4e-3 |
| mechanics M, PML (30° model) | complex symmetric | 1.2e-17 | 8.2e-3 |
| Bloch-type operator (minimal form) | Hermitian | 1.7e-17 | 2.3e-3 |

## Code reviews

**Result.** Five reviews between 11 November and 21 December 2026. What they reorganized changed no number beyond what
two runs of the old code differ by; the defects they found that gave a wrong number are in
[CHANGELOG.md](../../CHANGELOG.md). The models too large for the office desktop were run again at full on a workstation and
agree with their last outputs, but for the changes meant. What stays open: the top of the axis of [Jiang 2019](https://doi.org/10.1364/OPTICA.6.000845)'s Fig.
1(d).

Below: what was compared, the numbers that came out of it, and what was decided.

### Review of the code for readability

**13 November 2026.** Office desktop, smoke. Identical: the meshes of 19 builders (1,641,066 elements) and 84 arrays of
outline points. Equal: 136 selector values to 1e-10, g0 of 20 mode pairs of the Chan 2012 cavity to 2e-14, its
frequencies to 3e-15. `detect.add_features` refines every feature it adds, no longer only those below target: the same
mesh for a strip, +8% elements on a snowflake cell, +2.6% on a rounded one. Five defects were fixed, among them
`meshing.curve` returning a straight-sided mesh while its report said otherwise.

Measurements behind the settings of `mesh/meshing.py`: netgen's curvature refinement on a Chen 2026 snowflake cell
gives 14,055 elements at `curvature_safety` 2 against 1,332 at 0.5; meshing the surface inside a TaskManager gained
little on all threads (15 against 17 s) and was far slower on 2; at coarsening factor 3 (37 nm elements on 25 nm
fillets) 10 of 1,796 elements folded at order 2, 158 at order 3.

### Review of the code: solver setting, detection, folded elements, tests

**11 November 2026.** Office desktop, warm second runs, smoke unless said.

**PARDISO's iterative refinement.** `iparm[7] = 2` made MKL refine twice on every solve, so each ARPACK step cost three
solves. With 0 (MKL's default: refine only after perturbed pivots, of which there were none):

| | unknowns | `iparm[7] = 2` | `iparm[7] = 0` | |
| --- | --- | --- | --- | --- |
| one solve, Chan cell optics (Hermitian, medium) | 32,307 | 42.6 ms | 15.4 ms | residual 4.7e-13 → 7.6e-13 |
| Chan cell, optical bands, 11 k, medium | 34,878 | 39.2 s | 21.2 s | 55 band points equal to 6e-14 |
| Chan cell, mechanical bands, 11 k, medium | 8,994 | 8.5 s | 6.6 s | 41 points equal to 3e-13 |
| Chan cavity, optics, one class | 266,208 | 36.7 s | 21.6 s | f to 3e-15, Q to 8e-13, residuals 2e-14 → 1e-13 |
| Chan cavity, mechanics, one class | 49,134 | 2.9 s | 1.9 s | f to 2e-15 |

On a workstation at medium (13 November): f_o and f_m to 1e-15, Q_o to 2e-11, g0 to 2e-14.

- **Detection** searches the air only as far as a gap could miss its target, w > target h / (1 − grading target / 2)
  (357 nm at smoke, for 1,235 nm): 41.8 s for 61.3 s on the C-hole cell, 22.0 for 30.6 s on the shortened Chen cavity;
  the silicon features are the same.
- **Folded elements** as one complex integral in a `TaskManager`: 1.89 → 0.26 s on 126,393 elements, the same found.

### Review of the heat-in-time and nanoparticle code

**13 December 2026.** Office desktop, 4 threads, smoke. Reviewed: the thermal library in time, the plane wave, the
photothermal materials, the film mesher and the 20 benchmark cases, each run before the first edit and after the last.
The rows are the same but where a check was made stricter or a mesh better:

- **Stricter checks**: the slab's peak against the quadrature's own instead of the printed 2.15; the radiating plate's
  profile through the thickness; Zograf's quadrupole searched over 220-240 nm, where a peak at the window's edge fails;
  [Panais 2023](https://doi.org/10.1021/acs.jpclett.3c00653) against `thermal.respond` in modulus and phase, and two flashes against `thermal.invert`; Park's rod
  normalised by the flash's rise 1/(cV); Duh's crossing under CW light on the rise, not on T. Fiedler's rise at 2,827
  nm² against "at least 450 K" is a note, no longer pass/fail.
- **The mesh curved at the solve's order** for Mie absorption and Baffou (it was 2 under order 3): Mie's largest error
  2.2e-3 (was 4.0e-3). At full it does little for the cross sections, but gives the sphere its volume: the particle
  after the pulse is ten or more times closer to the exact solution.
- **The stepper's floor** (CHANGELOG, 13 December). A Gaussian centred 24σ after t = 0 took 1,324 steps on the bar,
  1,228 of them in its far tail, where the error was relative to that tail. With the error relative to at least 1e-6 of
  the pulse's whole rise (`transient.NEGLIGIBLE`), centres at 5 to 45σ take 106 to 134 steps and agree with the reduced
  model to 7.6e-5 (`tests/test_thermal_time.py`).
- **Not defects**: `periodic_amplitudes` on a model that loses no heat raises; Fiedler's 670 and 450 are rises (p.
  5672; SI Fig. S9).
- **At full, 14 December 2026.** A workstation, 16 threads, the nine cases whose rows changed (2.3 hours): all pass.
  The four provisional tolerances are set from it and Baffou's tightened (references.toml); the other cases' full
  results of 11 and 12 December stand.

  | case | at full | on 12 December |
  | --- | --- | --- |
  | the slab: Shayduk & Gaal's peak, its time | 2.0e-6, 6.4e-4 (the output grid) | 1.1e-3, 2.3e-3 against the printed 2.15 at 0.54 |
  | the radiating plate: τ of the mode; the profile through the thickness | 3.0e-13, 3.2e-16; 7.5e-10 on both meshes | 3e-13, 3e-15; no such row |
  | Mie absorption, the largest error; over a substrate of the medium | 1.0e-4 (silicon at x = 0.78); 9.0e-5 | 1.3e-4; 8.7e-5 |
  | Baffou: σ_abs, σ_ext; the steady monopole; the particle after the pulse | 6.3e-5, 5.0e-5; 3.5e-10; 3e-8 to 2.8e-7 | 6.1e-5, 4.7e-5; 2.1e-7; 2.2e-6 to 3.5e-6 |
  | Zograf: the dipole; the quadrupole over 220-240 nm | 128.727 K at 159.627 nm; 499.46 K at 229.69 nm | the same; 499.37 K at 229.77 nm |
  | Panais 2023: against `respond`; two flashes against the Laplace route | 3e-13 to 5e-10, modulus and phase; 5.1e-6 | 2e-14 to 5e-10, the modulus alone; no such row |
  | Park: the isothermal rod on a sink at 1.5 ns | 5.6e-6 | 1.1e-5 (failed 1e-5) |
  | the blocks under CW light: the crossing on the rise | 195.94 against 194.90 K, 5.4e-3 | the same temperatures, 2.1e-3 of T |

- **The solver's warnings at full.** Park's rod (1.1e-8), the plate's heated piece (4.5e-8) and Setoura's sphere
  (2.5e-8) warn that a linear solve is just above the limit of 1e-8. Each makes a conductivity extreme on purpose, and
  the residual follows it in proportion (the round-off of K x grows with K, b does not):

  | model, at smoke | conductivity | largest residual (order 3, order 4) |
  | --- | --- | --- |
  | Park's rod on a sink (`thermal.reduce`) | k_Au; 10³ k_Au (the benchmark's); 10⁵ k_Au | 1.0e-11, 9.6e-12; 3.9e-9, 4.4e-9; 3.9e-7, 4.0e-7 |
  | the plate's heated piece (`thermal.heat`) | 1; 100 (the benchmark's); 10⁴ W/(m K) | 6.6e-11, 8.2e-11; 8.3e-9, 8.9e-9; 1.0e-6, 8.4e-7 |
  | Setoura's sphere, water on glass (`thermal.respond`) | k_Au; 10⁴ k_Au (the benchmark's); 10⁶ k_Au | 1.6e-12, 1.9e-12; 6.2e-9, 5.7e-9; 5.7e-7, 6.1e-7 |

  The answers are right (the rod to 5.6e-6, the piece to 7.5e-10 at full), so the solver is left as it is. The three
  cases run those solves in `benchmarks.shared.StiffSolves`, which holds the warnings back, notes the count and the
  largest, and raises above 1e-6 (`linalg.linear.FILM_RESIDUAL_LIMIT`; a singular matrix leaves 0.1 or more).
- **Left as they are**: the reduced model's tolerance of 1e-5 for the spheres; the run script's default of both levels;
  the boxes of the tangent constructions in [Panais 2024](https://doi.org/10.1039/d4nr01060d) and [Rouxel 2020](https://doi.org/10.1021/acs.jpcc.0c04709); Hauer's slack on τ.

### Review of the code merged from 15 to 18 December

**21 December 2026.** Office desktop, 4 threads, smoke. Reviewed: 167 Python files with 31,600 added lines: the
real-arithmetic eigensolver and the exact Bloch phases, plane waves on periodic cells, the cuDSS backend, the
piezoelectric library with its materials, the piezo device and wave benchmarks, the cooldown stress, and their run
scripts. Old against new, but for the changes meant:

| area | compared | result |
| --- | --- | --- |
| piezo library and materials | 268 quantities of the plate, cube and cell models | 1e-13 (two runs of the old code: 1e-14) |
| mechanics, geometry, mesh, run folders | 8 meshes; g0 of a three-hole beam; two cooldown releases; a released shape | meshes identical; \|g_mb\| and \|g_pe\| to 1e-9; stresses to 3e-14 |
| periodic cells and solvers | 9 periodic solves; 11 meshes; Mie absorption | R, T, A and the order amplitudes to 2.8e-14; Q_abs and Q_ext to 3e-15 |
| wave and statics benchmarks | 50 exact speeds; 19 cell solves; the statics, the cube, the disks, the drums, [Pla 2018](https://doi.org/10.1103/PhysRevApplied.9.044014) | bit for bit; the cell speeds to 9.7e-15; the others within what two runs differ by |
| piezo device benchmarks | 11 meshes; 14 runs | meshes identical; the runs to 1e-11 or better |

- **Eleven defects gave a wrong number without saying so** (CHANGELOG, 21 December). The largest: of several driven
  voltages only the last was applied; with an odd mirror plane k² and the lumped circuit had half the motional part;
  `released.shape()` held named faces inside the air; a hexagonal lattice of 30 wavelengths lost 132 of its 2,431
  travelling orders. Two were in benchmark models: Chiappina's y half had a free niobium surface on the mirror plane
  and its transducer sat one hole off; Weaver's block was compared at +30° with the frequency that its wall film was
  fitted to at −30° (now −30° everywhere: 4.933 GHz, 2.2%).
- **Run folders** keep what they lost before: α(T), the piezoelectric, dielectric and electro-optic constants, a mode's
  potential, a cooldown release and modes on a released shape. Older folders load, with a warning where a check is not
  possible.
- **Checks that could not fail**: a `BenchmarkReport` without comparisons now fails. Six comparisons agree by
  construction and are marked so (`Comparison.by_construction`): [Chu 2017](https://doi.org/10.1126/science.aao1511)'s formula g and its two offsets, [Shao 2019](https://doi.org/10.1364/OPTICA.6.001498)'s
  mode frequency, Weaver's block frequency at −30° and Jiang 2019's p'₂₂.
- **A solver's NaN passed every check**, found on a Mac: notebook 14 stopped at "between nan and nan K". A residual of
  NaN is above no tolerance. Now a factorization whose test solve is not finite counts as failed and the next backend
  is taken, and `linear.solve` and `thermal.transient` raise. The likely cause: Accelerate takes a pivot below 2.2e-20
  for zero, whatever the matrix's size, and 24% of the pivots of the block's heat capacity matrix in J/K are below
  that; the wrapper now factorizes A / max|A|. The notebook runs on the Mac since.
- **Two benchmark numbers changed on purpose.** The HBAR free spectral range is the median spacing, so that one missing
  mode cannot move it by 4%: Han 9,143,237 → 9,143,218 Hz, Chu 13,284,883 → 13,284,898 Hz. Peterson's mode families of
  the NIST drums are taken from their symmetry classes: the same families, the ratios to 7e-12.
- **Decided**: `Quartz()` is a solid; `photothermal` takes g0 without the electro-optic term, which is zero in a
  material that is not piezoelectric; the 2D plate of `mechanics.film` is `film.Plate`, apart from `model.Film` (the
  old name `film.Film` still works), and the three film meshers are not merged, since only netgen's boundary layers fit
  a film into tetrahedra; Arrangoiz-Arriola's cavity with other block widths runs only when named.
- **Left as they are**: "full" meshes at the preset "smoke" in Jiang 2019's cavity, Chiappina's transducer, Sarabalis
  and Shao.

### Review of the package code merged on 21 December

**21 December 2026.** Office desktop, 4 threads, smoke. Reviewed: `optics.outcoupling`, the phonon conductivity model
and its benchmark. No formula was found wrong: the flux of `outcoupling.loss_rates` was derived again (∇·S = κ w for a
complex frequency) and the phonon model's constants compared with their sources.

- **Inputs that were taken without a check** now raise: a negative or zero `casimir_length`, a negative roughness.
- **The phonon model's range**: its misfit to the bulk curve, 0.81 to 1.20, holds for 3 to 600 K, the range of the fit;
  at 1 K it falls to 0.52 of the curve, and a 1 m beam at 2 K has 0.63 of it. `fuchs_sondheimer` below δ = 1e-5 (1 − p)
  is the thin-film series, within 1.1e-10 of an adaptive quadrature.
- **`outcoupling.loss_rates` has a test** (`-m slow`, 4 s): a standing wave at a complex frequency on an air box with a
  PML, the flux through the walls over the stored energy 0.9996 of κ at orders 3 and 4.

**Decided with the review of 15 to 18 December, done the same day.**

- **Bloch cells with a PML at real phases** are solved as complex symmetric (CHANGELOG). Old against new at smoke, for
  a film and lossy disks at normal incidence, the disks' modes at Γ and X, and [Ren 2020](https://doi.org/10.1038/s41467-020-17182-9)'s mirror cell with a side PML:
  R, T, A and the order amplitudes to 4.7e-14, f to 1.2e-15 (3.1e-11 for a nearly degenerate pair, where two runs of
  the old code differ by 1.6e-10), the factor 0.52 to 0.55 of what it was. A Bloch cell without a PML but with a lossy
  material was declared Hermitian and fell back to the general solver with a warning; it is now complex symmetric at
  real phases and general elsewhere (`tests/test_eigenvalue_bloch.py`). No built-in cell is one.
- **Band counts** (CHANGELOG): each band deviation of the Jiang cells has a row with the number of bands, ours up to
  1.04 times their highest against theirs. At smoke, in GHz:

  | cell | ours | theirs | reading |
  | --- | --- | --- | --- |
  | Jiang 2019, y-symmetric at X | 10: ..., 4.334, 4.936, **5.013** | 9: ..., 4.35, 4.94 | the first nine one to one; ours at 5.013 is 1.5% above their highest |
  | Jiang 2019, y-antisymmetric at Γ | 8: ..., 4.920, **4.981**, **5.123** | 6: ..., 4.93 | the first six one to one (ours 3.916 for their 4.09); two of ours above their highest |
  | Jiang 2020 at X, ours × 0.93 | 13: ..., 3.103, 3.433, **3.486** | 12: ..., 2.99, 3.43 | the first twelve one to one; ours at 3.486 is 1.6% above their highest |

  The three are likely above the top of their figures, not bands they lack (the top of Jiang 2019's Fig. 1(d) is to be
  looked up). Jiang 2020's solve window ended below their band at 3.43 GHz; with the window to 4.0 GHz the deviation at
  X is 1.3% (was 2.1%).

**21 December 2026, at full.** A workstation, 8 threads (another run on the other 8), with the scripts of `validation/`
(`piezo_devices`, `cooldown`, `snowflake_cavities`, `mesh_cost`, `chen_inputs`, `metasurface`). 21 runs, none stopped
with an error, and no run fell back from its declared symmetry. Each was compared line by line with its last output at
full size (15 to 18 December; the bands 11 and 13 November):

| run | against its last output |
| --- | --- |
| `han`, `chu` | the FSR by 1.0e-6 and 1.3e-6 (its median: 9,121,177.66 → 9,121,168.52 Hz and 13,284,017.3 → 13,284,034.1 Hz); every other number the same; both pass |
| `stockill-coupling` | 6e-9; the two k² rows fail as before (the benchmark is open) |
| `sarabalis`, `shao`, `arrangoiz-cavity`, `mirhosseini-omc`, `jiang-g0` | every printed digit the same (Shao: one mode's four Δn with the other sign, the eigenvector's) |
| `jiang-cell` | the old rows the same; counts: y-symmetric 7 for 7 at Γ and **10 for 9** at X, y-antisymmetric **8 for 6** at Γ and 8 for 8 at X, as at smoke |
| `jiang2020-cell` | counts 7 for 7 at Γ, **13 for 12** at X; the deviation at X 1.31% (was 2.11%, their 3.43 GHz now with ours at 3.419); the window's lower edge and the L1 crossing fail as before |
| `chiappina-box-x` | 5e-6 (g/2π 8.0672 MHz for their 9.02) |
| `chiappina-box-y` | the y half as drawn now: f 5.2529 → 5.2625 GHz, g/2π 8.426 → 8.548 MHz (theirs 9.02), Eq. 1 from the fields over the circuit's 1.0000053 |
| `chiappina-transducer` | the mirror on the fingers and hole 13: 340,772 → 346,827 elements, the hybrid mode 5.1043 → 5.1110 GHz (theirs 5.151), g_om/2π 646 → 742 kHz (827), the optical Q 6.45e5 → 1.68e6, √Σg_pe² 8.196 → 8.265 MHz (8.53), √Σg_om² 993.7 → 993.3 kHz (1003); passes |
| `weaver-beam-smoke` (−30°) | every printed digit of the −30° run of 17 December (441,097 elements): g0/2π 678 kHz for 530 (within 30%), the frequency 5.400 GHz for 5.043 (7.1%, fails at 6%) |
| `weaver-beam-smoke-p30` | the first +30° on this mesh: g0/2π 783 kHz (48% above; 743 kHz on the 434,916 elements of 16 December) |
| `nist-drums` | 1.4e-10; passes. The 8 warnings of an inaccurate factorization and 4 of unconverged modes in the output of 16 December do not appear (not looked into) |
| mirror-cell bands (Chen 2026 at 4 and 8 rows, Ren 2020 at 4) | every band edge the same in all printed digits, on the same meshes (79,047, 144,965 and 72,255 elements; up to 1.4 million unknowns) |
| `mesh_cost` cell | on its two unchanged meshes the frequencies the same, the factorization at X 12.9 GB for 24.4 (763 thousand unknowns) and 6.1 for 11.2 (509 thousand); 2.8 for 5.1 at 308 thousand |
| metasurface check | R, T and every order of the film, the grating and the checkerboard at the three presets and two orders, as on 18 December in all printed digits |
| `chen_inputs` | no like for like: its last run was of 13 November on another mesh (11,881 elements for 11,890); f_o 190.4428 THz for 190.4424, the shifts within 0.03 percentage points |

So the complex symmetric solve gives the numbers of the general one at full size with about 0.53 of its factor; no time
is claimed (other thread counts, another computer). Seen, not looked into: the mesh report's "Declared features not
found in the mesh: snowflake outline, second row" in `chen_inputs` and `mesh_cost`.

**The warning of an order returning from the PML** came up twelve times on the metasurface check's film, also for an
order (−1, 0) that a film without a pattern does not excite. It weighed the PML alone, exp(−2 Im α k_z d); it now
multiplies that share by the order's amplitude in the scattered field, the only field the PML sees, and flags what
comes back with more than 1e-3 of the incident amplitude (`PMLReturn.error`). On the film at smoke, order 3 (office
desktop): the order (−1, 0) holds 9.5e-4 of the incident amplitude (the mesh's) and gives no warning; the wave from
below at 40°, near the glass's critical angle, has 3.2 (s) and 3.9 (p) times the incident amplitude in the scattered
order (0, 0) above (3.892 measured for the p wave, 3.8924 from the two stacks), so 4.1e-3 and 5.0e-3 come back, and
that warning stays. It is the one wave of the four whose R + T − 1 does not fall with the mesh at full: +1.0e-3 at 84
thousand unknowns, +1.1e-3 at 188 thousand.

**22 December 2026, the GPU parts** (the workstation, 16 threads, nothing else running): the cuDSS tests pass, 13 of
13; `speed_check/run_gpu_check.py` and the evaluation of a 3D mechanical supercell give the same numbers on the GPU as
on the CPU (2.0e-12 in λ, 8.4e-13 in the gradients). They showed that the speed-ups recorded on 15 December were too
high ([cuDSS as the direct solver](#cudss-as-the-direct-solver)).

### Solver warnings that were rounding

**22 December 2026.** Office desktop, smoke. Example notebooks 6, 12 and `sliced_nanobeam` showed 28 warnings of an
inaccurate direct solver (|Ax - b| / |b| of 1e-8 to 1.5e-7) and one of a mode that had not converged. All are on soft
beams shifted near 1 MHz, where |A| |x| is up to 7e9 times |b|: the rounding of A x alone exceeds 1e-8.

- **The factorization** is now judged by its backward error too, |Ax - b| / (|A| |x| + |b|), with |A| from a random
  vector (`checks.solve_errors`), and is reported above 1e-13. La Gala's beam on a 1 µm notch, 300 nm wide, 43,873
  unknowns, shift 1 MHz:

  | factorized | residual | backward error |
  | --- | --- | --- |
  | A | 7.2e-8 | 4.8e-16 |
  | A with each entry off by 1e-12 | 3.4e-4 | 2.3e-12 |
  | by 1e-10 | 2.7e-2 | 2.3e-10 |
  | by 1e-8 | 1.4e-1 | 2.3e-8 |

- **The mode** (the same beam, 13.0463 MHz, the third from a shift at 1 MHz) had a residual of 3e-6 to 4e-6, above the
  limit of 1e-6. Solved from a shift next to it, its frequency is the same to 5e-11. A mode above the limit now gets
  one more solve before it is judged (`eigen._refine`), which brings this one to 2e-9. Its eigenvalue is not changed.
  Of the notebook's 12 beams, 24 solves, it is the only mode above the limit.

## Checks before merging, 26 November 2026

**Result.** Every check passes. The two failures of the first round were in the tests, not in a number, and are fixed.

**26 November 2026.** Office desktop, 4 threads, the tests' memory limit (half of 16.9 GB), one
step after another:

| check | result | time |
| --- | --- | --- |
| default suite | 221 passed, 6 skipped | 1 min |
| `-m slow` (with the slow smoke benchmarks) | 6 passed | 1 min |
| `tests/geometry` | 26 passed | 6 min |
| `tests/manual`, the notebooks aside | 18 passed, [Ortiz 2024](https://doi.org/10.1103/PhysRevA.109.023504) skipped (13 GB), 1 failed: [Jansen 2026](https://doi.org/10.1021/acsphotonics.5c03092) | 18 min |
| the 16 notebook tests | 15 passed, 1 failed: `11_heat` | 33 min |

Both failures were in the tests, not in a number:

- **`11_heat`**: the test replaces a notebook's "parameters" cell with quick settings, which lacked the
  notebook's newer `DEFORMATION` and `TOLERANCE` (NameError). Added; the notebook passes (2.6 min). A new check,
  `test_the_quick_settings_set_every_setting_of_the_notebook`, compares the names in seconds without running a
  notebook, and finds the two on the old settings.
- **Jansen 2026's backaction**: with the light over the benchmark's 10 holes at smoke the optical factorization needs
  6.4 GB on top of the 3.3 GB that the model holds, above the tests' 8.5 GB, also run alone. The run script sets no
  limit, which is how it ran on this desktop on 24 November. The test now runs `jansen2026.run("smoke",
  optical_holes=8)`, as notebook 11 does: it passes (2.9 min), and against the 10 holes |Ωτ_eff| (9.560, 10.073), δΓ_pt
  (−0.656, +0.620 Hz for −0.656, +0.621) and δΓ_rp (−0.0591, −0.0603 Hz for −0.0592, −0.0606) agree to 0.5%. The
  benchmark itself keeps 10 holes.
