# Validation scripts

The scripts behind the runs in [VALIDATION.md](../VALIDATION.md): convergence studies, benchmarks at full level, and
the studies of one device or one question, one folder per topic. The sections of VALIDATION.md are in
[record/](record/), one file per topic; script names there are relative to this folder
(`film/run_reinhardt2016_trampoline.py` is `validation/film/run_reinhardt2016_trampoline.py`).

The quick checks are not here: `python -m pytest` runs the benchmarks at smoke level with the other tests, and
`tests/manual/` holds the ones that take minutes. The scripts here are for runs that take longer or need more memory
than an office computer has, and for the record: each prints what the corresponding section of VALIDATION.md cites.
The reference values and where they come from are in
[BENCHMARK_DATA.md](../phofo_sim/benchmarks/BENCHMARK_DATA.md) and
[references.toml](../phofo_sim/benchmarks/references.toml).

## Running them

- **Environment.** The package's own (`conda env create -f environment.yml`, then `conda activate phofo_sim`, or
  `pip install -e .`). The scripts need nothing else, except `speed_check/run_gpu_check.py` (an NVIDIA GPU and
  `pip install nvmath-python[cu13]` for cuDSS; without them those variants are skipped),
  `photothermal/extract_*.py` (the authors' data from Zenodo) and `piezo_devices/weaver_geometry/paper_panels.py` (the
  papers' PDFs and poppler).
- **From the repository root**, e.g. `python validation/film/run_reinhardt2016_trampoline.py`. `run_output.py` puts
  the `phofo_sim` of this checkout ahead of an installed one, so a script runs the code it sits beside.
- **Levels.** Most benchmark scripts take `--level smoke` (coarse, seconds to minutes) or `--level full` (the finer
  mesh and tighter tolerances of references.toml; for the larger devices a workstation); some take `--levels` or
  `--preset` instead. `--help` lists each script's options.
- **`--check-only`** (where a script has it) meshes every model and prints its elements, unknowns and the memory its
  factorizations are predicted to need, and solves nothing: run it first on a new computer.
- **`--threads N`** and **`--memory-gb G`** set the threads and the factorization's memory limit
  (`phofo_sim.limit_threads`, `phofo_sim.limit_memory`); the default is 4 threads and no limit. Set them to the
  machine, e.g. `--threads 16 --memory-gb 100` on a workstation. Many scripts also take `--only` to run some of their
  cases.

## Where the output goes

Each script prints to the console and to `validation/<topic>/results/<study>_<arguments>_<computer>_<date>.txt`
(`run_output.py`; `--check-only` runs end in `_check`), whose first lines give the computer, its threads and memory,
the commit of the code and the arguments. Scripts that tabulate cases also write a `.csv` of the same name, a row as
each case ends; some write pictures or `.vtu` files beside them. `python validation/run_output.py --index` writes an
`INDEX.md` in every results folder. The results folders are not part of the repository (`.gitignore`).

## Index

By the section of VALIDATION.md whose numbers the script gives. Commands are from the repository root; the docstring
at the top of each script lists more.

| VALIDATION.md section | script(s) | command |
| --- | --- | --- |
| Exact answers: "g0 against exact answers: Mie sphere under a dilation" | `chan2012_mie_full/run_chan2012_mie_full.py` | `python validation/chan2012_mie_full/run_chan2012_mie_full.py --check-only`, then without |
| "Complex coupling: exact answers on spheres" | `qnm_g0/run_mie_complex.py` | `python validation/qnm_g0/run_mie_complex.py --level full --threads 16` |
| "Complex coupling: what g_κ needs" | `qnm_g0/run_pml_reflection.py`, `qnm_g0/run_mie_complex.py` | `python validation/qnm_g0/run_pml_reflection.py --threads 16` |
| "Prestressed mechanics against exact answers" | `prestress/run_prestress_checks.py` | `python validation/prestress/run_prestress_checks.py` |
| "Thin films against exact answers" | `film/run_film_checks.py` | `python validation/film/run_film_checks.py` |
| "Driven responses: a dipole in free space, and the Mie sphere decomposed"; "Ports: a straight waveguide, and the Chan 2012 cavity's transmission" | `driven/run_driven_benchmarks.py` | `python validation/driven/run_driven_benchmarks.py --level full --threads 16 --memory-gb 100` |
| "What could close the Ren 2020 g0 gap" | `ren2020_inputs/run_ren2020_inputs.py` | `python validation/ren2020_inputs/run_ren2020_inputs.py` |
| "Plane waves on periodic cells: gratings and metasurfaces" | `metasurface/run_metasurface_check.py` | `python validation/metasurface/run_metasurface_check.py --threads 16 --memory-gb 100` |
| "Chan 2012 cavity: mesh convergence"; "Mesh targets" | `chan2012_convergence/run_chan2012_convergence.py` | `python validation/chan2012_convergence/run_chan2012_convergence.py --check-only`, then without |
| "Chan 2012 cavity: modes and g0" (its full level) | `chan2012_mie_full/run_chan2012_mie_full.py` | as above |
| "Pennec 2011 corrugated cell: band gaps" | `corrugated/run_pennec2011_cell.py` | `python validation/corrugated/run_pennec2011_cell.py --level full` |
| "Leijssen 2017 sliced nanobeam" | `sliced_nanobeam/run_sliced_benchmarks.py`, `sliced_nanobeam/run_leijssen_oxide.py` (geometry: `leijssen_oxide.py`) | `python validation/sliced_nanobeam/run_sliced_benchmarks.py --level full --threads 16`; `python validation/sliced_nanobeam/run_leijssen_oxide.py --threads 16 --memory-gb 100` |
| "La Gala 2022 sliced nanobeams on notches" | `sliced_nanobeam/run_sliced_benchmarks.py`, `run_lagala_oxide.py`, `run_lagala_stress.py`, `plot_lagala_release.py` (geometry: `lagala_oxide.py`) | `python validation/sliced_nanobeam/run_lagala_oxide.py --notches 10`; `python validation/sliced_nanobeam/run_lagala_stress.py` |
| "Primo 2020 split beam" | `qnm_g0/run_split_beam.py` (reference: `qnm_g0/reference/primo2020_fig3.csv`) | `python validation/qnm_g0/run_split_beam.py --threads 16 --offsets 0 50 100` |
| "Primo 2020 ring beside an absorber" | `qnm_g0/run_ring_absorber.py` (reference: `qnm_g0/reference/primo2020_fig2.csv`) | `python validation/qnm_g0/run_ring_absorber.py --preset medium --order 3 --every 1` |
| "The cavities on the new default mesh"; "Where the Chen 2026 cavity needs its fine fillets"; "The Chen 2026 cavity's mesh convergence"; "Chen 2026 and Kersul 2023 cavities against the group's earlier models"; "Chen 2026 mirror cell with 8 rows"; "C-hole mirror cells: optical bands at X" | `snowflake_cavities/run_snowflake_cavities.py` | `python validation/snowflake_cavities/run_snowflake_cavities.py --check-only --only chen`, then without `--check-only` |
| "Chen 2026 and Kersul 2023 cavities against the group's earlier models" (what the cavity mesh costs); "Where the Chen 2026 cavity needs its fine fillets" (the element counts) | `mesh_cost/run_mesh_cost_check.py`, `mesh_cost/run_cavity_mesh_regions.py` | `python validation/mesh_cost/run_mesh_cost_check.py --threads 16 --memory-gb 100` |
| "Which inputs move Chen 2026 towards the paper" | `chen_inputs/run_chen_inputs.py` | `python validation/chen_inputs/run_chen_inputs.py` |
| "Safavi-Naeini 2014 crystal at full level" | `safavi_naeini_full/run_safavi_naeini_full.py` | `python validation/safavi_naeini_full/run_safavi_naeini_full.py --threads 16` |
| "Chan 2009 zipper: the MHz modes under 1 GPa" | `prestress/run_chan2009_zipper.py` (geometry: `prestress/zippers.py`) | `python validation/prestress/run_chan2009_zipper.py` |
| "Chan 2009 zipper: the cross-section and the labels" | `prestress/run_chan2009_cross_section.py` | `python validation/prestress/run_chan2009_cross_section.py` |
| "Chan 2009 zipper: g_OM" | `prestress/run_chan2009_coupling.py` | `python validation/prestress/run_chan2009_coupling.py` |
| "Eichenfield 2009 zipper" | `prestress/run_eichenfield2009_zipper.py` | `python validation/prestress/run_eichenfield2009_zipper.py` |
| "Unterreithmeier 2010 strings" | `prestress/run_unterreithmeier_strings.py` | `python validation/prestress/run_unterreithmeier_strings.py` |
| "Reinhardt 2016 trampoline" | `film/run_reinhardt2016_trampoline.py` | `python validation/film/run_reinhardt2016_trampoline.py` |
| "Shin 2022 spiderweb" | `film/run_shin2022_spiderweb.py`, `film/run_mindlin_check.py` | `python validation/film/run_shin2022_spiderweb.py` |
| "Bereyhi 2022 tree" | `film/run_bereyhi2022_tree.py` | `python validation/film/run_bereyhi2022_tree.py` |
| "Stressed films: Mindlin plates and a nonlinear release" | `film/run_film_nonlinear_check.py`, `film/run_mindlin_check.py` | `python validation/film/run_film_nonlinear_check.py` |
| "Iwase 2012 beams past buckling" | `prestress/run_iwase_buckles.py` | `python validation/prestress/run_iwase_buckles.py` |
| "Cooldown stress: aluminium and oxide on silicon" | `cooldown/run_cooldown.py` | `python validation/cooldown/run_cooldown.py --check-only`, then without |
| "Hui 2026 cantilevers and microbridges" | `prestress/run_hui_beams.py` | `python validation/prestress/run_hui_beams.py --cantilevers` |
| "Heat against exact answers" | `photothermal/run_photothermal_analytic.py` | `python validation/photothermal/run_photothermal_analytic.py --levels full --threads 16` |
| "Heat in time against exact answers"; the sections of "Nanoparticles heated by light" | `heat_in_time/run_heat_in_time.py` | `python validation/heat_in_time/run_heat_in_time.py --levels full --threads 16` |
| "A silicon nanoblock cooling on quartz" (Fig. 4b) | `heat_in_time/sweep_duh_fig4b.py` | `python validation/heat_in_time/sweep_duh_fig4b.py` |
| "Jansen 2026 zipper" (against the paper; the comparison per thermal mode with the group's earlier model is not included) | `photothermal/run_jansen2026_zipper.py` | `python validation/photothermal/run_jansen2026_zipper.py --level full --threads 16` |
| "Primo 2021 disk" | `photothermal/run_primo2021_disk.py`; reference values: `photothermal/extract_primo2021.py` | `python validation/photothermal/run_primo2021_disk.py --level full --threads 16` |
| "Ortiz 2024 crystal" | `photothermal/run_ortiz2024_cavity.py`; reference values: `photothermal/extract_ortiz2024.py` | `python validation/photothermal/run_ortiz2024_cavity.py --level full --threads 16` |
| "Burek 2016 diamond crystal" | `photothermal/run_burek2016_cavity.py` | `python validation/photothermal/run_burek2016_cavity.py --level full --threads 16` |
| "Hauer 2019 claw" | `photothermal/run_hauer2019_claw.py` (and `heat_in_time/run_heat_in_time.py`) | `python validation/photothermal/run_hauer2019_claw.py --level full` |
| "Eichenfield 2009 zipper: heat" | `photothermal/run_eichenfield2009_thermal.py` (geometry: `prestress/zippers.py`) | `python validation/photothermal/run_eichenfield2009_thermal.py` |
| "Schneider 2019 beam" | `photothermal/run_schneider2019_beam.py` | `python validation/photothermal/run_schneider2019_beam.py` |
| "Piezoelectric devices" (full level of each device) | `piezo_devices/run_piezo_devices.py` | `python validation/piezo_devices/run_piezo_devices.py --list`, then `--only <name>` |
| "Weaver 2024: the LiNbO3 block on MoRe" | `piezo_devices/run_weaver_omc_mesh.py`; the geometry review in `piezo_devices/weaver_geometry/` (its README) | `python validation/piezo_devices/run_weaver_omc_mesh.py` |
| "Swept PML layers around a cylinder" | `pml_study/run_pml_study.py` | `python validation/pml_study/run_pml_study.py --check-only`, then without |
| "cuDSS as the direct solver" | `speed_check/run_gpu_check.py` | `python validation/speed_check/run_gpu_check.py --only smoke` |
| "Faster paths of 7 December 2026" | `speed_check/run_perf_check.py` | `python validation/speed_check/run_perf_check.py --design chan2012 --preset medium --threads 16 --memory-gb 100` |
| "Symmetry of the forms" | `form_asymmetries/run_form_asymmetries.py` | `python validation/form_asymmetries/run_form_asymmetries.py` |
| (thread scaling of meshing and g0, 12 November 2026; no section of its own) | `speed_check/run_speed_check.py` | `python validation/speed_check/run_speed_check.py --threads 16 --memory-gb 100` |

Runs in VALIDATION.md marked as not included (for example those on unpublished devices, or comparisons with
models that are not public) have no script here.
