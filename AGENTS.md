# AGENTS.md: guide to mini_haze for LLMs

> It's clear modern science is changing in operation, therefore this md file has been generated to help LLMs operate and alter this code with human guidance. I (Elsie) asked Claude to write this md file to help agents with correct operation and expectations

Read this before running or changing the code. [README.md](README.md) covers building, coupling and the citation. Where a document and the source disagree, the source is right: say so and fix the document.

## 1. What the code does

mini_haze evolves photochemical haze in exoplanet atmospheres with the mass moment method. It follows the number and mass of the haze particles and two precursor tracers, so it is cheap enough for a GCM.

Each microphysics call is a box model: one layer, one time step, constant T and p. The host model (or `main.f90`) does the settling, mixing and the photochemical production rate.

| Directory | Use |
|---|---|
| `src_mom` | moment scheme, monodisperse, used for coupling to dynamics |
| `src_bin` | bin scheme, unfinished, does not compile |
| `nk_tables` | optical constants |
| `plot_*.py` | plots of the test case output |

Files in `src_mom`:

| File | Content |
|---|---|
| `mini_haze_i_dlsode_mom_mod.f90` | main routine, `exact_mass`, `RHS_mom`, all rates, background gas data |
| `mini_haze_vf_mod.f90` | settling velocity for transport |
| `mini_haze_opac_mie_mod.f90`, `lxmie_mod.f90` | Mie opacity |
| `vert_adv_csl_mass_mod.f90`, `vert_diff_imp_mod.f90` | settling and diffusion for the test cases |
| `dlsode.f` | stiff ODE solver, do not change |
| `main.f90` | test cases, chosen with `example` |

## 2. Build and run

```
cd src_mom
make            # or: make debug
cd ..
OMP_NUM_THREADS=8 ./mini_haze
```

- Run from the repository root. The program reads `nk_tables/` and writes `mom_*.txt` relative to it. The output files are not tracked by git.
- `make debug` adds bounds checks and floating point traps. Run `make clean` before changing back to the default build.
- `print*` is buffered: check for `incomplete integration` messages, the `Incomplete integrations` count at the end, and NaN in the output after each run.

| Example | Case | Default run |
|---|---|---|
| 1 | one layer at 0.2 Pa, 950 K, in time | `t_step` = 100 s, `n_it` = 100000, about 2 s |
| 2 | isothermal column, 950 K, 1e-3 Pa to 100 bar, 128 layers, Kzz = 1e8 cm2 s-1 | `t_step` = 5000 s, `n_it` = 120000, about 30 s on 8 threads |

The production rate in both is a log-normal in pressure, peaking at 2 microbar, after Steinrueck et al. (2023).

## 3. Variables and units

cgs inside the modules, SI at the interface for T, p and gravity.

| Tracer | Definition | Units |
|---|---|---|
| `q(1)` | N / gas mass density | g-1 |
| `q(2)` | haze mass / mass of gas | g g-1 |
| `q(3)` | precursor mass / mass of gas | g g-1 |
| `q(4)` | activated precursor mass / mass of gas | g g-1 |

The order is the same in `q` of the host and in the test program. `y` in the solver has only `q(1)`, or all four with `exact_sol = .False.`

All tracers are per gas mass, so they are transported as they are and are conserved when `mu` varies. Do not use N/n_gas.

With N the haze number density [cm-3] and rho_h the haze mass density [g cm-3]:

```
N = q(1)*rho       rho_h = q(2)*rho
m_h = rho_h/N                        mean particle mass, at least m_mon
r_h = (3*m_h/(4*pi*rho_d))^(1/3)     radius of a particle of mass m_h
```

| Name | Meaning |
|---|---|
| `rho`, `mu` | gas mass density, molecular weight |
| `eta`, `mfp`, `Kn` | viscosity, mean free path, Knudsen number |
| `r_mon`, `V_mon`, `m_mon` | haze monomer radius, volume and mass |
| `rho_d` | bulk density of the haze |
| `Prod_in` | precursor production rate [g g-1 s-1] |
| `tau_act`, `tau_form`, `tau_decay` | activation, haze formation and decay timescales of the precursors [s] |
| `p_deep`, `tau_loss` | pressure [Pa] below which the haze is destroyed, and its timescale [s] |
| `k_ext`, `alb`, `gg` | extinction opacity [cm2 per g of gas], single scattering albedo, asymmetry factor |

The haze parameters are module variables and `threadprivate`. The host sets them in each thread, or with `copyin`, as in example 2.

## 4. Theory

### Moment equations

```
dq3/dt    = Prod_in - q3/tau_act - q3/tau_decay
dq4/dt    = q3/tau_act - q4/tau_form - q4/tau_decay
dN/dt     = (q4/tau_form)*rho/m_mon + (K_coag + K_coal)*N^2 - N/tau_loss
drho_h/dt = (q4/tau_form)*rho - rho_h/tau_loss
```

K_coag and K_coal are negative. The loss terms with `tau_loss` apply only at p > p_deep. Collisions do not change rho_h.

The equations for q3, q4 and rho_h are linear and do not depend on N, so they have an exact solution (`exact_mass`). Only N is integrated. With `exact_sol = .False.` DLSODE integrates all four tracers. `Prod_in` and the timescales must be constant within a call.

In steady state, and if transport is slower than the precursor timescales, a fraction 1/((1 + tau_act/tau_decay)(1 + tau_form/tau_decay)) of the precursor mass becomes haze.

### Rates

| Process | Formula | Routine |
|---|---|---|
| Precursors and haze mass | exact solution, sums of exponentials | `exact_mass`, `exp_int` |
| Production | monomers of radius `r_mon` from the activated precursor | `RHS_mom` |
| Coagulation | Brownian, Moran (2022) interpolation between continuum and free molecular | `calc_coag` |
| Coalescence | dN/dt = -2 pi r_h^2 dv E N^2, dv = 0.5 v_f, E from Vallee et al. (2018) with the critical Stokes number of Slinn (1983), E = 1 for Kn > 2 | `calc_coal`, `coal_eff` |
| Settling | Stokes x slip factor (Jung et al. 2012) x Reynolds correction (Ohno et al. 2018) | `RHS_mom`, `mini_haze_vf` |
| Viscosity | per gas from the diameter and Lennard-Jones energy, Davidson (1993) mixing rule | `eta_construct` |
| Opacity | LX-MIE (Kitzmann & Heng 2018) at r_h, Rayleigh for x < 0.01 | `opac_mie` |

Details that are easy to break:

- **Speed difference** for coalescence is 0.5 v_f, as for the mono schemes of mini_cloud.
- **Settling** in `RHS_mom` and `mini_haze_vf` must stay the same formula. Both use rho_d - rho, in the Reynolds term too.
- **Mean mass** is at least `m_mon` in `RHS_mom`. `mini_haze_vf` and `opac_mie` use a minimum radius of 1 nm instead, the same as long as `r_mon` = 1 nm.

## 5. Numerics

| Item | Setting |
|---|---|
| Solver | `q(1)`: DLSODE, `mf = 22` (stiff, internal finite difference Jacobian). `q(2)`-`q(4)`: exact solution, or DLSODE with `exact_sol = .False.` |
| Relative tolerance | 1e-5, or 1e-3 with `exact_sol = .False.` |
| Absolute tolerance | `q(1)`: 1e-7 g-1. Others, if integrated: 1e-30 |
| Tracer floor | `q0_floor` = 1e-7 g-1 for `q(1)`, `tracer_floor` = 1e-30 for the others |
| No settling below | `q(2)` = 2e-30, N = 1e-20 cm-3 or rho_h = 1e-40 g cm-3 |
| No opacity below | N = 1e-10 cm-3 |
| Mie limits | size parameter 1000, single scattering albedo 1 - 1e-6 |
| Failed steps | restart from the last good state, up to 3 times, then a message and `ierr` /= 0 |
| Test case splitting | half settling, half diffusion, microphysics, half diffusion, half settling |
| Settling | `vert_adv_csl_mass`, conservative semi-Lagrangian |
| Diffusion | `vert_diff_imp`, Crank-Nicolson, zero flux at the top, fixed `q0` at the bottom |

Rules:

1. **Never change `y` inside `RHS_mom`.** It is the trial state of the solver.
2. **Keep the rates smooth.** A switch or a hard limit in `RHS_mom` makes the Jacobian poor and the solver slow. Use `smootherstep` or a taper. The `p_deep` switch is fine, as p is constant within a call.
3. **Keep the tracer floor at 1e-30.** A floor of 1e-37 (as in mini_cloud) made example 2 1.6-2.4 times slower and changed N by 1-1.4%, by a different amount in each run. Keep `q0_floor` above `tracer_floor`/`m_mon`, so that layers without haze have the monomer mass.
4. **Thread safety.** Module variables that change per layer must be `threadprivate`. `xsetf` is called once, in a critical section. Compile every file with the same OpenMP flag.
5. **Keep the relative tolerance at 1e-5 for the exact solution.** With 1e-3 the largest error of N in example 2 is 4%, with 1e-5 it is 0.3%.
6. **Equal timescales.** `exp_int` and `exact_mass` must work for equal loss rates, as `tau_act` = `tau_form` in the test cases.
7. **The exact solution needs a haze mass that does not depend on N or size.** If condensation, evaporation or a size dependent loss is added, integrate number and mass together: use `exact_sol = .False.` and add the terms to `RHS_mom`.
8. `opac_mie` reads the n,k tables again if the species or wavelengths change.

## 6. Coding style

Follow the code that is already there.

- Fortran 2008, free form, two space indent, `implicit none`, `real(dp)` and `_dp` on every constant.
- Short comments that label the next step, with units and the reference where useful:

```fortran
!! Mean mass of particle
m_h = max(rho_h/N_h, m_mon)

!! Cunningham slip factor (Jung et al. 2012)
beta = 1.0_dp + Kn*slip_A(Kn)
```

- `!!` labels a routine or a step. `!` gives units or a short note at the end of a line.
- Do not put explanations, derivations, test results, dates, item numbers or the history of a change in the source.
- Leave the author's own notes and commented-out lines as they are.
- British spelling. No one-off helper routines or extra layers of abstraction.
- Every physical constant and fit needs a source. Do not add values from memory: ask, or give the reference.

### Shared code with mini_cloud

mini_haze follows `src_mini_cloud_2_mono` in [mini_cloud](https://github.com/ELeeAstro/mini_cloud). A fix to a shared file or routine should be made in both codes. Check with `md5` or a diff of the routine.

| Identical to `src_mini_cloud_2_mono` | |
|---|---|
| Files | `cli_progress_mod.f90`, `lxmie_mod.f90`, `vert_adv_csl_mass_mod.f90`, `vert_diff_imp_mod.f90`, `dlsode.f` |
| Routines | `coal_eff`, `smootherstep`, `slip_A` |
| Same physics, different names | `calc_coag`, `calc_coal`, `eta_construct`, settling velocity, `opac_mie` (plus the nk table cache) |

## 7. How to change the code

1. Say what you plan to change and why, with the equation. **Physics changes need approval from the user first.**
2. Try it in a copy of the repository.
3. Test (below) and report what changed in numbers, including what got worse.
4. Update `README.md` and this file if an interface, process or limit changed.
5. Commit only when asked. Do not push unless asked.

To add a haze species for the opacity, add the n,k table to `nk_tables/` and a case in `read_nk_tables`.

### Tests

| Check | Expect |
|---|---|
| `make debug`, both examples, about 500 steps | no traps |
| `exact_sol = .False.`, example 2 | N within about 2%, haze mass within 0.1% |
| Default test cases | `Incomplete integrations: 0`, no NaN |
| Change meant to have no effect | byte-identical output, or within rounding (about 1e-9) |
| Run time of example 2 | about 30 s on 8 threads, report any change |

## 8. Known limits and open problems

Tell the user if their question depends on one of these.

| Where | Problem |
|---|---|
| Size distribution | monodisperse, all particles have the mean mass |
| Shape | compact spheres only, no fractal aggregates |
| Production | prescribed by the host, `Prod_in`, no link to the photochemistry |
| Condensation | no condensation onto the haze |
| Thermal decomposition | a step at `p_deep` with one timescale, not a function of T |
| Minimum radius | `mini_haze_vf` and `opac_mie` use 1 nm, not `r_mon` |
| Coalescence | E (Vallee et al. 2018) is not checked against the paper. It is lower than Slinn (1983) and Guillot et al. (2014): 0.18, 0.40 and 0.75 at Stk = 2 |
| Optical constants | `Tholin` and the other tables are given without references in the code |
| `src_bin` | unfinished, does not compile |

## 9. Working with the user

- The user is the scientist and makes the physics decisions. Give a recommendation with the reason and the size of the effect.
- Separate what was measured in a run, what was derived, and what is a guess.
- Do not invent references, constants or test results. If a run failed or was not done, say so.
- Keep answers short and in plain language, with units.
