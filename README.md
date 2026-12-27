# mini_haze

mini_haze is an efficient time-dependent photochemical haze formation scheme for exoplanet atmospheres, using the mass moment method.

The code is under active development, expect bug fixes, improvements and updates.

## Schemes

| Directory | Size distribution | Tracers | Status |
|---|---|---|---|
| `src_mom` | monodisperse, two moments | 2 haze moments + 2 precursors | recommended |
| `src_bin` | size bins | bins + 2 precursors | unfinished, does not compile yet |

[AGENTS.md](AGENTS.md) is a guide for LLM coding agents, with the theory, numerics, coding style and known problems in one place.

## Microphysics

`src_mom` includes:

| Process | Treatment |
|---|---|
| Production | precursor molecules are produced at a given rate, activated, then form haze monomers. Both precursors also decay |
| Coagulation | Brownian, interpolated between the continuum and free molecular limits (Moran 2022) |
| Coalescence | gravitational, collision efficiency of Vallee et al. (2018) with the critical Stokes number of Slinn (1983) |
| Settling | Stokes drag with a slip correction (Jung et al. 2012) and a Reynolds number correction |
| Thermal decomposition | haze is removed at `p > p_deep` on the timescale `tau_loss` |
| Opacity | Mie theory (LX-MIE, Kitzmann & Heng 2018) at the mean particle size, single scattering albedo limited to 1 - 1e-6 |

- The haze mass and the precursors have an exact solution, only the number density is integrated (DLSODE). `exact_sol = .False.` integrates all four tracers.
- Compact spherical particles, all of the same size in each layer.
- No condensation onto the haze.
- The precursors are gas: they diffuse but do not settle.
- The known limits are listed in [AGENTS.md](AGENTS.md).

## Requirements

- gfortran with OpenMP, and make
- Python 3 with numpy and matplotlib for the plotting scripts

## Running the test cases

From the repository root:

```
cd src_mom
make
cd ..
./mini_haze
```

Run from the repository root, as `nk_tables/` and the output files are relative to it. Set `OMP_NUM_THREADS` to choose the number of threads. `make debug` builds with bounds checks and floating point traps.

Choose the test case with `example` at the top of `src_mom/main.f90`, with the time step `t_step` and number of steps `n_it`:

| `example` | Test | Output | Plot |
|---|---|---|---|
| 1 (default) | single layer in time | `mom_test.txt`, `mom_opac_test.txt` | `plot_mom_output.py` |
| 2 | isothermal 1D column with settling and diffusion | `mom_column.txt`, `mom_column_opac.txt` | `plot_mom_column.py` |

The column takes about 6e8 s to reach a steady state, e.g. `t_step = 5000.0_dp` and `n_it = 120000`. This takes about 30 s on 8 threads.

## Coupling to a host model

The scheme works on one layer at a time. The host model transports the tracers and calls the microphysics for each layer and time step:

```fortran
use mini_haze_i_dlsode_mom_mod, only : mini_haze_i_dlsode_mom, &
  & Prod_in, r_mon, rho_d, p_deep, tau_loss, tau_act, tau_decay, tau_form
use mini_haze_vf_mod, only : mini_haze_vf
use mini_haze_opac_mie_mod, only : opac_mie

! Settling velocity
call mini_haze_vf(T, p, grav, mu, VMR, rho_d, sp_bg, q(1), q(2), vf)

! Microphysics over one time step
call mini_haze_i_dlsode_mom(4, T, p, mu, grav, VMR, t_step, sp_bg, q, ierr)

! Opacity
call opac_mie(1, sp, T, mu, p, q(1), q(2), rho_d, n_wl, wl, k_ext, alb, gg)
```

| Variable | Meaning | Units |
|---|---|---|
| `T`, `p`, `grav` | temperature, pressure, gravity | K, Pa, m s-2 |
| `mu` | mean molecular weight of the gas | g mol-1 |
| `VMR(:)`, `sp_bg(:)` | volume mixing ratio and name of each background gas | |
| `t_step` | time step | s |
| `q(1)` | haze number density / gas mass density, N/rho | g-1 |
| `q(2)` | haze mass mixing ratio | g g-1 |
| `q(3)`, `q(4)` | precursor and activated precursor mass mixing ratio | g g-1 |
| `vf` | settling velocity of `q(1)` and `q(2)`, positive downward | cm s-1 |
| `ierr` | 0 if the integration reached the end of the time step (optional) | |
| `sp(1)` | haze optical constants, `Tholin`, `Tholin_He22`, `Tholin_He23_300`, `Tholin_He23_400`, `Tholin_CG22_0.625`, `Tholin_CG22_1.0`, `Tholin_CG22_inf`, `Soot_Lavvas` or `S8` | |
| `wl(:)` | wavelengths | um |
| `k_ext`, `alb`, `gg` | extinction opacity, single scattering albedo, asymmetry factor | cm2 g-1 of gas, -, - |

Haze parameters, set as module variables before the call:

| Variable | Meaning | Units |
|---|---|---|
| `Prod_in` | precursor production rate, as mass mixing ratio | s-1 |
| `r_mon`, `rho_d` | monomer radius, haze bulk density | cm, g cm-3 |
| `tau_act`, `tau_form` | activation and haze formation timescales | s |
| `tau_decay` | decay timescale of both precursors | s |
| `p_deep`, `tau_loss` | haze is destroyed at higher pressures than this, and its timescale | Pa, s |

- All reals are double precision. `sp_bg` is `character(len=20)`.
- The haze parameters are separate for each OpenMP thread. Set them inside the parallel region, or use `copyin`, as in example 2.
- In steady state, a fraction `1/((1 + tau_act/tau_decay)(1 + tau_form/tau_decay))` of the precursor mass becomes haze, if transport is slower than the precursor timescales. This is about 1e-4 for the values in the test cases.
- The precursors do not settle, only diffuse.
- `exact_sol` (module variable, default `.True.`) chooses the exact solution for `q(2)`-`q(4)`. Set it once, before any parallel region, it is shared between threads.
- `Prod_in` and the timescales must be constant within a call, as the exact solution assumes this.
- All tracers are per gas mass, transport them as they are.
- Older versions used N/n_gas for `q(1)`. To convert old restart or output files, divide by `mu*amu`, amu in g.
- Keep tracers positive after transport, the test cases use a minimum of `q0_floor` = 1e-7 g-1 for `q(1)` and 1e-30 for the others.
- Example 2 splits each step into half steps of settling and diffusion on either side of the microphysics.

## Citation

If you use mini_haze, please cite [Lee et al. (2026)](https://doi.org/10.1051/0004-6361/202660641), A&A, 712, A58:

```bibtex
@article{Lee2026,
  author  = {{Lee}, Elspeth K. H. and {Steinrueck}, Maria E. and {Ohno}, Kazumasa and {Powell}, Diana and {Zhang}, Xi},
  title   = {{Three-dimensional temporal evolution of photochemical hazes in exoplanet atmospheres. I. Description and test application to HD 189733b}},
  journal = {Astronomy \& Astrophysics},
  year    = {2026},
  month   = aug,
  volume  = {712},
  pages   = {A58},
  doi     = {10.1051/0004-6361/202660641}
}
```
