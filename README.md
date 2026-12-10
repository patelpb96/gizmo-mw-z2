# GIZMO run: an idealised Milky Way progenitor at z ≈ 2

A small galaxy simulation run on a desktop with the public [GIZMO](https://github.com/pfhopkins/gizmo) code. This repository is the record of that run: the build flags, the parameter file, the script that makes the initial conditions, GIZMO's own timing and star-formation logs, and a movie. The snapshots themselves (7.9 GB) are not here.

![Final frame of the movie: gas and stars face-on and edge-on, with the star formation rate](frames/frame_0100.png)

*Final frame of [mw_z2_progenitor.mp4](mw_z2_progenitor.mp4), at t = 150 Myr (first run, see "The two runs").*

## What this is, and what it is not

- **An isolated, idealised disc galaxy.** A dark-matter halo, a stellar disc and bulge, a gas disc and hot halo gas are drawn from analytic profiles by [`scripts/make_mw_z2_ics.py`](scripts/make_mw_z2_ics.py). The masses are chosen to resemble a Milky Way progenitor at redshift 2 (halo mass 3×10¹¹ M☉).
- **Not cosmological.** There is no cosmic expansion, no gas accretion and no mergers (`ComovingIntegrationOn 0`). "z ≈ 2" names the epoch the masses were chosen for. The redshifts printed on the figures are computed from the elapsed time.
- **Not a FIRE simulation.** The FIRE stellar-evolution and radiation modules (`GALSF_FB_FIRE_*`) are not switched on. Feedback is GIZMO's mechanical supernova module only.
- **Short and low resolution.** 150 Myr, 487,040 particles, gas particle mass 1.33×10⁵ M☉.
- **One realisation.** One random seed (42). No resolution or convergence study was done.

## Provenance

I set this run up and ran it on 2026-10-13 through an AI coding agent. I chose the goal and the steps and prompted for them. The agent wrote the scripts in `scripts/`, built the code and ran it. I did not hand-set the initial conditions or tune the parameters. This README was drafted with an AI assistant from the files in this folder, and the numbers in it were read from those files.

## Initial conditions

| Component | Profile | Mass (M☉) | Particles |
|---|---|---|---|
| Dark-matter halo | Hernquist, matched to an NFW halo with M200 = 3×10¹¹ M☉ and concentration 4.5; cut at 10 scale radii | 2.3×10¹¹ sampled (2.8×10¹¹ total) | 231,404 |
| Stellar disc | exponential, scale length 1.6 kpc, sech² vertical profile | 1.0×10¹⁰ | 75,187 |
| Stellar bulge | Hernquist, scale radius 0.35 kpc | 2.8×10⁹ sampled (3.0×10⁹ total) | 22,556 |
| Gas disc | exponential, scale length 2.4 kpc, 10⁴ K | 1.6×10¹⁰ | 120,300 |
| Hot halo gas | beta-model in hydrostatic equilibrium, slow rotation | 5.0×10⁹ | 37,593 |

The gas disc is 55% of the disc-plus-bulge baryons. Dark-matter particles are 1.0×10⁶ M☉. Gas and disc-star particles are 1.33×10⁵ M☉ (bulge particles 1.25×10⁵ M☉). Force softening is 20 pc at minimum for gas (it adapts to the kernel size), 150 pc for dark matter and 30 to 40 pc for stars. The run starts straight from these initial conditions; there was no relaxation step first.

The particle totals (157,893 gas, 231,404 dark matter, 75,187 disc stars, 22,556 bulge stars) were read back from the first snapshot. The split of the gas into disc and halo is computed from the script.

## Code and build

- **GIZMO** commit `519be7d` (2026-10-04) of `pfhopkins/gizmo`, built on 2026-10-13. GIZMO is distributed under the GNU General Public License and is not copied here. The only local change is a system block in its Makefile: [`run-info/gizmo-makefile.patch`](run-info/gizmo-makefile.patch).
- **Compile flags** ([`scripts/Config.sh`](scripts/Config.sh)), with the meaning given in the GIZMO user guide:

| Flag | Meaning |
|---|---|
| `HYDRO_MESHLESS_FINITE_MASS` | meshless finite-mass hydrodynamics |
| `ADAPTIVE_GRAVSOFT_FORGAS` | gas softening length follows the kernel size |
| `COOLING`, `METALS`, `COOL_METAL_LINES_BY_SPECIES` | radiative cooling, metals, metal-line cooling by species |
| `GALSF`, `GALSF_SFR_CRITERION=(0+1)` | star formation with a density threshold and a virial criterion |
| `GALSF_FB_MECHANICAL` | mechanical (thermal plus momentum) supernova feedback |
| `RT_ISRF_BACKGROUND=1` | a uniform interstellar radiation field for photoelectric heating |
| `OUTPUT_TEMPERATURE`, `MULTIPLEDOMAINS=16` | output and load-balancing options |

- **Parameters**: [`scripts/mw_z2.params`](scripts/mw_z2.params). What the code actually read is in [`run-info/main-run/parameters-usedvalues`](run-info/main-run/parameters-usedvalues).
- **Environment**: conda-forge packages installed with micromamba: gcc 16.2.0, Open MPI 5.0.11, HDF5 2.2.0, GSL 2.8, FFTW 3.3.11, Python 3.14.8, numpy 2.5.4, h5py 3.16.0. Full list in [`run-info/environment.yml`](run-info/environment.yml).
- **Machine**: AMD Ryzen 7 8700F (8 cores, 16 threads), WSL2 on Windows 11, 12 MPI tasks.

## The two runs

Both runs use the same initial conditions and the same parameter file.

| | First run | Second run (main) |
|---|---|---|
| Metals in the snapshots | total metallicity only | 11 species |
| Time steps | 23,975 | 22,971 |
| Wall-clock time | 1,677 s (28 min) | 1,760 s (29 min) |
| Star particles formed | 48,021 | 54,018 |
| Stellar mass formed (M☉) | 5.85×10⁹ | 6.63×10⁹ |
| Snapshots | 101, 3.6 GB | 101, 4.3 GB |

The `Config.sh` of the first build was overwritten by the second and is not preserved. That the first run tracked total metallicity only is read from its snapshots. **The movie, the abundance figure and `stellar_summary.csv` come from the first run.** The flags, logs and timings described elsewhere in this README are the second run's unless stated.

## Where the time went (main run)

From [`run-info/main-run/cpu.txt`](run-info/main-run/cpu.txt), last entry:

| Part | Share of wall-clock time |
|---|---|
| Gravity tree | 39.9% |
| Hydrodynamics | 26.3% |
| Feedback loop | 14.8% |
| Domain decomposition | 9.5% |
| Cooling and chemistry | 2.5% |
| Everything else | 7.0% |

## What the code ignored in the parameter file

GIZMO reported 11 tags in `mw_z2.params` as "specified, but ... being ignored" ([`run-info/main-run/ignored-parameter-tags.txt`](run-info/main-run/ignored-parameter-tags.txt)). The reasons below are read from `core/begrun.cc` at the commit above.

| Tags | Why ignored | Effect |
|---|---|---|
| `CourantFac`, `ErrTolIntAccuracy`, `MaxRMSDisplacementFac` | read only when the code is built with `DEVELOPER_MODE` | the code defaults applied: 0.4, 0.02 and 0.25, where the file asked for 0.2, 0.01 and 0.1 |
| `ErrTolTheta`, `ErrTolForceAcc` | same | none: the defaults (0.7 and 0.0025) equal the file's values |
| `TimeBetStatistics` | same | no energy-statistics file was written |
| `SNe_Energy_Renormalization`, `StellarMassLoss_Rate_Renormalization`, `StellarMassLoss_Energy_Renormalization` | read only with `GALSF_FB_FIRE_STELLAREVOLUTION` | none in this build |
| `AGS_DesNumNgb`, `UnitMagneticField_in_gauss` | belong to options this build does not use | none in this build |

So the run used looser time-step settings than its parameter file suggests. The defaults are read from the source (lines 2626 to 2631); the run did not print the values it used.

## Results in brief

- **Star formation.** The main run formed 6.63×10⁹ M☉ of stars in 150 Myr, a mean of 44 M☉ per year. In the first run the rate peaks at about 90 M☉ per year in the first 15 Myr and then stays between about 20 and 70 (the panel in the movie).
- **Metallicity** (first run, [`stellar_abundance_vs_redshift.png`](stellar_abundance_vs_redshift.png)). The median metallicity of stars formed in the run rises from [Z/H] = -0.35 to -0.14. A tail of star particles reaches about ten times the solar metal fraction.

## Known limits

1. The accuracy settings in the parameter file were not applied (previous section). A rebuild with `DEVELOPER_MODE` would be needed to use them.
2. No metal-diffusion model is switched on (`TURB_DIFF_METALS` is off). That is a likely reason for the very metal-rich tail of star particles. It has not been tested.
3. The burst of star formation in the first 15 Myr starts from smooth initial conditions with no relaxation step. No attempt was made to separate that start-up transient from the later evolution.
4. The redshift labels use two slightly different cosmologies: the movie uses H0 = 70 and Ωm = 0.3, the abundance figure H0 = 67.7 and Ωm = 0.31.
5. The scripts that made `stellar_summary.csv`, the abundance figure and `run-info/snapshot_times.txt` are not in this folder, and the command that joined the frames into the movie is not recorded.
6. The shell scripts contain paths specific to the machine they ran on.
7. The snapshots, the restart files, the initial-conditions file (16 MB, made by the script with seed 42) and the full text log (23 MB) are not included.

## Files

```
scripts/
  Config.sh               compile flags
  mw_z2.params            parameter file of both full runs
  smoke.params            short test run used to check the build
  make_mw_z2_ics.py       initial conditions
  build.sh  run.sh  gen_ics.sh  py.sh  status.sh
  rebuild.sh  relink.sh  dbg.sh     left from debugging the build
  render_movie.py  inspect_snap.py
run-info/
  gizmo-version.txt       commit, build time, MPI tasks
  gizmo-makefile.patch    the local change to GIZMO
  environment.yml         package versions
  snapshot_times.txt      time and redshift label of each snapshot
  main-run/               parameters-usedvalues, ignored tags, cpu.txt, sfr.txt, MechFeedbackEvents.txt
  first-run/              cpu.txt, sfr.txt
frames/frame_0100.png     final movie frame
mw_z2_progenitor.mp4      movie, 101 frames, one per 1.5 Myr
stellar_abundance_vs_redshift.png
stellar_summary.csv       one row per snapshot, behind the abundance figure
```

## To run it again

The scripts assume GIZMO is cloned at `~/gizmo_mw/gizmo` inside WSL, a conda environment at `~/gizmo_mw/env`, and this folder at the Windows path written in them. Edit those paths first. Then, in order: `scripts/build.sh` (adds the Makefile block and builds), `scripts/gen_ics.sh` (writes the initial conditions), `scripts/run.sh mw_z2.params` (runs on 12 MPI tasks), and `scripts/py.sh render_movie.py` (renders the movie frames).

## Credits

GIZMO is by Philip F. Hopkins and collaborators: Hopkins 2015, MNRAS 450, 53 ([arXiv:1409.7395](https://arxiv.org/abs/1409.7395)). The mechanical feedback algorithm is described in Hopkins et al. 2018, MNRAS 477, 1578. The GIZMO user guide gives the full citation policy for each module.
