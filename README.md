# NTLP-wavy

Build from the repository root on ND CRC with GNU Make, the Intel Fortran MPI
wrapper, and NetCDF-Fortran.

```sh
module load intel
module load netcdf/4.9.2/intel/24.2
module load intelmpi
make -C src
```

The executable is `src/lesmpi.a`. The Makefile defaults to
`mpiifort -fc=ifx` and gets NetCDF-Fortran flags from `nf-config`. If the
cluster module sets `NETCDFBASE`, Make uses its include and library
directories instead. The `ze7` solver uses MKL's FFTW interface. The defaults
use the headers under `MKLROOT` and link with `-qmkl`. Pass `MKL_FFLAGS` and
`MKL_LIBS` to Make if the cluster uses different include or link flags.
Keep 4-byte default integers, 8-byte default reals, and byte-based Fortran
record lengths when choosing compiler flags.

## ze7 wave ramp

Keep `params.in` and `les.run` in a separate run directory on CRC. In
`les.run`, point to the repository's `src/lesmpi.a` and pass the run
directory's `params.in` as its argument. Submit with `qsub les.run` from
the run directory.

`ncpu_s` sets the number of MPI ranks per horizontal slab. The total rank
count must be a multiple of `ncpu_s`, and the slabs must divide the vertical
grid evenly. The mesh is built at Peter's 512 × 512 × 512 size.

For a wave ramp from flat turbulence, set `path_ran` to a flat ze7 volume
generated with temperature and humidity on the same grid and domain.
Set `iti = 0`, `itn = 0`,
`path_res = ''`, `iflat = 2`, and `i_move_step = 1`. The solver loads the
flow fields and starts the clock at zero using the geometry and forcing in
`params.in`. Set `path_seed` to a fresh output directory for histories,
slices, and checkpoints, and create that directory before launch. The
Imelda-based spectrum uses `i_spec = 2`. Set the delay and duration in
seconds with `wave_ramp_delay` and `wave_ramp_duration`.

For a flat start from prescribed profiles, clear both `path_ran` and
`path_res`, set `iti = 0`, `iflat = 0`, and `i_move_step = -1`, and choose
a fresh output directory. For a full checkpoint restart, clear `path_ran`,
set `path_res` to the volume, and set `iti` and `itn` to the saved step and
checkpoint number. The full restart also reads the `.con` companion. Keep
the wave-start step and seed when continuing an existing wavy run.

The standard run log goes to stdout. Set `idebug = 1` in
`&computational_params` to also write a diagnostic `.mp.#####.out` file
for each MPI rank in `path_seed`. The default `idebug = 0` skips those
per-rank files.

## Humidity and surface exchange

The second transported scalar is specific humidity in kg/kg. For a flat
start, `initial_specific_humidity` sets the value below
`initial_boundary_layer_height`. Above that height the initial profile
uses `free_atmosphere_humidity_gradient` in (kg/kg)/m. Set
`surface_pressure` in Pa for saturation and the reference-pressure RH
diagnostic. The standard `iradup = 0` lid extrapolates the horizontal-mean
gradient from the top two interior levels separately for each scalar.

In `&computational_params`, `isfc = 0` prescribes the heat flux and the wall
model diagnoses the wall temperature. `isfc = 1` prescribes
`surface_temperature` from `&physical_params` in K and the wall model
diagnoses the heat flux. The spin-up heat flux applies in flux mode. In
both modes, the wall model computes vapor flux from saturation at the
resulting local wall temperature. Set `zo` in `&physical_params` for
momentum roughness and `zos` for the shared heat and vapor roughness,
both in meters. `zo` replaces the former `roughness` input. If `zos` is
omitted, it takes the value of `zo`. Humidity is transported as a passive
scalar, and the buoyancy and stability terms use potential temperature.

The solver requires two-scalar volumes for `path_ran` and `path_res`.
Generate a new flat spin-up volume with this solver before the wave ramp.
Use new output directories for the two runs. Humidity diagnostics in
`history.nc` include specific humidity `qxym`, its variance `qps`, relative
humidity `rhxym`, and vapor flux profiles `wqle`, `wqsb`, and `wq_tot`.
Surface diagnostics are `tsfc`, `wtsfc`, `qsfc`, and `wqsfc`.
The air temperature profile `tempxym` and both RH diagnostics use a dry-adiabatic
hydrostatic reference profile anchored at `reference_temperature` and
`surface_pressure` at zero height. `txym` holds potential temperature.
`viz.nc` includes `qv` and `rh` slices for each selected orientation.
Both files report relative humidity in percent.

## Run length and output cadence

In `&step_params`, set `itmax` to the final step number and optionally
set `tmax` to the final model time in seconds. The solver stops after the
first completed step that reaches either limit. `tmax = 0.0` disables the
time limit. On a full restart, `tmax` uses the saved model clock. Output
on the final step follows the regular schedule.

In `&step_params`, set `itape` for checkpoints, `ihst` for `history.nc`,
and `iviz` for `viz.nc`. All three intervals are in model seconds. Set
`ihst` or `iviz` to zero or a negative value to disable that output.
`itape` must be positive.

A fresh start, including a start from `path_ran`, overwrites any existing
`history.nc` or `viz.nc` when that output is first opened. A full checkpoint
restart appends to compatible files that end at or before the checkpoint
step and creates any enabled output file that is missing.

`checkpoint_start_time`, `history_start_time`, and `viz_start_time` are
optional gates in model seconds and default to `0.0`. For example,
`iviz = 10.0` and `viz_start_time = 95.0` give the first slice target at
100 seconds. The solver writes on the first completed step that reaches
each eligible target, with at most one write per stream per step. A full restart
continues from the checkpoint's model clock. A volume-only start begins
at zero. For NetCDF records, `time + dt` gives the completed step's time.

When updating an older `params.in`, remove `itstr`, `it_his`, and `it_viz`.
Convert the old interval values from steps to seconds when choosing the
new settings. `itmax` and `imean` still count steps.

## Seeded droplets over a flat wall

Particles are disabled by default. To enable a few fixed-size droplets,
append `&particle_params` after `&wave_params` in the external `params.in`.
Use `iflat = 0` and `i_move_step = -1`. Both profile starts and starts from
`path_ran` are supported with `iti = 0`. Particle-enabled checkpoint
continuation requires future particle checkpoint support.

```fortran
&particle_params
  particles_enabled = .true.
  particle_count = 2
  particle_radius = 5.0e-5
  particle_interval = 0.25
  particle_position(:,1) = 10.0, 10.0, 1.0
  particle_position(:,2) = 12.0, 10.0, 2.0
  particle_velocity(:,2) = 1.0, 0.0, -0.1
/
```

Provide one `(x,y,z)` position in meters for each seed. Seed order sets
particle IDs. Horizontal coordinates wrap periodically, and seed centers
must clear the wall and lid by more than one radius. Initial velocities
default to zero and use m/s. The input supports 1 to 32 seeds with a common
radius in meters. Adjust the example heights to fit your case.

Droplets advance once per fluid step with the NTLP-flat split update.
Position uses the old droplet velocity. Velocity uses backward Euler with
Stokes drag, a fixed air dynamic viscosity of `1.8e-5 Pa s`, a fixed droplet
density of `1025 kg m-3`, and downward gravity. The sampler uses Cartesian
velocity from the completed fluid step. MPI ranks transpose the velocity
into full-height horizontal tiles and exchange the edges and corner needed
for local trilinear interpolation. Ranks store and advance their own droplets
and transfer records when droplets cross tile boundaries. Below the first
cell center, the sampled vertical velocity goes linearly to zero at the wall.
The horizontal components there and all components above the last center use
the nearest center values. First wall or lid contact ends a trajectory.

The solver replaces `particles.nc` under `path_seed` on an enabled fresh
start. The file contains one row per observation, with `particle_id`,
`step`, `time`, position `x,y,z`, velocity `u,v,w`, `radius`, and `status`.
Status values are `0` for active, `1` for wall contact, and `2` for lid
contact. Active tracks are sampled at initialization, on the first
completed step reaching each `particle_interval` target in model seconds,
and at the final completed step. A contact record is written at the
calculated crossing time regardless of the trajectory interval.

## Visualization slices

The solver writes `viz.nc` in `path_seed`. Use `viz_i`, `viz_j`, and `viz_k` in
`&computational_params` to select one-based YZ, XZ, and XY indices.
Omit an orientation or set its list to zero to skip it when
another orientation is selected. If all three lists are omitted, the solver
uses Peter's original slice locations.

For contours, pair `u_xz` or `theta_xz` with `x` and `z_phys_xz`, for example.
The file contains the computational levels `zeta`, the selected indices and
coordinates, and the physical heights on each output step. XY slices follow
the moving grid at fixed `zeta`. `surface_height` gives the waterline, and
`z_face_*` gives the upper-face heights used for grid speed and vertical
flux velocity. A restart can append to an existing `viz.nc` when the grid and
slice selections match and the file ends at or before the checkpoint step.

`ExRun_Mono`, `ExRun_Real`, and `copyRun` describe the earlier spray solver's
run setup. Use the `ze7` namelist for this fluid-only branch.
