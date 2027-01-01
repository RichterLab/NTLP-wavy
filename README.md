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
In `&physical_params`, `zw1` sets the first vertical face height of the
reference grid in meters and defaults to `1.0`.

For a wave ramp from flat turbulence, set `path_ran` to a flat ze7 volume
generated with temperature and humidity on the same grid and domain.
Set `iti = 0`, `itn = 0`,
`path_res = ''`, `iflat = 2`, and `i_move_step = 1`. The solver loads the
flow fields and starts the clock at zero using the geometry and forcing in
`params.in`. Set `path_seed` to a fresh output directory for histories,
slices, and checkpoints, and create that directory before launch. The
Imelda-based spectrum uses `i_spec = 2`. Set the delay and duration in
seconds with `wave_ramp_delay` and `wave_ramp_duration`. The ramp clock
starts at the beginning of `i_move_step` for both fixed and adaptive timesteps.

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

## ra6 surface layer

Set `icase = 2` in `&computational_params` for the pressure-driven surface
layer. The solver applies `dpdx_con / zl` as a streamwise acceleration and
uses the wind-tunnel profile for a fresh start. `fcor` defaults to zero in
this mode. Set `ibuoy = 0` to match Peter's `ra6` buoyancy setting. The
default `icase = 1` uses geostrophic forcing for `ze7`.

For Peter's `ra6` grid, set `nzg1 = maxnz = 128` in `src/modules.F` and
rebuild on the cluster. The horizontal counts are 512 in both cases. Use
`nzg1 = maxnz = 512` for a `ze7` build.

Start `ra6` with `iflat = 0`, `i_move_step = -1`, and both input volume
paths blank. After the flat flow has developed, point the wave-run input's
`path_ran` at a saved flat volume from that build. Set `iflat = 2`,
`i_move_step = 1`, `spinup_heat_steps = 0`, and `wave_cutoff_divisor = 9`.
Use separate output directories for the flat run and the wave ramp.

## Pressure preconditioner

Set `pressure_preconditioner` in `&computational_params` for either `icase`.
`'g33_mean'` is the default and uses the horizontal mean of the metric at
each vertical level. `'g33_max'` uses the horizontal maximum, as in
Peter's `tb6`. Both reduce the metric at cell centers before interpolating
to faces. Use `'avg_j_i'` for the original `ra6` coefficient based on the
mean layer stretch.

## Humidity and surface exchange

The second transported scalar is specific humidity in kg/kg. For a flat
start, `initial_specific_humidity` sets the value below
`initial_boundary_layer_height`. Above that height the initial profile
uses `free_atmosphere_humidity_gradient` in (kg/kg)/m. Set
`surf_p` in Pa for saturation and the reference-pressure RH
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
omitted, it takes the value of `zo`.

`ibuoy_moist = 1` in `&computational_params` is the default and uses virtual
potential temperature for vertical momentum, surface stability, and
SGS and resolved TKE buoyancy. Set it to `0` for temperature-only
buoyancy while retaining humidity transport and vapor exchange at the
wall. `ibuoy = 0` disables buoyancy in either mode.

The solver requires two-scalar volumes for `path_ran` and `path_res`.
Generate a new flat spin-up volume with this solver before the wave ramp.
Use new output directories for the two runs. Humidity diagnostics in
`history.nc` include specific humidity `qxym`, its variance `qps`, relative
humidity `rhxym`, and vapor flux profiles `wqle`, `wqsb`, and `wq_tot`.
Surface diagnostics are `tsfc`, `wtsfc`, `qsfc`, and `wqsfc`.
The air temperature profile `tempxym` and both RH diagnostics use a dry-adiabatic
hydrostatic reference profile anchored at `t00` and `surf_p` at zero
height. `txym` holds potential temperature.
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

## Seeded droplets

Particles are disabled by default. To enable fixed-size droplets,
append `&particle_params` after `&wave_params` in the external `params.in`.
If `&probe_params` is also present, either optional group can come first.
Use `icase = 1` and `iti = 0`. For a flat wall, set `iflat = 0` and
`i_move_step = -1`. For a directional ramp, use the flat `path_ran` volume
and wave settings described above. Set `ifix_dt = 0` for adaptive timesteps
or `ifix_dt = 1` for fixed timesteps. Particle-enabled checkpoint continuation
requires future particle checkpoint support.

```fortran
&particle_params
  particles_enabled = .true.
  particle_count = 1000
  particle_radius = 5.0e-5
  particle_seed = 42
  particle_interval = 0.25
/
```

With positions omitted, `particle_count` is the total number of droplets
across all ranks. Initial positions are uniform in the physical volume
where the centers clear the surface and lid by one radius. All droplets
start at rest. `particle_seed` defaults to `1`. With the same build, seed,
count, and geometry, the initial positions by ID are reproducible across
MPI layouts. The seed is recorded in `particles.nc` for random starts.

For a regression case, supply explicit positions for up to 32 droplets.
The entries are `(x,y,z)` in meters, and their order sets particle IDs.
Horizontal coordinates wrap periodically. Initial velocities default to
zero and use m/s. Both initialization modes use one radius in meters.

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

Droplets advance once per fluid step with the NTLP-flat split update.
Position uses the old droplet velocity. Velocity uses backward Euler with
Stokes drag, a fixed air dynamic viscosity of `1.8e-5 Pa s`, a fixed droplet
density of `1025 kg m-3`, and downward gravity. The sampler uses Cartesian
velocity from the completed fluid step. MPI ranks transpose the velocity
into full-height horizontal tiles and exchange the edges and corner needed
for local trilinear interpolation. Ranks store and advance their own droplets
and transfer records when droplets cross tile boundaries. On the ramp the
sampler uses physical cell-center heights from the mesh used by the fluid step.
Below the first cell center, the sampled vertical velocity blends linearly to
the wall's vertical speed. The horizontal components there and all components
above the last center use the nearest center values.

First wall or lid contact ends a trajectory. For a wave, wall contact uses
vertical clearance equal to the radius. The contact search follows the
droplet across horizontal cells and uses bilinear surface height in `x,y`
with linear interpolation between the step's start and end surfaces.

The solver replaces `particles.nc` under `path_seed` on an enabled fresh
start. The file contains one row per observation, with `particle_id`,
`step`, `time`, position `x,y,z`, velocity `u,v,w`, `radius`, `surface_height`,
and `status`. The surface height is evaluated at the recorded position and time.
Status values are `0` for active, `1` for wall contact, and `2` for lid
contact. Active tracks are sampled at initialization, on the first
completed step reaching each `particle_interval` target in model seconds,
and at the final completed step. A contact record is written at the
calculated crossing time regardless of the trajectory interval.

### Droplet evaporation

Set `particle_evaporation = .true.` in `&particle_params` to enable the
coupled backward-Euler radius and temperature update. The default is off.
`particle_radius` sets the initial wet radius, and `particle_salinity`
sets the initial salt mass per kilogram of reference liquid (default
`0.035`). The reference liquid mass is initial volume times liquid density.
Droplet temperature starts at the
local air temperature. The model holds salt mass fixed and limits the
radius to the dry salt radius.

The update uses ze7's sampled potential temperature and specific humidity
and its dry-adiabatic reference pressure at the droplet's physical height.
The transfer law uses vapor per unit dry air mass. The fluid equations are
Boussinesq and receive no mass, heat, or momentum from the particles.

Drag and the contact search use the radius at the beginning of the particle
step. The radius and temperature solve uses the time elapsed up to contact,
or the full step for surviving particles. Any contact caused by growth in
the split update is checked at the end of the step. An unsuccessful solve
keeps the previous radius and temperature and is counted in the run log.

With evaporation enabled, `particles.nc` also includes `droplet_temperature`,
`air_temperature`, `air_pressure`, `air_specific_humidity`, `air_density`,
`contact_radius`, and `evaporation_failed`. The `air_*` fields describe the
air sampled for the update, at the droplet's pre-update position, or its
seed position for the initial record. `contact_radius` records the radius
used when locating contact and is zero on active records. `evaporation_failed`
is `1` when the update ending at that record failed and `0` otherwise.

### Andreas/Ortiz-Suslow spray and deposition

Spray is off by default. For a spray-only start, set `particle_count = 0`
and omit explicit seed positions. For example, add these settings to
`&particle_params`:

```fortran
  particles_enabled = .true.
  particle_count = 0
  particle_seed = 42
  spray_enabled = .true.
  spray_multiplicity = 1.0e11
  spray_start_time = 0.0
  spray_launch_height = 0.01
  spray_launch_speed = 3.0
```

The source uses the CM1LP testcase 15 number spectrum, with the Andreas
formulation and the Ortiz-Suslow large-drop tail. The input wind is the
horizontal average of wind speed at 10 m above the local surface. The
solver interpolates the resolved horizontal wind in physical height and
uses a neutral log profile where 10 m is below the first cell center.
The spectrum uses wind speeds up to 50 m/s and 100 logarithmically spaced
initial wet radius bin centers from 2 to 500 µm. The solver samples wet
radii uniformly within the selected bins. The CM1LP fit gives a nonzero
small-droplet flux at zero wind speed.

The domain-wide physical ejection rate is the integrated number flux times
`xl*yl`. Each tracked spray parcel represents `spray_multiplicity` physical
droplets. Choose that value explicitly when enabling spray. A value of 1
tracks every physical droplet. The illustrated multiplicity is for a large
domain and the resulting parcel rate depends on the wind and domain area.
Remove `spray_rate` from existing namelists. `particle_count` and
`particle_radius` apply to initial seeds, which have unit multiplicity.

The source accrues over the part of each timestep after `spray_start_time`
and carries fractional births forward. Parcels are born at the step boundary
with uniform horizontal locations and the configured `particle_salinity`.
The radius and `spray_launch_height` set the center's height above the local
surface, and `spray_launch_speed` is the upward speed relative to the
surface's vertical motion. Newborns start at the configured surface
temperature and first advance on the next step.

`particles.nc` includes birth time, multiplicity, and per-droplet water and
salt masses. Births and first contacts are recorded even between scheduled
trajectory samples. In `spray_budget.nc`, seeded, emitted, deposited, and lid-exit totals are
cumulative, while airborne values are the current inventory. Count variables
count tracked parcels, and mass variables include multiplicity.
`spray_u10` records the uncapped mean wind used as input, and
`spray_number_flux` records physical droplets per square meter per second.
Before the source starts, the wind diagnostic is missing and the flux is zero.
Deposition uses the first-contact position, time, and post-update droplet mass.
Water mass is the reference liquid density times the volume left after
subtracting the dry salt volume. `water_to_air_mass` is a diagnostic of
net evaporation, with condensation contributing negatively. The count,
water, and salt balance errors should be zero to numerical tolerance.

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

## Fixed-height probes

To write `cm1out_probe.nc` in `path_seed`, add `&probe_params` after
`&wave_params` in `params.in`.

```fortran
&probe_params
  probe_interval = 1.0         ! Shared sampling interval in model seconds.
  probe_start_time = 0.0      ! Optional earliest output time in seconds.
  probe_i = 10, 30             ! One-based x indices.
  probe_j = 20, 40             ! One-based y indices.
  height_above_wave = 2.0, 5.0 ! Paired probe heights in meters.
/
```

This example samples a pair at each height in each of the four grid
columns on every eligible output step. The `_zeta` fields, such as `w_zeta`,
hold the requested clearance above the instantaneous wave surface. The `_z`
fields, such as `w_z`, hold the same nominal height above mean sea level
(`z = 0`). Both sets use vertical interpolation between physical cell centers.
Fixed-height probes at or below the wave surface read as missing. Flow
values are also missing when the target cannot be bracketed by air cell centers.
The two sets share the horizontal coordinates, `surface_height`, and `time`.
Probe `time` records the end of the completed step. Set `probe_interval = 0.0`
or omit `&probe_params` to disable this output.

A fresh start replaces the probe file. A full restart appends when the file
uses the paired variables, the probe locations match, and the file ends at
or before the checkpoint step. Use a new output directory when restarting
from a run with the older, unsuffixed probe output.

`ExRun_Mono`, `ExRun_Real`, and `copyRun` describe the earlier spray solver's
run setup. Use the `ze7` namelist for this fluid-only branch.
