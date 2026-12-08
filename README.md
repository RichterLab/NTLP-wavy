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

On CRC, `qsub les.run` from `cases/ze7` requests 128 ranks using the module
stack above. The supplied `params.in` reads
`/groups/drichte2/drichte2/NTLP-wavy-codex/ze7/u.mp.ze7001` through `path_ran`.
Use a flat ze7 volume generated on the same grid and domain. The binary
volume supplies the flow fields only. The solver starts at time zero
using the geometry and forcing in `params.in` and needs only the volume file.

`ncpu_s` sets the number of MPI ranks per horizontal slab. The total rank
count must be a multiple of `ncpu_s`, and the slabs must divide the vertical
grid evenly. The mesh is built at Peter's 512 × 512 × 512 size.

The launcher creates the `wave-ramp` subdirectory under `ze7`, where the
example writes new histories, slices, and checkpoints. The Imelda-based
spectrum grows over 200 s after a short delay. Output cadence is in steps,
so check the elapsed simulation time to confirm that the ramp completed.

For a flat start from prescribed profiles, clear both `path_ran` and
`path_res`, set `iti = 0`, `iflat = 0`, and `i_move_step = -1`, and choose
a fresh output directory. For a full checkpoint restart, clear `path_ran`,
set `path_res` to the volume, and set `iti` and `itn` to the saved step and
checkpoint number. The full restart also reads the `.con` companion. Keep
the wave-start step and seed when continuing an existing wavy run.

## Visualization slices

Set `iviz` in `&step_params` to a positive interval, for example `iviz = 25`.
The solver writes `viz.nc` in `path_seed` on multiples of that interval at
or after `it_viz`. Use `viz_i`, `viz_j`, and `viz_k` in
`&computational_params` to select one-based YZ, XZ, and XY indices. The
example selects two near-surface XY levels and one vertical cut in each
direction. Omit an orientation or set its list to zero to skip it when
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
