# NTLP-wavy

Build from the repository root on ND CRC with GNU Make, the Intel Fortran MPI
wrapper, and NetCDF-Fortran.

```sh
module load intel
module load mvapich2
module load netcdf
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

## ze7 flat start

Copy `cases/ze7/params.in` into a new run directory on scratch. From that
directory, launch the executable with the run file as its argument. For
example, in an allocation with Peter's 1024-rank layout:

```sh
export OMP_NUM_THREADS=1
mpirun -n 1024 /path/to/NTLP-wavy/src/lesmpi.a params.in
```

`ncpu_s` sets the number of MPI ranks per horizontal slab. The total rank
count must be a multiple of `ncpu_s`, and the slabs must divide the vertical
grid evenly. The mesh is built at Peter's 512 × 512 × 512 size.
Output goes to `path_seed`, which defaults to the current run directory and
must exist.

The example starts flat and runs for 20 steps. It writes `history.nc` and
checkpoint `u.mp.ze7001` with its `.con` companion at step 20. Extend the flat
run for the turbulence spin-up. To check a continuation, set `iti = 20`,
`itn = 1`, a larger `itmax`, and `path_res` to that checkpoint volume.
Use a separate output directory to start a new NetCDF history. If continuing
in place, the writer appends only when the existing history ends at or before
the selected checkpoint step and uses the same grid and wave settings.
The checkpoint carries the initialized grid and background state into the
continuation. The run log prints the effective state after loading it.

For a flat-to-wavy continuation, set `iflat = 2` and `i_move_step = iti + 1`
as an integer step number. Keep the same wave seed and wave-start step when
resuming a wavy checkpoint. The default ramp duration is 200 s. The flat
start is the first cluster validation case, followed by the wave ramp.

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
