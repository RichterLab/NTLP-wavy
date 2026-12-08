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
directories instead. Pass `FC` and `FFLAGS` to Make to use a different toolchain,
preserving 4-byte default integers, 8-byte default reals, and byte-based
Fortran record lengths.

You can use the copyRun script to create new runs based on the files and
parameters of an old run.  The script automatically updates path_seed in
params.in and the job name in les.run.  The command syntax is ``` ./copyRun
oldRun newRun -param1 value -param2 value -paramN value ```.  For example, 
to create a new run called run1 based on ExRun_Real, but change the number 
of particles and the number of time steps:  

---
./copyRun ExRun_Real run1 -tnumpart 9e6 -itmax 100000  

---

Finally, navigate to the newly created run1 directory and queue the run with:  

---
cd run1  
qsub les.run  

---

The les.run script will create a matching set of directories in your scratch365
drive.  This is where you will find the simulation output files. 

Also note the helper scripts ```report``` and ```clean```. The report script 
simply tails the run log to the screen.  The clean script deletes files created
during the run, including all files in the run's scratch directory.
