      program les_mpi_2d
c
      use iso_fortran_env, only: output_unit
      use pars
      use fields
      use con_data
      use con_stats
      use netcdf_io, only: history_open, history_write, history_close
      use viz_io, only: viz_write, viz_close
      use probe_io, only: probe_open, probe_write, probe_close
      use droplets, only: droplets_init, droplets_prepare_step,
     +                    droplets_step, droplets_close,
     +                    active_particle_count
      include 'mpif.h'
      real :: step_end, restart_dt
      logical :: last_step
c
c ------------- definition of internal flags
c
c       igrdr   =  3; data comes from restart file
c               =  2; data comes from initialization (random)
c               =  1; data comes from coarser grid (or otherwise)
c
c       ibcu    = 1 ; upper boundary condition set by radiation bc
c               = 0 ; fixed value = 0.
c               = -1; wind tunnel setup, gradient = 0 bcs
c
c       ibcl    = 0 ; lower boundary condition set by similarity theory (sr. setup)
c               = -1; value defined by coarser mesh for all variables
c
c       ifix_dt = 0 ; variable time step with fixed cfl number in setcon
c               = 1 ; fixed time step set in sr. get_dt
c
c       i_fft   = 0 ; use fftpack fft
c               = 1 ; use mkl fftw wrappers (best on yellowstone)
c
c       i_sponge = 1: add sponge terms to rhs of equations
c               \= 1: sponge terms = zero
c
c       ifree   = 0 ; use spatially averaged surface conditions for MO (call lower)
c               = 1 ; use point-by-point conditions for MO free convection (call lower_free)
c               = 2 ; use point-by-point conditions for MO with curvy boundaries (call lower_curvy)
c
c       iflat   = 0 ; flat lower bottom, no pressure iteration
c               = 1 ; curvy lower boundary terrain following grid
c                     iterate for pressure field
c               = 2 ; time dependent lower boundary shape
c
c       lpbc    = 0 ; dpdz = 0 lower boundary condition for (u,v,w,uf,vf) updates
c               = 1 ; linear extrapolation to get ghost point for p(iz=0)
c               = 2 ; solve for p(iz=0) from wf equation at boundary
c
c       imesh   = 0 ; stationary bottom
c               = 1 ; moving lower bottom
c
c       i_move_step  < 0  ; never move the bottom
c                    = it ; step where the moving grid starts
c
c       i_spec   = -1 ; use Peirson-Moskowitz wave spectrum
c                =  1 ; use Donelan spectrum with Lee conditiions
c                =  2 ; use Donelan spectrum with Imelda conditiions
c                =  3 ; use Erin spectrum with sech directional spectrum
c                =  4 ; use Erin spectrum with sech directional spectrum at higher winds
c                =  5 ; Erin at 20-30 m/s with sech plus swell (js5)
c                =  6 ; donelan, Imelda conditions with increased peaky parameter
c
c       i_dir   = 0 ; wave spectrum has NO directional dependence
c               = 1 ; wave spectrum has directional dependence
c               = 2 ; wave spectrum has cosine directional dependence
c
c       i3d_surf   = 0  ; call simple l_bndy surface
c                  = 1  ; call moving 3d surface (water waves)
c                  = 2  ; call moving 3d surface with time varying amplitude
c                  = 3  ; call moving 3d surface with time varying amplitude (tank)
c
c       ihst    = history output interval in model seconds
c       iviz    = slice output interval in model seconds
c                 A nonpositive ihst or iviz disables that output.
c       itape   = checkpoint interval in model seconds
c       history_start_time, viz_start_time, checkpoint_start_time
c               = earliest eligible target time in model seconds
c
c       ismlt   = 1 ; use businger formulas in MO
c                 0 ; use large and everyone elses formulas in MO
c
c       iupwnd  = 0;  use skew symmetric formulas for all derivatives
c                     in scalar equations
c               = 1;  use hybrid upwind scheme for all derivatives
c                     in scalar equations
c
c       iskew   = 0;  use skew symmetric form for advection in (u,v,w) equations
c               = 1;  use flux form for advection in momentum equations
c
c       ivis0   = 0; old eddy viscosity model
c               = 1; new eddy viscosity model
c
c       iz_space = 1; non-uniform spacing with first grid point = zw1
c                = 2; non-uniform grid with adjusted first point off
c                     the surface to give constant stretching
c                = 3; non-uniform exponential curvy grid, good for
c                     moving boundaries
c                = 4; non-uniform exponential curvy grid with constant
c                     grid space at boundary and first grid point, good for
c                     moving boundaries
c                = 5; algebraic mapping with control over decay with height
c                     good for wavy boundaries. see a_decay for grid decay
c                = 0; uniform spacing
c
c       k_stab   = an iz (or k) index where stability corrected length scale is turned on
c                = -1 correction is always on
c                > nnz correction is never on
c                = value correction is on at iz = value
c
c       new_vis = step; the iteration step for which the new model
c                       is turned on when ivis0=1
c               < 0; new model is on at all steps for ivis0=1
c
c       nscl  .ge. 1   number of scalars to be followed set in parameter statements
c                      change entries in sr. init, and sr. suft for surface bc's
c
c -------------------------------------------------------------------------------
c
c ---------- initialize MPI, get myid, numprocs,
c            test if on root process
c
      call mpi_init(ierr)
      call mpi_comm_rank(mpi_comm_world,myid,ierr)
      call mpi_comm_size(mpi_comm_world,numprocs,ierr)
c
      i_root = 0
      l_root = .false.
      if(myid .eq. i_root) l_root = .true.
c
      ts_mpi = mpi_wtime()
c
      call read_input_file
      l_debug = (idebug .eq. 1)
      call set_paths
      call get_units
      call gridd
      call setcon
      restart_dt = 0.0
c
c -------------- scratch run
c
      if (iti.eq.0)  then
         igrdr = 2
         case = case_inp
         call init
         call setup(it)
         call mesh
c
c ---------- choose routine for getting initial guess
c
         if(len_trim(path_ran) .gt. 0) then
            call initialize_from_volume
         else
            if(iocean .eq. 1) then
               call randoc
            elseif(icase .eq. surface_layer_case) then
               call random_wt
            else
               call random
            endif
            call initialize_humidity
         endif
         call get_max
      else
         igrdr = 3
         call restart
         restart_dt = dt
         call setup(it)
         call mesh
         call get_max
      endif
c
c --------------- time loop ------------
c
      if(l_root) call print_run_state
      if(tmax .gt. 0.0 .and. time .ge. tmax) then
         if(l_root) write(*,*) 'Saved model time already meets tmax: ',
     +                        time, ' s at step ',it
         go to 99001
      endif
      if(l_root) then
         if(ihst .gt. 0) call history_open
         if(probe_interval .gt. 0.0) call probe_open
      endif
      if(particles_enabled) call droplets_init(it,time)
      tzero = time
      call get_dt(it)
 9000 continue
      call set_sav(it,iti,restart_dt)
c
c --------- specially designed surface cooling routine
c           for gabls run
c
c     call forcing
c
      if(it .ge. new_vis .and. ivis0 .eq. 1) then
          ivis = 1
      else
          ivis = 0
      endif
c
c --------------- choose heat flux for flux-mode spin-up
c
      if(isfc .eq. 0) then
         if(it <= spinup_heat_steps) then
            qstar(1) = spinup_heat_flux
         else
            qstar(1) = heat_flux
         endif
         wtsfc(1) = qstar(1)
         t3tbc(:,:,1) = qstar(1)
      endif
c
c ---------------- 3 stage runge-kutta time stepping
c
      do  8999 istage=1,3
c
      dtzeta   = dt*zetas(istage)
      dtgama   = dt*gama(istage)
      dtalp    = dtzeta + dtgama
      t_stage  = time + dt*etas(istage)
c
c ---------- compute derivatives of (u,v,w)
c
      call exchange
c
      call get_derv
c
c --------- new eddy viscosity, and bcs
c
      if(iss .eq. 0 .and. ifree .eq. 0) then
         call lower(it)
      elseif(ifree .eq. 1) then
         call lower_free(it)
      elseif(ifree .eq. 2) then
         call lower_curvy(it,istage)
      endif
c
      if(ise .eq. numprocs-1) then
         call upper
      endif
      call bcast_pbc
      call bcast_surf
      call get_means(istage)
      if(ivis .eq. 1) then
         call iso(it)
         call surfvis(it)
      endif
c     if(istage .eq. 1)then
c       call xy_stats
c       call tke_budget
c       call pbltop(itop)
c     endif
c
c --------- get rhs/J for all equations
c
c     if(istop == 1) then
c       go to 9998
c     endif
c
      call comp1(istage,it)
c
c     if(istage .eq. 1) then
c        if(msave .and. l_root) call save_c(it)
c     endif
c
c --------- solve for pressure
c
      call psolver(istage)
      if(l_root .and. istage .eq. 1) then
         write(output_unit,'(a,i0,a,es12.5,a,i0,a,f14.6,a,i0)')
     +      'it=',it,', dt=',dt,' s, p_iter=',int(p_iter),
     +      ', time=',time,' s, npart=',active_particle_count
         flush(output_unit)
      endif
c     call chk_div
c     call chk_flux
c
c --------- add pressure gradient and dealias
c
      call comp2
c     call chk_div
c     call chk_flux
c
      if(micut) then
         call dealias
      endif
c     call chk_div
c     call chk_flux
c
c --------- compute stats
c
      if(istage .eq. 3)then
        call xy_stats
        call tke_budget
        call pbltop(itop)
      endif
c
c ------------ save velocity and pressure fields
c
      if(istage .eq. 3) then
         if(msave .and. l_root) call save_c(it)
      endif
      if(msave .and. istage .eq. 3) then
         call save_v(it)
         call save_p
      endif
c
      if(msave_v .and. istage .eq. 3) call viz_write(it)
      if(msave_probe .and. istage .eq. 3) call probe_write(it)
c
      if(mnout .and. istage .eq. 3)  then
          if(l_debug) then
             call print(nprt,it,izs,ize)
          endif
          if(l_root) call print(6,it,1,nnz)
      endif
      if(l_root .and. mhis .and. istage .eq. 3)
     +   call history_write(it)
 8999 continue
c
      step_end = time + dt
      last_step = it .ge. itmax .or.
     +            (tmax .gt. 0.0 .and. step_end .ge. tmax)
c Save the velocity and its mesh before constructing the end surface.
      if(particles_enabled) call droplets_prepare_step(time,dt)
      if(.not. last_step) call get_max
      if(imesh .eq. 1 .and.
     +   (.not. last_step .or. particles_enabled)) then
         t_stage3 = step_end
         call new_mesh(dt)
         call grid_speed(dt)
         call get_orbit
      endif
      if(particles_enabled) call droplets_step(it,time,dt,
     +   msave_particles .or. last_step)
c
      if(tmax .gt. 0.0 .and. step_end .ge. tmax) then
         if(l_root) write(*,*) 'Reached tmax at ',step_end,
     +                        ' s, step ',it
         go to 99000
      endif
      if(it .ge. itmax) then
         if(l_root) write(*,*) 'Reached itmax at step ',it,
     +                        ', model time ',step_end,' s'
         go to 99000
      endif
c
c Start the next step at the completed time before selecting its dt.
      time = step_end
      call get_dt(it)
      go to 9000
c
99000 continue
      if(particles_enabled) call droplets_close
      if(l_root .and. ihst .gt. 0) call history_close
      if(l_root) call viz_close
      if(l_root) call probe_close
99001 continue
      te_mpi = mpi_wtime()
      write(6,9997) (te_mpi - ts_mpi)
 9997 format(' Job Execution Time = ',e15.6)
c
 9998 continue
      if(l_debug) close(nprt)
      call mpi_finalize(ierr)
c
      stop
      end
