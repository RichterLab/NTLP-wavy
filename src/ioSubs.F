      subroutine read_input_file
      use pars, zo => roughness, fcor => coriolis, grav => gravity,
     +          t00 => reference_temperature, xl => domain_x,
     +          yl => domain_y, zl => domain_z, ugcont => geostrophic_u,
     +          vgcont => geostrophic_v, surf_p => surface_pressure
      use con_data, only: c_c
      use iso_fortran_env, only: iostat_end
      use, intrinsic :: ieee_arithmetic, only: ieee_is_finite,
     +                  ieee_is_nan, ieee_value, ieee_quiet_nan
      implicit none
      include 'mpif.h'

      integer :: input_unit, status_code, ierr
      real :: zw1
      character(len=path_length) :: input_path, message
      character(len=24) :: input_group
      namelist /step_params/ iti,itmax,tmax,itn,imean,ihst,iviz,itape,
     +                 checkpoint_start_time,history_start_time,
     +                 viz_start_time,cfl,ifix_dt,fixed_dt
      namelist /io_params/ case_inp,path_seed,path_res,path_ran
      namelist /computational_params/ icase,ncpu_s,idebug,iflat,ifree,
     +                 isfc,ismlt,iradup,iupwnd,iskew,ibuoy,ifilt,itcut,
     +                 ibuoy_moist,pressure_preconditioner,
     +                 isubs,ibrcl,method,iz_space,ivis0,new_vis,lpbc,
     +                 k_stab,no_pgrad,i_fft,i_sponge,viz_i,viz_j,viz_k
      namelist /physical_params/ xl,yl,zl,
     +                 zw1,initial_boundary_layer_height,
     +                 zo,zos,grav,t00,
     +                 surface_temperature,free_atmosphere_gradient,
     +                 initial_specific_humidity,surf_p,
     +                 free_atmosphere_humidity_gradient,
     +                 ugcont,vgcont,fcor,dpdx_con,
     +                 heat_flux,spinup_heat_flux,spinup_heat_steps
      namelist /wave_params/ i_move_step,i_spec,i_dir,wave_seed,
     +                 wave_cutoff_divisor,wave_ramp_delay,
     +                 wave_ramp_duration
      namelist /probe_params/ probe_interval,probe_start_time,
     +                 probe_i,probe_j,height_above_wave
      namelist /particle_params/ particles_enabled,particle_count,
     +                 particle_radius,particle_interval,particle_seed,
     +                 particle_position,particle_velocity,
     +                 particle_evaporation,particle_salinity,
     +                 spray_enabled,spray_multiplicity,
     +                 spray_start_time,spray_launch_height,
     +                 spray_launch_speed

      particle_position = ieee_value(0.0,ieee_quiet_nan)
      zw1 = 1.0
      input_path = 'params.in'
      if(command_argument_count() .gt. 0) then
         call get_command_argument(1,input_path,status=status_code)
         if(status_code .ne. 0)
     +      call input_error('Invalid params.in path')
      endif
      open(newunit=input_unit,file=input_path,status='old',
     +     action='read',iostat=status_code,iomsg=message)
      if(status_code .ne. 0)
     +   call input_error(trim(input_path)//': '//trim(message))

      input_group = 'step_params'
      read(input_unit,nml=step_params,iostat=status_code,iomsg=message)
      if(status_code .ne. 0) go to 900
      input_group = 'io_params'
      read(input_unit,nml=io_params,iostat=status_code,iomsg=message)
      if(status_code .ne. 0) go to 900
      input_group = 'computational_params'
      read(input_unit,nml=computational_params,
     +     iostat=status_code,iomsg=message)
      if(status_code .ne. 0) go to 900
      if(icase .ne. mabl_case .and. icase .ne. surface_layer_case)
     +   call input_error('icase must be 1 (MABL) or 2 (surface layer)')
      select case(pressure_preconditioner)
      case('avg_j_i','g33_mean','g33_max')
      case default
         call input_error('pressure_preconditioner must be avg_j_i, ' //
     +                    'g33_mean, or g33_max')
      end select
      if(icase .eq. surface_layer_case) then
         fcor = 0.0
         dpdx_con = surface_layer_ustar**2
      endif
      input_group = 'physical_params'
      read(input_unit,nml=physical_params,
     +     iostat=status_code,iomsg=message)
      if(status_code .ne. 0) go to 900
      if(icase .eq. surface_layer_case) then
         if(fcor .ne. 0.0)
     +      call input_error('icase=2 requires fcor=0')
         if(.not. ieee_is_finite(dpdx_con))
     +      call input_error('icase=2 requires finite dpdx_con')
         ugcont = 0.0
         vgcont = 0.0
      endif
      input_group = 'wave_params'
      read(input_unit,nml=wave_params,iostat=status_code,iomsg=message)
      if(status_code .ne. 0) go to 900
      input_group = 'probe_params'
      read(input_unit,nml=probe_params,iostat=status_code,iomsg=message)
      if(status_code .ne. 0 .and. status_code .ne. iostat_end) go to 900
c The optional groups can appear in either order or be omitted.
      input_group = 'particle_params'
      rewind(input_unit,iostat=status_code,iomsg=message)
      if(status_code .ne. 0) go to 900
      read(input_unit,nml=particle_params,
     +     iostat=status_code,iomsg=message)
      if(status_code .ne. 0 .and.
     +   (status_code .ne. iostat_end .or. particles_enabled)) go to 900
      close(input_unit)

      if(iti .lt. 0 .or. itmax .le. iti .or. itmax .gt. 999999)
     +   call input_error('Require 0 <= iti < itmax <= 999999')
      if(.not. (tmax .ge. 0.0))
     +   call input_error('tmax must be nonnegative (seconds)')
      if(imean .le. 0 .or. itcut .le. 0)
     +   call input_error('imean and itcut must be positive')
      if(itape .le. 0.0)
     +   call input_error('itape must be positive (seconds)')
      if(min(checkpoint_start_time,history_start_time,
     +       viz_start_time) .lt. 0.0)
     +   call input_error('Output start times must be nonnegative')
      if(cfl .le. 0.0 .or. fixed_dt .le. 0.0)
     +   call input_error('cfl and fixed_dt must be positive')
      if(len_trim(case_inp) .ne. len(case_inp) .or.
     +   len_trim(path_seed) .eq. 0)
     +   call input_error('Set a three-character case and output path')
      if(len_trim(path_seed) .gt. path_length-40 .or.
     +   len_trim(path_res) .gt. path_length-4)
     +   call input_error('Output or checkpoint path is too long')
      if(iti .gt. 0 .and. len_trim(path_res) .eq. 0)
     +   call input_error('A continuation requires path_res')
      if(len_trim(path_ran) .gt. 0 .and.
     +   (iti .ne. 0 .or. len_trim(path_res) .gt. 0))
     +   call input_error('path_ran requires iti=0 and blank path_res')
      if(itn .lt. 0 .or. itn .gt. 999)
     +   call input_error('Checkpoint index itn must be in [0,999]')
      if(ncpu_s .lt. 1 .or. ncpu_s .gt. min(nyg1,nxg1/2+1))
     +   call input_error('ncpu_s is outside the horizontal grid')
      if(mod(numprocs,ncpu_s) .ne. 0 .or.
     +   numprocs/ncpu_s .gt. min(nyg1,nzg1/2))
     +   call input_error('MPI rank count is incompatible with ncpu_s')
      if(mod(nzg1,numprocs/ncpu_s) .ne. 0)
     +   call input_error('Vertical slabs must divide the grid evenly')
      if(min(xl,yl,zl,zw1,t00,grav) .le. 0.0)
     +   call input_error('Domain and physical scales must be positive')
      if(zos .eq. -1.0) zos = zo
      if(.not. (zo .gt. 0.0 .and. zos .gt. 0.0))
     +   call input_error('zo and zos must be positive (meters)')
      if(zw1 .ge. zl)
     +   call input_error('zw1 must be below zl')
      if(isfc .ne. 0 .and. isfc .ne. 1)
     +   call input_error('isfc must be 0 (heat flux) or 1 (SST)')
      if(ibuoy_moist .ne. 0 .and. ibuoy_moist .ne. 1)
     +   call input_error('ibuoy_moist must be 0 or 1')
      if(surface_temperature .le. 0.0 .or. surf_p .le. 0.0)
     +   call input_error('Surface temperature and pressure must be >0')
      if(iti .eq. 0 .and. len_trim(path_ran) .eq. 0) then
         call check_initial_humidity(initial_specific_humidity)
         call check_initial_humidity(initial_specific_humidity +
     +        free_atmosphere_humidity_gradient *
     +        max(0.0, zl - initial_boundary_layer_height))
      endif
      if(iflat .ne. 0 .and. iflat .ne. 2)
     +   call input_error('Require iflat=0 or iflat=2')
      if(i_move_step .ge. 0 .and.
     +   (i_move_step .lt. 1 .or. iflat .ne. 2))
     +   call input_error('Wave motion requires iflat=2 and a step > 0')
      if(i_spec .lt. 1 .or. i_spec .gt. 6 .or.
     +   i_dir .lt. 0 .or. i_dir .gt. 2 .or. wave_seed .le. 0)
     +   call input_error('Invalid spectrum, direction or wave seed')
      if(wave_cutoff_divisor .lt. 2 .or.
     +   wave_cutoff_divisor .gt. min(nxg1,nyg1)/2)
     +   call input_error('Invalid wave_cutoff_divisor')
      if(wave_ramp_delay .lt. 0.0 .or. wave_ramp_duration .le. 0.0)
     +   call input_error('Invalid wave ramp delay or duration')
      if(any(viz_i .lt. 0 .or. viz_i .gt. nxg1) .or.
     +   any(viz_j .lt. 0 .or. viz_j .gt. nyg1) .or.
     +   any(viz_k .lt. 0 .or. viz_k .gt. nzg1))
     +   call input_error('Visualization indices are outside the grid')
      if(spray_enabled .and. .not. particles_enabled)
     +   call input_error('spray_enabled requires particles_enabled')
      if(particles_enabled) call check_particle_inputs
      if(.not. ieee_is_finite(probe_interval) .or.
     +   .not. ieee_is_finite(probe_start_time) .or.
     +   min(probe_interval,probe_start_time) .lt. 0.0)
     +   call input_error('Probe output times must be nonnegative (s)')
      if(any(probe_i .lt. 0 .or. probe_i .gt. nxg1) .or.
     +   any(probe_j .lt. 0 .or. probe_j .gt. nyg1))
     +   call input_error('Probe indices are outside the grid')
      if(any(.not. ieee_is_finite(height_above_wave)) .or.
     +   any(height_above_wave .le. 0.0 .and.
     +       height_above_wave .ne. -1.0))
     +   call input_error('Probe heights must be positive (meters)')
      if(probe_interval .gt. 0.0 .and.
     +   (all(probe_i .eq. 0) .or. all(probe_j .eq. 0) .or.
     +    all(height_above_wave .eq. -1.0)))
     +   call input_error('Probe output requires i, j and height lists')

c Use the original plane locations when no selections were supplied.
      if(all(viz_i .eq. 0) .and. all(viz_j .eq. 0) .and.
     +   all(viz_k .eq. 0)) then
         viz_i(1:3) = [nxg1/4,nxg1/2,nxg1]
         viz_j(1:4) = [1,nyg1/4,nyg1/2,3*nyg1/4]
         viz_k(1:7) = [1,6,10,20,85,180,340]
         where(viz_k .gt. nzg1) viz_k = 0
      endif

      c_c%zw1 = zw1
      if(l_root) then
         write(*,*) 'Run parameters read from ',trim(input_path)
         write(*,nml=step_params)
         write(*,nml=io_params)
         write(*,nml=computational_params)
         write(*,nml=physical_params)
         write(*,nml=wave_params)
         if(probe_interval .gt. 0.0) write(*,nml=probe_params)
         if(particles_enabled) then
            if(particle_explicit) then
               write(*,nml=particle_params)
            else
               write(*,*) 'Random droplets, count, radius (m), seed: ',
     +                    particle_count,particle_radius,particle_seed
               write(*,*) 'Particle output interval (s): ',
     +                    particle_interval
               write(*,*) 'Particle evaporation and salinity: ',
     +                    particle_evaporation,particle_salinity
               if(spray_enabled) then
                  write(*,*) 'Andreas/Ortiz-Suslow spray start (s): ',
     +                       spray_start_time
                  write(*,*) 'Droplets per parcel: ',spray_multiplicity
                  write(*,*) 'Launch clearance (m), speed (m/s): ',
     +                       spray_launch_height,spray_launch_speed
               endif
            endif
         endif
      endif
      return
  900 call input_error(trim(input_path)//' &'//trim(input_group)
     +                 //': '//trim(message))
      contains
      subroutine check_particle_inputs
      integer :: n

      if(icase .ne. mabl_case)
     +   call input_error('Seeded droplets require icase=1')
      if(iflat .eq. 2 .and. i_move_step .lt. 1)
     +   call input_error('Wave droplets require i_move_step > 0')
      if(iti .ne. 0)
     +   call input_error('Particle checkpoint restart is unsupported')
      if(particle_count .lt. 0 .or.
     +   (particle_count .eq. 0 .and. .not. spray_enabled))
     +   call input_error('particle_count=0 requires spray_enabled')
      if(.not. all(ieee_is_finite([particle_interval,xl,yl,zl,grav])))
     +   call input_error('Particle and domain scales must be finite')
      if(particle_interval .le. 0.0)
     +   call input_error('Set positive particle_interval')
      if(particle_count .gt. 0) then
         if(.not. ieee_is_finite(particle_radius) .or.
     +      particle_radius .le. 0.0 .or. particle_radius .ge. 0.5*zl)
     +      call input_error('Seed radius must fit in the domain')
      endif
      if(.not. ieee_is_finite(particle_salinity) .or.
     +   particle_salinity .le. 0.0 .or. particle_salinity .ge. 1.0)
     +   call input_error('Particle salinity must be in (0,1)')
      if(spray_enabled) then
         if(.not. all(ieee_is_finite([spray_multiplicity,
     +                          spray_start_time,
     +                          spray_launch_height,
     +                          spray_launch_speed])))
     +      call input_error('Spray parameters must be finite')
         if(spray_multiplicity .lt. 1.0)
     +      call input_error('Set spray_multiplicity >= 1')
         if(zl .le. 10.0)
     +      call input_error('Spray requires a domain taller than 10 m')
         if(spray_start_time .lt. 0.0 .or.
     +      spray_launch_height .le. 0.0 .or.
     +      spray_launch_height .ge. zl .or.
     +      spray_launch_speed .lt. 0.0)
     +      call input_error('Invalid spray start or launch')
         if(particle_seed .le. 0)
     +      call input_error('Spray requires a positive particle_seed')
      endif
      particle_explicit = any(.not. ieee_is_nan(particle_position))
      if(particle_explicit) then
         if(particle_count .eq. 0)
     +      call input_error('Explicit seed positions need a count')
         if(particle_count .gt. max_particle_seeds)
     +      call input_error('At most 32 explicit seeds are supported')
         n = particle_count
         if(.not. all(ieee_is_finite(particle_position(:,1:n))) .or.
     +      .not. all(ieee_is_finite(particle_velocity(:,1:n))))
     +      call input_error('Supply finite x,y,z for each explicit '
     +                       //'seed and finite initial velocities')
      else
         if(particle_seed .le. 0)
     +      call input_error('particle_seed must be positive')
         if(any(particle_velocity .ne. 0.0))
     +      call input_error('particle_velocity needs explicit seeds')
      endif
      end subroutine check_particle_inputs

      subroutine check_initial_humidity(qv)
      real, intent(in) :: qv
      if(qv .lt. 0.0 .or. qv .ge. 1.0)
     +   call input_error('Initial specific humidity must be in [0,1)')
      end subroutine check_initial_humidity

      subroutine input_error(detail)
      character(len=*), intent(in) :: detail
      write(*,*) trim(detail)
      call mpi_abort(mpi_comm_world,1,ierr)
      end subroutine input_error
      end

      subroutine print_run_state
      use pars, only: case,itn,nnx,nny,nnz,iflat,i_move_step,zos,
     +                icase,surface_layer_case,dpdx_con_z
      use con_data, only: xl,yl,zl,zw1,ugcont,vgcont,fcor,t00,zo,time
      implicit none

      write(*,*) 'Initialized case, checkpoint index, time: ',
     +           case,itn,time
      write(*,*) 'Grid points and domain lengths: ',nnx,nny,nnz,xl,yl,zl
      write(*,*) 'First face height, zo, and zos (m): ',zw1,zo,zos
      if(icase .eq. surface_layer_case) then
         write(*,*) 'Streamwise acceleration and reference temp: ',
     +              dpdx_con_z,t00
      else
         write(*,*)
     +      'Geostrophic wind, Coriolis, reference temperature: ',
     +              ugcont,vgcont,fcor,t00
      endif
      write(*,*) 'Surface geometry and wave start step: ',iflat,
     +           i_move_step
      end

      subroutine set_paths
      use pars
      implicit none

      path_sav = path_seed
      path_his = path_seed
      end

      subroutine initialize_from_volume
      use pars, only: path_ran,nnx,nnz,izs,ize,l_root
      use fields, only: u,v,w,t,e,uf,vf,wf,p,r1,r2,r3,r4,r5,rj
      use con_data, only: ugcont,vgcont
      use con_stats, only: ug,vg,divz
      implicit none

      integer :: side, inner, ghost, outer

      if(l_root) write(*,*) 'Reading initial fields from ',
     +                     trim(path_ran)
      call read_volume(path_ran,.false.)

      ug(1:nnz) = ugcont
      vg(1:nnz) = vgcont
      divz = 0.0
      p = 0.0
      r1 = 0.0
      r2 = 0.0
      r3 = 0.0
      r4 = 0.0
      r5 = 0.0
      rj = 0.0

c Seed the physical boundary halos for the first derivative evaluation.
c The RK stages apply the actual boundary conditions.
      do side = 1,2
         if(side .eq. 1) then
            if(izs .ne. 1) cycle
            inner = 1
            ghost = 0
            outer = -1
         else
            if(ize .ne. nnz) cycle
            inner = nnz
            ghost = nnz+1
            outer = nnz+2
         endif
         u(1:nnx,:,ghost) = u(1:nnx,:,inner)
         v(1:nnx,:,ghost) = v(1:nnx,:,inner)
         w(1:nnx,:,ghost) = w(1:nnx,:,inner)
         e(1:nnx,:,ghost) = e(1:nnx,:,inner)
         uf(1:nnx,:,ghost) = uf(1:nnx,:,inner)
         vf(1:nnx,:,ghost) = vf(1:nnx,:,inner)
         wf(1:nnx,:,ghost) = 0.0
         t(1:nnx,:,:,ghost) = t(1:nnx,:,:,inner)
         t(1:nnx,:,:,outer) = t(1:nnx,:,:,inner)
      enddo
      end

      subroutine set_sav(it,istart,restart_dt)
c Schedule output over the interval from time to time + dt.
c
      use pars
      use fields
      use con_data
      use con_stats
c
      real, intent(in) :: restart_dt
      real :: step_end, mesh_dt
c
      if(istart .eq. 0) then
         dt1 = dt_new
      endif
c
      it=it+1
c
      mnout = (mod(it,imean).eq.0).or. (it.eq.1)
      micut = (mod(it,itcut).eq.0)
c
      step_end = time + dt
      mhis = output_due(ihst,history_start_time)
      msave_v = output_due(iviz,viz_start_time)
      msave_probe = output_due(probe_interval,probe_start_time)
      msave = output_due(itape,checkpoint_start_time)
      if(particles_enabled)
     +   msave_particles = output_due(particle_interval,0.0)
      if(msave) then
         itn=itn+1
         call get_output_filenames
      endif
c
c ---------- if first time thru and moving mesh
c            setup the grid and set t_zero = reference time
c
      if(i_move_step .lt. 0 .or.
     +   it .lt. i_move_step) then
        imesh  = 0
        t_zero = time
        go to 999
      endif
c
      if(it .eq. i_move_step .and. imesh .eq. 0) then
c
c -------- first time thru set W = grid speed everywhere
c
        imesh    = 1
        t_zero   = time
        t_stage2 = time
        call start_mesh(it,0)
c
c ------- gm should be small and wf is the initial condition
c
        do k=izs-1,ize+1
           do j=iys,iye
           do i=1,nnx
              wf(i,j,k) = wf(i,j,k) - gm(i,j,k,5)
           enddo
           enddo
        enddo
c
      elseif(it .gt. i_move_step .and. imesh .eq. 0) then
c
c Reconstruct the last mesh interval with the checkpoint's timestep.
c
        mesh_dt = dt
        if(restart_dt .gt. 0.0) mesh_dt = restart_dt
        t_stage2 = time - mesh_dt
        call start_mesh(it,1)
        t_stage3 = time
        call new_mesh(mesh_dt)
        call grid_speed(mesh_dt)
        call get_orbit
        imesh    = 1
      endif
c
  999 continue
c
c     write(nprt,9901) it, i_move_step, t_zero
c9901 format(' 9901 set_sav',/,
c    +       ' it = ',i5,' i_move_step = ',i8,' t_zero = ',e15.6)
c
      return
      contains

      logical function output_due(interval,start_time)
      real, intent(in) :: interval, start_time
      real :: before, after, first

      output_due = .false.
      if(interval .le. 0.0) return

c Compare interval counts with a few ulps of tolerance at a boundary.
      before = time / interval
      after = step_end / interval
      first = start_time / interval
      after = aint(after + 2.0*spacing(after))
      output_due = after .gt. aint(before + 2.0*spacing(before))
     +             .and. after .ge. first - 2.0*spacing(first)
      end function output_due
      end

      subroutine print(lu,it,iz_strt,iz_end)
c
      use pars
      use fields
      use fftwk
      use con_data
      use con_stats
c
      write(lu,4000)
 4000 format(30X,' --- SOLUTION ---')
      write(lu,4100) it,time,dt,zi,tsfcc(1),uwsfc,vwsfc,wtsfc(1),
     +              zol, hol, amonin, ucfl, vcfl, wcfl, utau,
     +              t_ref, drg_x, drg_y, p_iter, p_err
 4100 format(' IT=',I7,5x,'TIME (s) = ',e15.8,',  DT(s) = ',e15.6,/,
     +       10x,'ZTOP = ',e15.6,
     +       ',  TSFC = ',e15.6,
     +       ',  UW = ',e15.6,',  VW = ',e15.6,/,10x,
     +       'WT = ',e15.6,',  Z1/L =',e15.6,
     +       ',  ZI/L = ',e15.6,',  MO-L = ',e15.6,/,10x,
     +       'U_cfl = ',e15.6,
     +       ',  V_cfl = ',e15.6,',  W_cfl = ',e15.6,
     +       ',  UTAU = ',e15.6,/,10x,
     +       'Theta Ref = ',e15.6,/,10x,'P-Drag_x  = ',e15.6,
     +       ',   P-Drag_y = ',e15.6,/,10x,
     +       'P iterations = ',e15.6,',   P error = ',e15.6)
      write(lu,4200)
 4200 format(//,20x,'--------- HORIZONTAL MEAN VALUES ---------- ',
     +       //,2x,'IZ',4x,'T_MEAN',7x,
     + 'DIVG',8X,'LE_KE',6X,'SGS_KE',7X,'LE_WT',6X,
     + 'SGS_WT',7X,'SHRZ',8X,'BUOY')
      do 19999 iz=iz_end,iz_strt,-1
         write(lu,4300)iz,txym(iz,1)-t_ref,divz(iz),
     +              englez(iz),eavg(iz),wtle(iz,1),
     +              wtsb(iz,1),shrz(iz),buyz(iz)
 4300    format(1X,I3,e12.4,7e12.4)
19999 continue
      write(lu,4400)tsfcc(1),wtsfc(1)
 4400 format('  SURFACE VALUES: TXYM = ',E15.6,'  WTSB = ',E15.6)
      if(iocean .eq. 1) then
         write(lu,4500) stokess,udrift,vdrift
 4500    format(/,' STOKESS = ',e12.4,' UDRIFT = ',e12.4,
     +          ' VDRIFT = ',e12.4)
      endif
      write(lu,4600) (iz,uxym(iz)+ugal,vxym(iz),uwle(iz),
     +       uwsb(iz),vwle(iz),vwsb(iz),pm(iz),iz=iz_strt,iz_end)
 4600 format(//,' IZ',5x,' UXYM + UGAL',8x,' VXYM',10x,' UWLE',11x,
     +          ' UWSB',11x,' VWLE',11x,' VWSB',11x,' P MEAN'
     +       ,/,(1x,i4,7(3x,e13.6)))
      if(ivis .eq. 1) then
         write(lu,4800) xksurf, nmatch, viscon, vise
 4800    format(//,' XKSURF = ',e15.6,' NMATCH = ',i4,/,
     +             ' VISCON = ',e15.6,' VISE = ',e15.6)
         write(lu,4700) (iz,dfac(iz),iz=iz_strt,iz_end)
 4700    format(//,'   IZ',5x,'  DFAC',/,(1x,i4,3x,e15.6))
      endif
c
c --------------- output additional scalars
c
c     if(nscl .eq. 2) then
c     write(lu,5005)tsfcc(2),wtsfc(2)
c5005 format(/,'  SURFACE VALUE: TXYM(2) =',e15.6,' WTSFC(2) = ',e15.6)
c     write(lu,5100) (iz,txym(iz,2),wtle(iz,2),
c    +              wtsb(iz,2),iz=iz_strt,iz_end)
c5100 format(//,' IZ',5x,' SCALAR-1 MEAN',8x,' WS1LE',10x,
c    +          ' WS1SB',10x
c    +       ,/,(1x,i4,3(3x,e13.6)))
c     else if (nscl .eq. 3) then
c     write(lu,5205)tsfcc(2),wtsfc(2),tsfcc(3),wtsfc(3)
c5205 format(/,'  SURFACE VALUE: TXYM(2) =',e15.6,' WTSFC(2) = ',e15.6,
c    +       /,'  SURFACE VALUE: TXYM(3) =',e15.6,' WTSFC(3) = ',e15.6)
c     write(lu,5200) (iz,txym(iz,2),txym(iz,3),wtle(iz,2),
c    +    wtsb(iz,2),wtle(iz,3),wtsb(iz,3),iz=iz_strt,iz_end)
c5200 format(//,' IZ',5x,' SCALAR-1 MEAN',8x,' SCALAR-2 MEAN',10x,
c    +          ' WS1LE',10x,' WS1SB',10x,' WS2LE',10x,' WS1SB'
c    +       ,/,(1x,i4,6(3x,e13.6)))
c     endif
c
      return
      end

      subroutine restart
c
c ----------- get restart file from local directory
c
      use pars
      use fields
      use con_data
      use con_stats
      include 'mpif.h'
      character(len=path_length) path_res_c
      logical there
c
c --------------------- check if file is there
c
      inquire(file=path_res,exist=there)
      if(there) then
         if(l_root) write(6,6001) path_res
      else
         if(l_root) write(6,6005) path_res
         call mpi_abort(mpi_comm_world,1,ierr)
      endif
c
c ------------------ get constant file
c
      path_res_c = trim(path_res)//'.con'
      inquire(file=path_res_c,exist=there)
      if(there) then
         if(l_root) write(6,6002) path_res_c
      else
         if(l_root) write(6,6006) path_res_c
         call mpi_abort(mpi_comm_world,1,ierr)
      endif
      open(nvelc,err=200,file=path_res_c,form='unformatted',
     +        status='old')
c
      call read_res
c
      return
c ---------------------------- process errors
  100 continue
      write(6,9000) path_res, nvel
      call mpi_abort(mpi_comm_world,1,ierr)
c -----------------------
  200 continue
      write(6,9001) path_res_c, nvelc
      call mpi_abort(mpi_comm_world,1,ierr)
c -----------------------
 6001 format(' SR. RESTART: FILE READ = ',A80)
 6002 format(' SR. RESTART: CONSTANT FILE READ = ',A80)
 6005 format(' 6005, SR. RESTART: cannot find restart file = ',a80)
 6006 format(' 6005, SR. RESTART: cannot find constant file = ',a80)
 9000 format(' 9000, SR. RESTART: cannot open file =',a80,/,
     +       ' to unit number = ',i2)
 9001 format(' 9001, SR. RESTART: cannot open file =',a80,/,
     +       ' to unit number = ',i2)
      end

      subroutine read_volume(volume_path,read_grid_speed)
c
c -------------- read the 3D volume shared by both startup paths
c
      use pars
      use fields
      implicit none
      include 'mpif.h'
c
      character(len=*), intent(in) :: volume_path
      logical, intent(in) :: read_grid_speed
      integer :: status(mpi_status_size), ierr, n_read, n_loaded
      integer :: i,j,k,is
      integer(kind=mpi_offset_kind) :: offset, disp
      integer(kind=mpi_offset_kind) :: file_bytes, expected_bytes
      integer(kind=k8)              :: nsize, nsize2
      real, allocatable, dimension(:,:,:) :: temp
      allocate(temp(nvar+4,nnx,iys:iye))
c
c ---- open file
c
      call mpi_file_open(mpi_comm_world, volume_path,
     +                   mpi_mode_rdonly,
     +                   mpi_info_null, nvel, ierr)
      if(ierr .ne. mpi_success) go to 9992

c The native volume stores nvar+4 MPI_REAL8 values at each cell.
      call mpi_file_get_size(nvel,file_bytes,ierr)
      if(ierr .ne. mpi_success) go to 9992
      expected_bytes = int(nvar+4,mpi_offset_kind)*nnx*nny*nnz*8
      if(file_bytes .ne. expected_bytes) then
         if(l_root) then
            write(*,*) 'Incompatible volume: ',trim(volume_path)
            write(*,*) 'Expected ',nscl,' scalars on grid ',nnx,nny,nnz
            write(*,*) 'Expected bytes: ',expected_bytes,
     +                 '; found: ',file_bytes
         endif
         call mpi_abort(mpi_comm_world,1,ierr)
      endif
c
c ---- set file view
c
      disp = 0
      call mpi_file_set_view(nvel,disp,mpi_real8,mpi_real8,
     +                      'native',mpi_info_null,ierr)
      if(ierr .ne. mpi_success) go to 9992
c
c ------------ read 3d fields
c
      nsize  = int(nvar+4,k8)*nnx*nny
      nsize2 = int(nvar+4,k8)*nnx*(iys-1)
      n_read = (nvar+4)*nnx*(iye+1-iys)
c
      do k=izs,ize
         offset = int((k-1),k8)*nsize + nsize2
         call mpi_file_read_at_all(nvel,offset,temp,n_read,
     +                              mpi_real8,status,ierr)
         if (ierr /= 0) goto 9992
         call mpi_get_count(status,mpi_real8,n_loaded,ierr)
         if(ierr .ne. mpi_success .or. n_loaded .ne. n_read) go to 9992
         do j=iys,iye
         do i=1,nnx
            u(i,j,k)    = temp(1,i,j)
            v(i,j,k)    = temp(2,i,j)
            w(i,j,k)    = temp(3,i,j)
            uf(i,j,k)   = temp(4,i,j)
            vf(i,j,k)   = temp(5,i,j)
            wf(i,j,k)   = temp(6,i,j)
            e(i,j,k)    = temp(nvar+3,i,j)
            if(read_grid_speed) gm(i,j,k,5) = temp(nvar+4,i,j)
         enddo
         enddo
         do is = 1,nscl
            do j = iys,iye
            do i = 1,nnx
               t(i,j,is,k) = temp(6+is,i,j)
            enddo
            enddo
         enddo
c
      enddo
c
c ---- close file
c
      call mpi_file_close(nvel, ierr)
      if(ierr .ne. mpi_success) go to 9992
c
      deallocate(temp)
c
      return
 9992 write(*,*) 'Volume read failed on rank ',myid,': ',
     +            trim(volume_path)
      call mpi_abort(mpi_comm_world,1,ierr)
      end

      subroutine read_res
      use pars
      use fields, only: r4
      use con_data
      use con_stats
      include 'mpif.h'

      call read_volume(path_res,.true.)
      r4 = 0.0
c
c ------------ every mpi process reads constant file
c
      rewind(nvelc)
      read(nvelc,err=9993) c_c, c_s, case
      close(nvelc)
      if(icase .eq. surface_layer_case) then
         fcor = 0.0
         fcor_h = 0.0
         ugcont = 0.0
         vgcont = 0.0
         ug(1:nnz) = 0.0
         vg(1:nnz) = 0.0
      endif
c Reapply the runtime buoyancy flag to the restored reference state.
      batag = grav/t00
      if(ibuoy .eq. 0) batag = 0.0
      batagk = batag*vk
c
      if(l_root) write(6,4001) case
 4001 format(' 4001, SR. RESTART: case from restart = ',a3)
c
c ----- special restart conditions -------------------------------------
c
c -------- set case name to case input
c
      case   = case_inp
      if(l_root) write(6,4002) case_inp, utau, utausv
 4002 format(' 4002, SR. RESTART:',/,
     +       ' files will be saved with case name = ',a3,/,
     +       ' utau = ',e15.6,' utausv = ',e15.6)
c
c ------------------- if new vis model set match point for
c                     outer grid
      nmatch = 48
      utau = utausv
c
c -------- apply the requested surface roughness on continuation
c
      zo = roughness
      zody = alog(abs(z1/zo))
c
c --------- flaw in t_zero ... fix in later runs
c
      if(iti .lt. i_move_step) then
         t_zero = time
      endif
c
      if(l_root) write(6,4012) time, t_zero, dt, dt1, dt_new
      if(l_root) write(6,4013) qstar(1) , nmatch, case, zo
c
      call get_dz
c
      return
 9993 continue
      write(6,6200) nvelc
 6200 format(' SR. READ_RES:',/,
     +       '    error reading constant file on unit number = ',i2)
      call mpi_finalize(ierr)
      stop
c ---------------------
 4012 format(' SR. RESTART: ',/,
     +       ' T = ',e15.6,5x,' T_zero = ',e15.6,/,
     +       ' dt = ',e15.6,' dt1 = ',e15.6,' dt_new = ',e15.6)
 4013 format(' after restart qstar = ',e15.6,' nmatch = ',i5,
     +       ' case = ',a3,' zo = ',e15.6)
      end

      subroutine save_v(it)
c
c --------------- save 3d fields
c
      use pars
      use fields
      include 'mpif.h'
      logical there
c
      integer status(mpi_status_size), ierr
      integer(kind=mpi_offset_kind) :: offset, disp
      integer(kind=k8)                 nsize, nsize2
c
      real, allocatable, dimension(:,:,:) :: temp
      allocate(temp(nvar+4,nnx,iys:iye))
c
c ---- open file
c
      call mpi_file_open(mpi_comm_world, path_sav_v,
     +                   mpi_mode_create+mpi_mode_rdwr,
     +                   mpi_info_null, nvel, ierr)
c
c ---- set file view
c
      disp = 0
      call mpi_file_set_view(nvel,disp,mpi_real8,mpi_real8,
     +                      'native',mpi_info_null,ierr)
c
c ---- write data
c
      nsize   = int(nvar+4,k8)*nnx*nny
      nsize2  = int(nvar+4,k8)*nnx*(iys-1)
      n_write = (nvar+4)*nnx*(iye+1-iys)
c
      do k=izs,ize
         do j = iys,iye
         do i = 1,nnx
            temp(1,i,j)      = u(i,j,k)
            temp(2,i,j)      = v(i,j,k)
            temp(3,i,j)      = w(i,j,k)
            temp(4,i,j)      = uf(i,j,k)
            temp(5,i,j)      = vf(i,j,k)
            temp(6,i,j)      = wf(i,j,k)
            temp(nvar+3,i,j) = e(i,j,k)
            temp(nvar+4,i,j) = gm(i,j,k,5)
         enddo
         enddo
         do is = 1,nscl
            do j = iys,iye
            do i = 1,nnx
               temp(6+is,i,j) = t(i,j,is,k)
            enddo
            enddo
         enddo
c
         offset = int((k-1),k8)*nsize + nsize2
c        call mpi_file_write_at_all(nvel,offset,temp,n_write,
         call mpi_file_write_at(nvel,offset,temp,n_write,
     +                              mpi_real8,status,ierr)
         if (ierr /= 0) goto 9991
c
      enddo
c
c ---- close file
c
      call mpi_file_close(nvel, ierr)
c
c ---- check file
c
      if (l_root) then
         inquire(file=path_sav_v,exist=there)
         if(.not.there) then
            write(6,8000) nvel,myid
            call mpi_finalize(ierr)
            stop
         endif
         write(6,7000) it,path_sav_v
      endif
c
      deallocate(temp)
c
      return
c --------------------------  errors in writing restart file
 9991 continue
      write(6,6000) nvel, iz
 6000 format(' SR. SAVE_V:',/,
     +       '    trouble cannot write restart file on unit = ',i2,/,
     +       '             at iz = ',i4)
      call mpi_finalize(ierr)
      stop
c --------------------
 7000 format(' **** DATA SET AT IT = ',I6,/,
     +       '      VELOCITY DATA IS WRITTEN IN FILE  ',a80)
 8000 format(' in SAVE_V: trouble writing file ',i5,'  myid = ',i5,
     +       ' at iz = ',i5)
      end

      subroutine save_c(it)
c
c --------------- root process writes constant file
c                 sequential fortan binary
c
      use pars
      use fields
      use fftwk
      use con_data
      use con_stats
c
      logical there
      type(con_d) checkpoint_constants
      character options*8, passwd*1
c
c ---- open file
c
      open(nvelc,err=9992,file=path_sav_c,form='unformatted',
     +                status='unknown')
      checkpoint_constants = c_c
      checkpoint_constants%time = time + dt
      write(nvelc,err=9992) checkpoint_constants, c_s, case
      close(nvelc)
c
        inquire(file=path_sav_c,exist=there)
        if(.not.there) then
           write(6,8001) path_sav_c
           call mpi_finalize(ierr)
           stop
        endif
c -----------------------------  output ok message
      write(6,7001) path_sav_c
c
      return
c --------------------------  errors in writing constant file
 9992 continue
      write(6,6100) nvelc
 6100 format(' SR. SAVE_V:',/,
     +  '    trouble cannot open/write constant file on unit = ',i2)
      call mpi_finalize(ierr)
      stop
c ---------------------
 7001 format('      CONSTANT DATA IS WRITTEN IN FILE  ',a80)
 8001 format(' SR. SAVE_C: Trouble constant file not in path =',a80)
      end

      subroutine save_p
c
c -------------- save pressure file
c
      use pars
      use fields
      include 'mpif.h'
      logical there
c
      integer status(mpi_status_size), ierr
      integer(kind=mpi_offset_kind) :: offset, disp
      integer(kind=k8)              :: nsize, nsize2
c
      real temp(nnx,iys:iye)
c
c ---- open file
c
      call mpi_file_open(mpi_comm_world, path_sav_p,
     +                   mpi_mode_create+mpi_mode_rdwr,
     +                   mpi_info_null, npre, ierr)
c
c ---- set file view
c
      disp = 0
      call mpi_file_set_view(npre,disp,mpi_real8,mpi_real8,
     +                      'native',mpi_info_null,ierr)
c
c ---- write data
c
      nsize   = int(nnx,k8)*nny
      nsize2  = int(nnx,k8)*(iys -1)
      n_write = nnx*(iye+1-iys)
      do k=izs,ize
         do j=iys,iye
         do i=1,nnx
            temp(i,j) = p(i,j,k)
         enddo
         enddo
         offset = int((k-1),k8)*nsize + nsize2
         call mpi_file_write_at(npre,offset,temp,n_write,
     +                              mpi_real8,status,ierr)
      enddo
c
c ---- close file
c
      call mpi_file_close(npre, ierr)
c
c ---- check file
c
      if (l_root) then
         inquire(file=path_sav_p,exist=there)
         if(.not.there) then
            write(6,8000) path_sav_p
            call mpi_finalize(ierr)
            stop
         endif
         write(6,7000) path_sav_p
      endif
c
      return
c -------------------- process write errors
 9991 continue
      write(6,6000) npre, iz
 6000 format(' SR. SAVE_P:',/,
     +       '    trouble cannot write pressure file on unit = ',i2,/,
     +       '             at iz = ',i4)
      call mpi_finalize(ierr)
      stop
c -----------------------
 7000 format('      PRESSURE DATA IS WRITTEN IN FILE  ',a80)
 8000 format(' SR. SAVE_P: Trouble pressure file not in path =',a80)
      end

      subroutine get_units
c
      use pars
c
c -------------- unit numbers for files
c
      nvel   = 20
      npre   = 30
      nvelc  = 50
      ngrd   = 25
c
c ------------- open one diagnostic log per MPI task in debug mode
c
      if(l_debug) then
         nprt = 1
         write(path_prt,'(a,a,a,a,i5.5,a)') trim(path_seed), '/',
     +                                   case_inp, '.mp.', myid, '.out'
         open(nprt,file=path_prt,form='formatted')
      endif
c
      return
      end

      subroutine get_output_filenames
c
c ----------- build file names for velocity, pressure, and constants
c
      use pars
      include 'mpif.h'
      character cgrid*10, num*3
c
c --------------- build character strings for file name
c
      cgrid = '.mp.'
      write(num,'(i3.3)') itn
      call blnk(path_sav_v)
      call blnk(path_sav_p)
      call blnk(path_sav_c)
      path_sav_v = trim(path_sav)//'/u'//
     +                 cgrid(1:4)//case(1:3)//num(1:3)
      path_sav_p = trim(path_sav)//'/p'//
     +                 cgrid(1:4)//case(1:3)//num(1:3)
      path_sav_c = trim(path_sav)//'/u'//
     +                 cgrid(1:4)//case(1:3)//num(1:3)//'.con'
c     path_sav_g = trim(path_sav)//'/'//case(1:3)//'.grid'
c
      return
      end
