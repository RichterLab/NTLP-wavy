      subroutine read_input_file
      use pars
      implicit none
      include 'mpif.h'

      integer :: input_unit, status_code, ierr
      character(len=path_length) :: input_path, message
      character(len=24) :: input_group
      namelist /step_params/ iti,itmax,itstr,it_his,it_viz,itn,
     +                 imean,ihst,iviz,itape,cfl,ifix_dt,fixed_dt
      namelist /io_params/ case_inp,path_seed,path_res
      namelist /computational_params/ ncpu_s,idebug,iflat,ifree,
     +                 isfc,ismlt,iradup,iupwnd,iskew,ibuoy,ifilt,itcut,
     +                 isubs,ibrcl,method,iz_space,ivis0,new_vis,lpbc,
     +                 k_stab,no_pgrad,i_fft,i_sponge
      namelist /physical_params/ domain_x,domain_y,domain_z,
     +                 first_face_height,initial_boundary_layer_height,
     +                 roughness,gravity,reference_temperature,
     +                 surface_temperature,free_atmosphere_gradient,
     +                 geostrophic_u,geostrophic_v,coriolis,dpdx_con,
     +                 heat_flux,spinup_heat_flux,spinup_heat_steps
      namelist /wave_params/ i_move_step,i_spec,i_dir,wave_seed,
     +                 wave_cutoff_divisor,wave_ramp_delay,
     +                 wave_ramp_duration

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
      input_group = 'physical_params'
      read(input_unit,nml=physical_params,
     +     iostat=status_code,iomsg=message)
      if(status_code .ne. 0) go to 900
      input_group = 'wave_params'
      read(input_unit,nml=wave_params,iostat=status_code,iomsg=message)
      if(status_code .ne. 0) go to 900
      close(input_unit)

      if(iti .lt. 0 .or. itmax .le. iti .or. itmax .gt. 999999)
     +   call input_error('Require 0 <= iti < itmax <= 999999')
      if(imean .le. 0 .or. itape .le. 0 .or. itcut .le. 0)
     +   call input_error('imean, itape and itcut must be positive')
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
      if(itn .lt. 0 .or. itn .gt. 999)
     +   call input_error('Checkpoint index itn must be in [0,999]')
      if(ncpu_s .lt. 1 .or. ncpu_s .gt. min(nyg1,nxg1/2+1))
     +   call input_error('ncpu_s is outside the horizontal grid')
      if(mod(numprocs,ncpu_s) .ne. 0 .or.
     +   numprocs/ncpu_s .gt. min(nyg1,nzg1/2))
     +   call input_error('MPI rank count is incompatible with ncpu_s')
      if(mod(nzg1,numprocs/ncpu_s) .ne. 0)
     +   call input_error('Vertical slabs must divide the grid evenly')
      if(min(domain_x,domain_y,domain_z,first_face_height,
     +       roughness,reference_temperature,gravity) .le. 0.0)
     +   call input_error('Domain and physical scales must be positive')
      if(first_face_height .ge. domain_z)
     +   call input_error('first_face_height must be below domain_z')
      if(iflat .ne. 0 .and. iflat .ne. 2)
     +   call input_error('ze7 supports iflat=0 or iflat=2')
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

      if(l_root) then
         write(*,*) 'Run parameters read from ',trim(input_path)
         write(*,nml=step_params)
         write(*,nml=io_params)
         write(*,nml=computational_params)
         write(*,nml=physical_params)
         write(*,nml=wave_params)
      endif
      return
  900 call input_error(trim(input_path)//' &'//trim(input_group)
     +                 //': '//trim(message))
      contains
      subroutine input_error(detail)
      character(len=*), intent(in) :: detail
      write(*,*) trim(detail)
      call mpi_abort(mpi_comm_world,1,ierr)
      end subroutine input_error
      end

      subroutine print_run_state
      use pars, only: case,itn,nnx,nny,nnz,iflat,i_move_step
      use con_data, only: xl,yl,zl,zw1,ugcont,vgcont,fcor,t00,zo,time
      implicit none

      write(*,*) 'Initialized case, checkpoint index, time: ',
     +           case,itn,time
      write(*,*) 'Grid points and domain lengths: ',nnx,nny,nnz,xl,yl,zl
      write(*,*) 'First face height and roughness: ',zw1,zo
      write(*,*) 'Geostrophic wind, Coriolis, reference temperature: ',
     +           ugcont,vgcont,fcor,t00
      write(*,*) 'Surface geometry and wave start step: ',iflat,
     +           i_move_step
      end

      subroutine set_paths
      use pars
      implicit none

      path_sav = path_seed
      path_his = path_seed
      end

      subroutine get_fields
c
c ----------- special routine to read just 3d fields
c             as an initial guess, easy to customize
c             if missing data, etc..
c
      use pars
      use fields
      use fftwk
      use con_data
      use con_stats
      include 'mpif.h'
c
      integer status(mpi_status_size), ierr
      integer(kind=mpi_offset_kind) :: offset, disp
      integer(kind=k8)              :: nsize, nsize2
      real, allocatable, dimension(:,:,:) :: temp
      character*80 path_ran
      logical there
c
      allocate(temp(nvar+4,nnx,iys:iye))
c
c ---------- input file to read from
c
      path_ran = '/glade/scratch/pps/data/les/nsc_wavy/'//
     +           'ub1/u.mp.ub1020'
c
c --------------------- get restart file from local directory
c                       reuse unit number
c
      close(nvel)
c
      inquire(file=path_ran,exist=there)
      if(there) then
         if(l_root) write(6,6001) path_ran
      else
         if(l_root) write(6,6005) path_ran
         stop
      endif
c
c ---- open file
c
      call mpi_file_open(mpi_comm_world, path_ran,
     +                   mpi_mode_create+mpi_mode_rdwr,
     +                   mpi_info_null, nvel, ierr)
c
c ---- set file view
c
      disp = 0
      call mpi_file_set_view(nvel,disp,mpi_real8,mpi_real8,
     +                      'native',mpi_info_null,ierr)
c
c ------------ read 3d fields, make rhs*8
c              grid speed is in file but don't need it for this restart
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
         u_off_set = 0.0
         do j=iys,iye
         do i=1,nnx
            u(i,j,k)  = temp(1,i,j) + u_off_set
            v(i,j,k)  = temp(2,i,j)
            w(i,j,k)  = temp(3,i,j)
            uf(i,j,k) = temp(4,i,j) + u_off_set
            vf(i,j,k) = temp(5,i,j)
            wf(i,j,k) = temp(6,i,j)
            e(i,j,k)  = temp(nvar+3,i,j)
         enddo
         enddo
         do is = 1,nscl
            do j = iys,iye
            do i = 1,nnx
c              t(i,j,is,k) = temp(6+is,i,j)
               t(i,j,is,k) = 0.0
            enddo
            enddo
         enddo
c
      enddo
c
c ---- close file
c
      call mpi_file_close(nvel, ierr)
c
      deallocate(temp)
c
      do k=1,nnz
         ug(k) = ugcont
         vg(k) = vgcont
      enddo
c
      do iz=izs,ize
c
c ---------------- initial guess for pressure
c
         do iy=iys,iye
         do ix=1,nnx
            p(ix,iy,iz) = 0.0
         enddo
         enddo
      enddo
c
      return
c ---------------------------- process errors
  100 continue
      write(6,9000) path_ran, nvel
      call mpi_finalize(ierr)
      stop
c
 9992 continue
      write(6,6100) nvel,iz
      call mpi_finalize(ierr)
      stop
c ---------------------
 6001 format(' SR. GET_FIELDS: FILE READ FOR INITIALIZATION = ',a80)
 6005 format(' 6005, SR. GET_FIELDS: cannot find restart file = ',a80)
 6100 format(' SR. GET_FIELDS: file read error on unit number = ',i2,/,
     +       '               at iz = ',i4)
 9000 format(' 9000, SR. GET_FIELDS: cannot open file =',a80,/,
     +       ' to unit number = ',i2)
      end

      subroutine set_sav(it,istart)
c
c --------- time stepping layout
c
c ----------------------------------------------------------------------
c      it-1          it             it+1
c       0 ----------> 1               2
c       *             *               *
c             dt             dt1             dt_new
c     time
c ----------------------------------------------------------------------
c
c                it-1 = 1 ---------> it=2           3
c                     *               *             *
c                         dt = dt1       dt1 = dt_new
c                                                update dt_new from it = 1
c                    time
c ----------------------------------------------------------------------
c
c --------- dt  = current increment between [it-1,it]
c           dt1 = next increment between [it,it+1]
c           dt_new from flow field at end of current it+1 step
c
      use pars
      use fields
      use con_data
      use con_stats
c
      data ionce /0/
      save ionce
c
      if(it .ne. istart) then
c
c ---------- increment time if not first time through
c
         time=time+dt
      endif
c
      if(istart .eq. 0) then
         dt1 = dt_new
      endif
c
      it=it+1
c
c     dt    = dt1
c     dt1   = dt_new
      mnout = (mod(it,imean).eq.0).or. (it.eq.1)
      mtape = (mod(it,itape).eq.0)
      micut = (mod(it,itcut).eq.0)
      mviz  = .false.
c
c ---------- decide frequency history fields are saved
c
      if(ihst .le. 0) then
         mhis = .false.
      else
         mhis = (mod(it,ihst).eq.0 .and. it .ge. it_his)
      endif
c
c ---------- decide frequency viz fields are saved
c
      if(iviz .le. 0) then
         msave_v = .false.
      else
         mviz = (mod(it,iviz).eq.0)
         msave_v = (mviz .and. it .ge. it_viz)
      endif
c
c ---------- decide whether velocity fields are saved
c
      msave = .false.
      if(it .ge. itstr .and. mtape) then
         itn=itn+1
         msave = .true.
         call get_output_filenames
      endif
c
c --------- decide whether viz files are to be saved
c
      if((iviz .gt. 0) .and. (it .ge. it_viz_nxt)) then
c     if(l_root) then
c       write(6,4501) iviz, it_viz_nxt
c4501   format(' 4501: iviz = ',i5,' it_viz_nxt = ',i5)
c     endif
         call viz_output_filename(it)
         it_viz_nxt = it_viz_nxt + itape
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
        t_zero   = time - dt
        t_stage2 = time - dt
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
c ---------- restart with moving grid
c
        t_stage2 = time - dt
        call start_mesh(it,1)
        t_stage3 = time
        call new_mesh(it)
        call grid_speed(it)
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

      subroutine read_res
c
c -------------- read restart file including constant file
c                changed for iys:iye
c
      use pars
      use fields
      use con_data
      use con_stats
      include 'mpif.h'
c
      integer status(mpi_status_size), ierr
      integer(kind=mpi_offset_kind) :: offset, disp
      integer(kind=k8)              :: nsize, nsize2
      real, allocatable, dimension(:,:,:) :: temp
      allocate(temp(nvar+4,nnx,iys:iye))
c
c ---- open file
c
      call mpi_file_open(mpi_comm_world, path_res,
     +                   mpi_mode_rdonly,
     +                   mpi_info_null, nvel, ierr)
      if(ierr .ne. mpi_success) go to 9992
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
            gm(i,j,k,5) = temp(nvar+4,i,j)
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
c
      deallocate(temp)
c
c ------------ every mpi process reads constant file
c
      rewind(nvelc)
      read(nvelc,err=9993) c_c, c_s, case
      close(nvelc)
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
c ------------------------  process errors from read
c9991 continue
c     write(6,6000) nvel,iz
c6000 format(' SR. READ_RES: hit end of file on unit number = ',i2,/,
c    +       '               at iz = ',i4)
c     call mpi_finalize(ierr)
c     stop
c ---------------------
 9992 continue
      write(6,6100) nvel,iz
 6100 format(' SR. READ_RES: error reading file on unit number = ',i2,/,
     +       '               at iz = ',i4)
      call mpi_finalize(ierr)
      stop
c ---------------------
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

      subroutine save_viz(it)
c
c --------------- save multiple (x-y), (x-z), (y-z), planes of data .
c                 modify recl in all open statements for more or less
c                 variables.
c                 Constant - x, implies yz planes
c                 Constant - y, implies xz planes
c                 Constant - z, implies xy planes
c
c ------------- routine uses send/recv to get information in y-z planes
c
      use pars
      use fields
      use con_data
      use con_stats
      use fftwk
      include 'mpif.h'
c
c ------ for xz and yz planes output z grid also
c
      parameter(nvar_o = 7, nvar_o1 = nvar_o + 1)
c
      integer ix_pick(maxnx),  iy_pick(maxny),  iz_pick(maxnz),
     +        ix_order(maxnx), iy_order(maxny), iz_order(maxnz)
c
      integer istatus(mpi_status_size), ierr
      integer(kind=mpi_offset_kind) :: offset, disp
      integer(kind=k8)              :: nsize, nsize2
c
      real(kind=4), dimension(nvar_o1,nny,izs:ize) :: temp_x
      real(kind=4), dimension(nvar_o1,nnx,izs:ize) :: temp_y
      real(kind=4), dimension(nvar_o,nnx,iys:iye)  :: temp_z
      real, dimension(nvar_o1,iys:iye,izs:ize)     :: buf_send
      real(kind=8), dimension(nnx,0:nnz)           :: z_xz
      real(kind=8), dimension(nny,0:nnz)           :: z_yz
c
c ------------- don't touch
c
      data iviz_x,  iviz_y,  iviz_z  /0, 0, 0/
      data ionce_x, ionce_y, ionce_z, istuff /0, 0, 0, 0/
      data ix_pick, iy_pick, iz_pick /maxnx*0, maxny*0, maxnz*0/
      data ix_order, iy_order, iz_order /maxnx*0, maxny*0, maxnz*0/
      save iviz_x,  iviz_y,  iviz_z,
     +     ix_pick, iy_pick, iz_pick,
     +     ix_order, iy_order, iz_order,
     +     ionce_x, ionce_y, ionce_z, istuff,
     +     npln_x, npln_y, npln_z
c
c ----------- turn on z levels to save. Customize for your own use.
c             Set iz_pick(iz) = iz, ix_pick(ix) = ix, iy_pick(iy) = iy
c             Data is round-robin alternated in the data file for more than
c             1 plane for any particular view.
c
c     iz_pick(3)   = 3
      iz_pick(1)   = 1
      iz_pick(6)   = 6
      iz_pick(10)  = 10
      iz_pick(20)  = 20
      iz_pick(85)  = 85
      iz_pick(180) = 180
      iz_pick(340) = 340
c
c -------------- pick an x-z plane of data (can add more)
c
      iy_pick(1)         = 1
      iy_pick(nny/4)     = nny/4
      iy_pick(nny/2)     = nny/2
      iy_pick((3*nny)/4) = (3*nny)/4
c
c -------------- pick a y-z plane of data (can add more)
c
      ix_pick(nnx/4) = nnx/4
      ix_pick(nnx/2) = nnx/2
      ix_pick(nnx)   = nnx
c
c ------ find total number of z's turned on and open file once
c
      if(ionce_z .eq. 0) then
         npln_z = 0
         do k=1,nnz
            if(iz_pick(k) .eq. k) then
               npln_z = npln_z + 1
               iz_order(k) = npln_z
            endif
         enddo
         ionce_z = 1
         iviz_z =  -npln_z
         if(npln_z .ne. 0) then
            call mpi_file_open(mpi_comm_world, path_viz_xy,
     +                         mpi_mode_create+mpi_mode_rdwr,
     +                         mpi_info_null, nviz_z, ierr)
            disp = 0
            call mpi_file_set_view(nviz_z,disp,mpi_real4,mpi_real4,
     +                            'native',mpi_info_null,ierr)
         endif
      endif
c
c ------ find total number of y's turned on and open file once
c
      if (ionce_y .eq. 0) then
         npln_y = 0
         do j=1,nny
            if(iy_pick(j) .eq. j) then
               npln_y = npln_y + 1
               iy_order(j) = npln_y
            endif
         enddo
         ionce_y = 1
         iviz_y  = -npln_y
         if(npln_y .ne. 0) then
            call mpi_file_open(mpi_comm_world, path_viz_xz,
     +                         mpi_mode_create+mpi_mode_rdwr,
     +                         mpi_info_null, nviz_y, ierr)
            disp = 0
            call mpi_file_set_view(nviz_y,disp,mpi_real4,mpi_real4,
     +                            'native',mpi_info_null,ierr)
         endif
      endif
c
c ------ find total number of x's turned on and open file once
c
      if(ionce_x .eq. 0) then
         npln_x = 0
         do i=1,nnx
            if(ix_pick(i) .eq. i) then
               npln_x = npln_x + 1
               ix_order(i) = npln_x
            endif
         enddo
         ionce_x = 1
         iviz_x  = -npln_x
         if(npln_x .ne. 0) then
            call mpi_file_open(mpi_comm_world, path_viz_yz,
     +                         mpi_mode_create+mpi_mode_rdwr,
     +                         mpi_info_null, nviz_x, ierr)
            disp = 0
            call mpi_file_set_view(nviz_x,disp,mpi_real4,mpi_real4,
     +                            'native',mpi_info_null,ierr)
         endif
      endif
c
      if(istuff .eq. 0 .and. l_root) then
         open(nviz_s,file=path_stuf)
         istuff = 1
      endif
c
c --------- write data, subtract t_ref to increase
c           resolution on 32 bit machines
c
c ---------- xy planes of data
c
      iviz_z  = iviz_z + npln_z
      nsize   = int(nvar_o,k8)*nnx*nny
      nsize2  = int(nvar_o,k8)*nnx*(iys-1)
      n_write = nvar_o*nnx*(iye+1-iys)
      do k=izs,ize
         if(iz_pick(k) .eq. k) then
            km1 = k - 1
            do j=iys,iye
            do i=1,nnx
               temp_z(1,i,j) = u(i,j,k)
               temp_z(2,i,j) = v(i,j,k)
               temp_z(3,i,j) = w(i,j,k)
               temp_z(4,i,j) = (t(i,j,1,k) - t_ref)
c
c ---------- get the pressure field assumes flux form for advection
c
               temp_z(5,i,j) = p(i,j,k) - c23*e(i,j,k) - pxym(k)
c
c ---------- get the flux velocity minus the grid speed
c
               temp_z(6,i,j) = gm(i,j,k,5)
c
               temp_z(7,i,j) = wf(i,j,k)
            enddo
            enddo
            offset = int((iviz_z + iz_order(k) - 1),k8)*nsize + nsize2
            call mpi_file_write_at(nviz_z,offset,temp_z,n_write,
     +                             mpi_real4,istatus,ierr)
            if (ierr .ne. 0) go to 9991
         endif
      enddo
c
c ---------- xz planes of data
c
      iviz_y = iviz_y + npln_y
      nsize  = int(nvar_o1,k8)*nnx*nnz
      nsize2 = int(nvar_o1,k8)*nnx*(izs-1)
      nwrite = (nvar_o1)*nnx*(ize+1-izs)
      do j=iys,iye
         if(iy_pick(j) .eq. j) then
            do k=izs,ize
            km1 = k - 1
            do i=1,nnx
               temp_y(1,i,k) = u(i,j,k)
               temp_y(2,i,k) = v(i,j,k)
               temp_y(3,i,k) = w(i,j,k)
               temp_y(4,i,k) = (t(i,j,1,k) - t_ref)
c
c ---------- get the pressure field
c
               temp_y(5,i,k) =  p(i,j,k) - pxym(k) - c23*e(i,j,k)
c
c ---------- get the flux velocity minus the grid speed
c
c              temp_y(6,i,k) = wf(i,j,k)
c
               temp_y(6,i,k) = gm(i,j,k,5)
c
               temp_y(7,i,k) = wf(i,j,k)
c
c ---------- the shape of the gridlines
c
               temp_y(8,i,k) =  0.5*(zgrid_w(i,j,km1,1) +
     +                               zgrid_w(i,j,k,1))
            enddo
            enddo
            offset = int((iviz_y + iy_order(j) - 1),k8)*nsize + nsize2
            call mpi_file_write_at(nviz_y,offset,temp_y,nwrite,
     +                                mpi_real4,istatus,ierr)
            if (ierr .ne. 0) goto 9992
         endif
      enddo
c
c ---------- yz planes that cut across all processors
c            just have root node on that slab write data
c
      iviz_x  = iviz_x + npln_x
      n_write = nvar_o1*nny*(ize+1-izs)
      nsize   = int(nvar_o1,k8)*nny*nnz
      nsize2  = int(nvar_o1,k8)*nny*(izs-1)
      n_send  = nvar_o1*(ize+1-izs)*(iye+1-iys)
      do i=1,nnx
         if(ix_pick(i) .eq. i) then
c
c ----------- build send buffer
c
            do k=izs,ize
            km1 = k - 1
            do j=iys,iye
               buf_send(1,j,k) = u(i,j,k)
               buf_send(2,j,k) = v(i,j,k)
               buf_send(3,j,k) = w(i,j,k)
               buf_send(4,j,k) = (t(i,j,1,k) - t_ref)
c
c ---------- get the pressure field
c
               buf_send(5,j,k) = p(i,j,k) - pxym(k) - c23*e(i,j,k)
c
c ---------- get the flux velocity minus the grid speed
c
c              buf_send(6,j,k) = wf(i,j,k)
c
               buf_send(6,j,k) = gm(i,j,k,5)
c
               buf_send(7,j,k) = wf(i,j,k)
c
c ---------- shape of the gridlines
c
               buf_send(8,j,k) = 0.5*(zgrid_w(i,j,km1,1) +
     +                                zgrid_w(i,j,k,1))
            enddo
            enddo
            if(myid .ne. iss) then
              call mpi_send(buf_send(1,iys,izs),n_send,
     +                      mpi_real8,iss,1,
     +                      mpi_comm_world,ierr)
            else
              do k=izs,ize
              do j=iys,iye
              do ii=1,nvar_o1
                 temp_x(ii,j,k) = buf_send(ii,j,k)
              enddo
              enddo
              enddo
              do l=iss+1,ise
                 call recv_yz_var(temp_x,nvar_o1,nny,
     +                            iy_s(l),iy_e(l),izs,ize,l)
              enddo
              offset = int((iviz_x + ix_order(i) - 1),k8)*nsize + nsize2
              call mpi_file_write_at(nviz_x,offset,temp_x,n_write,
     +                          mpi_real4,istatus,ierr)
              if (ierr .ne. 0) goto 9993
            endif
         endif
      enddo
c
c ------------- ascii file with facts in it that goes
c               with visualization
c
      if(l_root) then
         write(nviz_s,5000) time, amonin, zi, utau
 5000    format(4e20.8)
      endif
c
c ---- last time step or hit mtape close the files
c
      if (it .eq. itmax .or. mtape) then
         if(npln_z .ne. 0) then
            call mpi_file_close(nviz_z, ierr)
            ionce_z = 0
         endif
         if(npln_y .ne. 0) then
            call mpi_file_close(nviz_y, ierr)
            ionce_y = 0
         endif
         if(npln_x .ne. 0) then
            call mpi_file_close(nviz_x, ierr)
            ionce_x = 0
         endif
         if(l_root) then
            close(nviz_s)
            istuff = 0
         endif
      endif
c
      return
c --------------------------  errors in writing viz file
 9991 continue
      write(6,6000) nviz_z, iz
 6000 format(' SR. SAVE_VIS:',/,
     +       '    trouble cannot write xy viz file on unit = ',i2,/,
     +       '             at iz = ',i4)
      call mpi_finalize(ierr)
      stop
c --------------------------  errors in writing viz file
 9992 continue
      write(6,6100) nviz_y, iz, iviz_y
 6100 format(' SR. SAVE_VIS:',/,
     +       '    trouble cannot write xz viz file on unit = ',i2,/,
     +       '             at iz = ',i4,/,
     +       '            iviz_y = ',i8)
c --------------------------  errors in writing viz file
 9993 continue
      write(6,6200) nviz_x, iz, iviz_x
 6200 format(' SR. SAVE_VIS:',/,
     +       '    trouble cannot write yz viz file on unit = ',i2,/,
     +       '             at iz = ',i4,/,
     +       '            iviz_x = ',i8)
      call mpi_finalize(ierr)
      stop
      end

      subroutine save_bndy(it)
c
c --------------- save boundary shape and boundary speed
c                 as function of time
c                 at same time step as viz files
c
      use pars
      use fields
      use con_data
      use con_stats
      use fftwk
      include 'mpif.h'
c
      parameter(nvar_o = 7)
c
      integer istatus(mpi_status_size), ierr
      integer(kind=mpi_offset_kind) :: offset, disp
      integer(kind=k8)              :: nsize, nsize2
c
      real(kind=4), dimension(7,nnx,iys:iye) :: temp_z
c
c ------------- don't touch
c
      data ionce_z, iviz_z /0, 0/
      save ionce_z, iviz_z
c
c ------ open file once
c
c     write(nprt,4341) nbndy, path_bndy
 4341 format(' 4341 nbndy = ',i5,' path_bndy = ',a80)
c
      if(ionce_z .eq. 0) then
        ionce_z = 1
        call mpi_file_open(mpi_comm_world, path_bndy,
     +                     mpi_mode_create+mpi_mode_rdwr,
     +                     mpi_info_null, nbndy, ierr)
        disp = 0
        call mpi_file_set_view(nbndy,disp,mpi_real4,mpi_real4,
     +                        'native',mpi_info_null,ierr)
      endif
c
c ---------- xy plane of data
c
      iviz_z  = iviz_z + 1
      nsize   = int(nvar_o,k8)*nnx*nny
      nsize2  = int(nvar_o,k8)*nnx*(iys-1)
      n_write = nvar_o*nnx*(iye+1-iys)
c
      if(iss .ne. 0) go to 999
c
      k = 0
c
      do j=iys,iye
      do i=1,nnx
         temp_z(1,i,j) = bndy_t(i,j,1)
         temp_z(2,i,j) = hdot_t(i,j,1)
         temp_z(3,i,j) = u_orbit(i,j)
         temp_z(4,i,j) = v_orbit(i,j)
         temp_z(5,i,j) = w_orbit(i,j)
         temp_z(6,i,j) = -p(i,j,k+1)*gm(i,j,k+1,2)*gm(i,j,k+1,1)
         temp_z(7,i,j) = -p(i,j,k+1)*gm(i,j,k+1,3)*gm(i,j,k+1,1)
      enddo
      enddo
      offset = int((iviz_z - 1),k8)*nsize + nsize2
      call mpi_file_write_at(nbndy,offset,temp_z,n_write,
     +                       mpi_real4,istatus,ierr)
      if (ierr .ne. 0) go to 9991
c
  999 continue
c
c ---- last time step or hit mtape close the files
c
      if(it .eq. itmax .or. mtape) then
         call mpi_file_close(nbndy, ierr)
         ionce_z = 0
         iviz_z  = 0
      endif
c
c
      return
c --------------------------  errors in writing bndy file
 9991 continue
      write(6,6000) nbndy
 6000 format(' SR. SAVE_BNDY:',/,
     +       '    trouble cannot write boundary file on unit = ',i2)
      call mpi_finalize(ierr)
      stop
      end

      subroutine recv_yz_var(temp_x,nvar,nny,iys,iye,izs,ize,ir)
c
      include 'mpif.h'
      integer istatus(mpi_status_size)
c
      real buf(nvar,iys:iye,izs:ize)
      real(kind=4), dimension(nvar,nny,izs:ize) :: temp_x
c
      num = nvar*(ize+1-izs)*(iye+1-iys)
      call mpi_recv(buf(1,iys,izs),num,mpi_real8,ir,1,
     +             mpi_comm_world,istatus,ierr)
      do k=izs,ize
      do j=iys,iye
      do ii=1,nvar
         temp_x(ii,j,k) = buf(ii,j,k)
      enddo
      enddo
      enddo
c
      return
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
      nviz_z = 80
      nviz_y = 82
      nviz_x = 84
      nviz_s = 90
      nbndy  = 91
      ngrd   = 25
c
c ------------- unit number for standard print out
c               for each mpi task
c
      nprt = 1
c
c ------------- open unit for standard printout
c
      write(path_prt,'(a,a,a,a,i5.5,a)') trim(path_seed), '/',
     +                                  case_inp, '.mp.', myid, '.out'
      open(nprt,file=path_prt,form='formatted')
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

      subroutine viz_output_filename(istep)
c
c ------------------- set visualization files,
c                     leaves files in scratch directory
c
      use pars
      include 'mpif.h'
      character iblks*16
c
c --------------- build character strings for file names
c                 with time step
c
      call blnk(iblks)
      iblks(1:1) = '.'
      write(iblks(2:7),'(i6.6)') istep
      iblks(8:8) = '_'
      write(iblks(9:14),'(i6.6)') (istep + itape)
c
      path_viz_xy = trim(path_seed)
     +         //'/viz.'//case(1:3)//iblks(1:14)//'.xy.data'
c
      path_viz_xz = trim(path_seed)
     +         //'/viz.'//case(1:3)//iblks(1:14)//'.xz.data'
c
      path_viz_yz = trim(path_seed)
     +         //'/viz.'//case(1:3)//iblks(1:14)//'.yz.data'
c
      path_stuf = trim(path_seed)
     +         //'/stuff.'//case(1:3)//iblks(1:14)//'.data'
c
      path_bndy = trim(path_seed)
     +         //'/bndy.'//case(1:3)//iblks(1:14)//'.data'
c
c     if(l_root) then
c        write(6,8001) path_viz_xy
c8001    format(' 8001: viz file = ',a80)
c        write(6,8001) path_viz_xz
c        write(6,8001) path_viz_yz
c        write(6,8001) path_stuf
c        write(6,8001) path_seed
c     endif
c
      return
      end
