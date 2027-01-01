      subroutine get_max
c
c --------- routine computes max velocities as sweep through
c           the flux velocity field
c
      use pars
      use fields
      use fftwk
      use con_data
      use con_stats
      include 'mpif.h'
c
      real u_send(6), u_recv(6)
c
      dx_i = 1.0/dx
      dy_i = 1.0/dy
c
      u_temp   = 0.0
      v_temp   = 0.0
      w_temp   = 0.0
      e_temp   = 0.0
      vis_temp = 0.0
      do iz=izs,ize
c
        u_xy = 0.0
        v_xy = 0.0
        w_xy = 0.0
        e_xy = 0.0
        g_xy = gm(1,iys,iz,1)
        do iy=iys,iye
        do ix=1,nnx
c
c          u_xy = amax1(u_xy,abs(u(ix,iy,iz)+stokes(iz)))
c          v_xy = amax1(v_xy,abs(v(ix,iy,iz)))
c          w_xy = amax1(w_xy,abs(w(ix,iy,iz)))
           u_xy = amax1(u_xy,abs(uf(ix,iy,iz)))
           v_xy = amax1(v_xy,abs(vf(ix,iy,iz)))
c          w_xy = amax1(w_xy,abs(wf(ix,iy,iz) - gm(ix,iy,iz,5)))
c          w_xy = amax1(w_xy,abs(wf(ix,iy,iz)),abs(gm(ix,iy,iz,5)))
c
c ------- use below for wf that includes grid_speed
c
           w_xy = amax1(w_xy,abs(wf(ix,iy,iz)))
           e_xy = amax1(e_xy,e(ix,iy,iz))
           g_xy = amax1(g_xy,gm(ix,iy,iz,1))
        enddo
        enddo
        u_xy   = u_xy*dx_i
        v_xy   = v_xy*dy_i
c       wsav   = w_xy
        wsav   = w_xy/abs(dzw(iz))
        w_xy   = w_xy/abs(dzw(iz))
c
c ------- get max allowable diffusivity for scalars
c
        vis_xy = dfac(iz)*3.0*ck*dsl_z(iz)*(g_xy**pow3)*
     +           sqrt(e_xy)/amin1(dx,dy,dzw(iz))**2
c
        u_temp   = amax1(u_xy,u_temp)
        v_temp   = amax1(v_xy,v_temp)
        w_temp   = amax1(w_xy,w_temp)
        e_temp   = amax1(e_xy,e_temp)
        vis_temp = amax1(vis_xy,vis_temp)
c
c       if(iz .le. 15) then
c         write(6,6000) iz, wmax
c6000     format(' in get_dt iz = ',i3,' wmax = ',e15.6)
c       endif
c
      enddo
      u_send(1) = u_temp
      u_send(2) = v_temp
      u_send(3) = w_temp
      u_send(4) = wsav
      u_send(5) = e_temp
      u_send(6) = vis_temp
c
      call mpi_allreduce(u_send,u_recv,6,mpi_real8,
     +     mpi_max,mpi_comm_world,ierror)
c
      umax   = u_recv(1)
      vmax   = u_recv(2)
      wmax   = u_recv(3)
      wabs   = u_recv(4)
      emax   = u_recv(5)
      vismax = u_recv(6)
c
      return
      end

      subroutine get_dt(it)
c
c ---------- routine computes max time step for given cfl number
c            from max's found previously
c
      use pars
      use con_data
      use con_stats
c
      ucfl = umax
      vcfl = vmax
      wcfl = wmax
      vel_max = amax1(ucfl, vcfl, wcfl)
      if(vel_max .le. 0.0) then
          write(6,6000) ucfl, vcfl, wcfl, vel_max
 6000     format('6000, sr. get_dt bad news, umax = ',e15.6,/,
     +           ' vmax = ',e15.6,' wmax = ',e15.6,/,
     +           ' vel_max = ',e15.5,/,
     +           ' infinite time step !!!')
          stop
      endif
c
c ---------------- choose fixed or variable time step
c
      if(ifix_dt .ne. 0) then
c
c ------------- if used, change to fit your problem
c
        dt_new = fixed_dt
        dt     = dt_new
      else
c
c ------------------- new estimate of best time step
c                     from cfl constraint
c
      dt      = cfl/vel_max
      dt_new  = dt
c     dt_new  = cfl/vel_max
c     dt_new = amin1(dt_new, 5.0)
c     dt_new = amin1(dt_new, 1.0)
c     dt_new = amin1(dt_new, 20.0)
c     dt_new = amin1(dt_new, 10.0)
      endif
c
c ---------------- compare against viscous stability limit
c
      if(vismax*dt_new .gt. 0.5) then
         dt_cfl = dt_new
         dt_new = 0.5/vismax
         if(l_root) then
            write(6,6200) dt_new, dt_cfl, vismax
 6200       format(' 6200 get_dt: cfl time step too large',/,
     +      '   viscous time step = ',e15.6,
     +      ' cfl time step = ',e15.6,' vismax = ',e15.6)
         endif
      endif
c
c -------- for safety if restart set timestep = saved timestep in
c          restart file
c
CHECK ... for moving grids?
c
c     if(it .eq. iti .and. iti .ne. 0) then
c       dt_new = dt1
c       dt1    = dt
c       write(nprt,4001) it, iti, dt_new, dt1, dt
c4001   format(' 4001: it = ',i5,' iti = ',i5,
c    +         ' dt_new = ',e15.6,' dt1 = ',e15.6,
c    +         ' dt = ',e15.6)
c     endif
c
      return
      end

      subroutine lterp(n,zary,zpt,i,ip1,ratio)
c
c ---- linear interpolation for zpt in zary, where zary is
c      monotonic increasing or decreasing function
c
      dimension zary(*)
      nm1 = n-1
      if(n.le.1) then
          i = 1
          ip1 = 1
          ratio = 0.0
          go to 999
      endif
      if(zary(1) .lt. zary(2)) go to 1
                               go to 101
    1 continue
c
c **** monotonic increasing array
c
        if(zpt .lt. zary(1)) then
          i = 1
          ip1 = 1
          ratio = 0.0
          go to 999
        else if(zpt .gt. zary(n)) then
          i = n
          ip1 = n
          ratio = 1.0
          go to 999
        endif
        do j=1,nm1
              if(zpt .ge. zary(j) .and.
     $           zpt .le. zary(j+1)) then
                 i = j
                 ip1 = j+1
                 ratio = (zpt - zary(i))/(zary(ip1) - zary(i))
                 go to 999
              endif
        enddo
c
c **** decreasing array
c
  101 continue
        if(zpt .gt. zary(1)) then
          i = 1
          ip1 = 1
          ratio = 0.0
          go to 999
        else if(zpt .lt. zary(n)) then
          i = n
          ip1 = n
          ratio = 1.0
          go to 999
        endif
        do j=1,nm1
              if(zpt .le. zary(j) .and.
     $           zpt .ge. zary(j+1)) then
                 i = j
                 ip1 = j+1
                 ratio = (zpt - zary(i))/(zary(ip1) - zary(I))
                 go to 999
              endif
        enddo
  999 continue
      return
      end

      subroutine setcon
c
      use pars
      use fftwk
      use fftw_wrk
      use con_data
      use con_stats
      include 'mpif.h'
      external get_zi
c
c ----------------- get machine type, can read datadir also
c
c     open(99,file='mach.file')
c     read(99,9000) imach
c9000 format(i1)
c
c     close(99)
c
c ----------- initialize fft
c
      call rffti(nnx,trigx(1,1))
      call rffti(nny,trigx(1,2))
      call cffti(nny,trigc(1))
      call cffti(nnx,trigcx(1))
c
      if(i_fft == 1) then  ! setup fftw plans
         nx_w = nnx
         ny_w = nny
         call plans
      endif
c
c ---------------- set min value of e
c
      if(iocean .eq. 1) then
c
         smal_e = 0.0
         smal_e = 1.0e-12
c        smal_e = 6.0e-03
      else
         smal_e = 1.0e-09
c        smal_e = 0.0
      endif
c
c ----------- non-dimensional pressure gradient
c             assumes box height = wavelength
c
c
c ---------------------- set constants in eddy viscosity model
c
      ck       = 0.1
      ceps     = 0.93
      csmag    = sqrt(ck*sqrt(ck/ceps))
      stab_c   = 0.76
      pow3     = 1.0/3.0
c
c ----------------- set stability constant
c
      stabmin = 1.0e-12
c
c ---------------- minimum dsl length constant
c
      almin_c = 0.0001
c
c -------------------- set viscosity model parameters
c                      to usual values, overridden by iso
c                      dfac is in constant file for calculation
c                      of max eddy viscosity
c
      viscon      = 0.0
      xksurf      = 0.0
      nmatch      = -1
      myid_newvis = 0
      do iz=1,nnz
         dfac(iz) = 1.0
      enddo
c
c -------------- initialize grid restart flag
c
      igrdr = 1
c
c ---------- set constants for pressure iteration
c
      p_surf = 0.0
c
      if(iflat .eq. 0) then
         ip_max    = 2
         ptol      = 0.0
         accel_max = 1.0
         accel_min = 1.0
         do i=1,ip_accel
            accel(i) = 1.0
         enddo
      else
c
c ------- with effectively flat just use 2 iterations
c
         ip_max  = 2
         ptol    = 1.0e-07
c        ptol    = 1.0e-20
c
         if(i3d_surf == 3) then   !  strategy for breaking waves in tank
            ptol      = 1.0e-10
            ip_max    = 35
            ip_max    = 50
            ip_max    = 100
            accel_max = 1.0
            accel_min = 0.1
            ip_ramp   = 30
c
c           accel_max = 1.0
c           accel_min = 1.0
c           ip_max    = 15
c
c
c ---------- for initialization with flat
c
c           ip_max    = 2
c           ptol      = 1.0e-07
c           accel_max = 1.0
c           accel_min = 1.0
c           ip_ramp   = 30
         else                     !  strategy for pbl with surface waves or hills
            ptol      = 1.0e-10
c           ip_max    = 30
c           ip_max    = 5
            ip_max    = 10
            ip_max    = 30
            ip_max    = 50
            ip_max    = 100
c
c           ip_max    = 1 ! with wave amplitude = 0
c
            accel_max = 1.0
            accel_min = 1.0
            ip_ramp   = 10
         endif
         d_accel   = (accel_max - accel_min)/float(ip_ramp - 1)
         do i=1,ip_accel
            accel(i) = accel_max
         enddo
         do i=1,ip_ramp
            accel(i) = float(i-1)*d_accel + accel_min
         enddo
         if(l_debug) write(nprt,1017) (i,accel(i),i=1,ip_accel)
 1017    format(' 1017: acceleration parameters',/,
     +          ' i ',5x,' accel',/,(i5,e15.6))
      endif
c
c -------------- set grid generation factor for type of simulation
c                in routines exp_grid, exp_grid2
c
         if(i3d_surf == 0) then
            a_exp_grd   = 0.020
            a_exp_grd2  = 0.00010
            a_decay     = 3.0
         elseif(i3d_surf == 1) then
            a_exp_grd   = 0.020
            a_exp_grd2  = 0.00010
            a_decay     = 3.0
         elseif(i3d_surf == 2) then
            a_exp_grd   = 0.020
            a_exp_grd2  = 0.00010
            a_decay     = 3.0
         elseif(i3d_surf == 3) then
c           a_exp_grd   = 50.00
            a_exp_grd   = 11.65
            a_exp_grd2  = -1000.0 ! fix for tank simulations
            a_decay     = 3.0
         endif
c
c -------------- create mpi operation to find max and location
c                using local gradient method
c
      call mpi_op_create(get_zi,.true.,ziloc,ierror)
c
c ---------- define coefficients for 3-order runge-kutta
c            time stepping scheme, borrowed from Spalart,
c            Moser and Rogers, J. Comp. Physics 3/21/90
c            Note this is a simplier version since all terms
c            are lumped in the non-linear terms.
c            cfl number is for an entire runge-kutta step
c            in this case three stages. cfl = max(u)*dt/dx
c
c            see jcp article by berkooz for time steps
c
      zetas(1) = 0.0
      zetas(2) = -17.0/60.0
      zetas(3) = -5.0/12.0
      gama(1)  = 8.0/15.0
      gama(2)  = 5.0/12.0
      gama(3)  = 3.0/4.0
c
      etas(1)  = 0.0
      etas(2)  = 8.0/15.0
      etas(3)  = 2.0/3.0
c
c ----------- a full step, at the new time
c
      etas(4)  = 1.0
c
c     cfl = 0.63
c
c     cfl = 0.30
c     cfl = 0.10
c
c --------- set stationary flag on a restart
c           see sr. set_sav for tests
c
      imesh = 0
c
      return
c
      end

      subroutine setup(it)
c
      use pars
      use fields
      use fftwk
      use con_data
      use con_stats
c
      it = iti
c
c ------------ turn on new sgs model at a particular step
c
      if(it .ge. new_vis .and. ivis0 .eq. 1) then
          ivis = 1
      else
          ivis = 0
      endif
c
      if(igrdr . eq. 3) then
         if(l_root) then
            write(6,6)iti,utau,tsfcc(1) ,qstar(1)
            write(6,510)
            write(6,520) wtsfc(1),utau,amonin,dtdzf(1),zody,zo
     +            ,cdbtm,ugcont
            call print(6,it,1,nnz)
         endif
          if(l_debug) then
            write(nprt,6)iti,utau,tsfcc(1) ,qstar(1)
            write(nprt,510)
            write(nprt,520) wtsfc(1),utau,amonin,dtdzf(1),zody,zo
     +            ,cdbtm,ugcont
            call print(nprt,it,izs,ize)
          endif
      endif
c     if(ifilt.eq.1)call filter
      if(l_root) then
         write(6,1) nnx,nny,nnz,ismlt,ifilt,iti,itmax,
     +             iupwnd,ibuoy,itcut,
     +             dt,zo,tsfcc(1),isubs,ibrcl,
     +             method, iocean, ivis
      endif
      if(l_debug) then
         write(nprt,1) nnx,nny,nnz,ismlt,ifilt,iti,itmax,
     +             iupwnd,ibuoy,itcut,
     +             dt,zo,tsfcc(1),isubs,ibrcl,
     +             method, iocean, ivis
      endif
c
c -------------- boundary condition flags
c
      ibcu = iradup
c     ibcu = -1
      ibcl = 0
c
c -------------------- wavenumbers, introduce a normalized
c                      set of wavenumbers to eliminate computation
c                      in derivatives , xderiv, yderiv
c
      do i=1,nnx
         xkn(i) = float(i-1)*pi2/xl
         if(i.gt.ncx)xkn(i) = -float(nnx-i+1)*pi2/xl
      enddo
      fn = 1.0/float(nnx)
      do i=1,nnx
         xk(i)  = xkn(i)*fn
         xkk(i) = xkn(i)*xkn(i)*fn
      enddo
      do i=1,nny
         ykn(i) = float(i-1)*pi2/yl
         if(i.gt.ncy)ykn(i) = -float(nny-i+1)*pi2/yl
      enddo
      fn = 1.0/float(nny)
      do i=1,nny
         yk(i)  = ykn(i)*fn
         ykk(i) = ykn(i)*ykn(i)*fn
      enddo
      ii = -1
      do i=1,ncx
         ii = ii + 2
         temp = xkn(i)**2
         do j=1,nny
            temp1       = temp + ykn(j)**2
            xks(ii,j)   = temp1
            xks(ii+1,j) = temp1
         enddo
      enddo
      xnn = abs(batag*dtdzf(1))
c
c ----------- choose correct sign so gravity waves
c             propagate out of the domain
c
      sgn = 1.0
      if(iocean .eq. 1) sgn = -1.0
      if(ibcu.eq.1) then
         do iy=1,nny
         do ix=1,nnxp2
            if(xks(ix,iy) .le. 0.) then
              wavexy(ix,iy) = 0.0
            else
              wavexy(ix,iy) = sgn*sqrt(xnn/xks(ix,iy))
            endif
         enddo
         enddo
      endif
c
c -------------------- set length scale for SGS model
c
      if(iz_space .eq. 0) then
c
c ------------- uniform vertical spacing
c
      dx32 = dx*3./2.
      dy32 = dy*3./2.
      dsl  = (abs(dx32*dy32*dzw(1)))**(1./3.)
      dslg = dsl
c
c --------------------- create dsl array for easy indexing in comp1
c
      do iz=0,nnzp1
         dsl_z(iz) = dslg
      enddo
      if(l_root)  write(6,2000) dsl
      if(l_debug) write(nprt,2000) dsl
      if(l_root) write(6, 4033) (iz,dsl_z(iz),iz=0,nnz+1)
c
c ------------- variable vertical spacing
c
      else
c
c ----------- just estimate dsl for average spacing
c
         dx32 = dx*3./2.
         dy32 = dy*3./2.
c
         dsl_max = (abs(dx32*dy32*dzw(0)))**pow3
         do iz=0,nnzp1
            dsl_z(iz) = (abs(dx32*dy32*dzw(iz)))**pow3
            if(dsl_z(iz) .gt. dsl_max) dsl_max = dsl_z(iz)
         enddo
c        do iz=0,nnzp1
c           dsl_z(iz) = dsl_max
c        enddo
         dsl  = dsl_max
         dslg = dsl
         if(l_root) write(6, 4033) (iz,dsl_z(iz),iz=0,nnz+1)
      endif
c
c -------- SPECIAL for grid refinement study
c
c     nnx_c = 128
c     nny_c = 128
c     nnz_c = 128
c     dx32  = float(nnx)/float(nnx_c)*dx*1.5
c     dy32  = float(nny)/float(nny_c)*dy*1.5
c     dzw_c = float(nnz)/float(nnz_c)*dzw(1)
c
c     dsl  = (abs(dx32*dy32*dzw_c))**(1./3.)
c     dslg = dsl
c     if(l_root)  write(6,2100) dsl
c     if(l_debug) write(nprt,2100) dsl
c
c --------------------- create dsl array for easy indexing in comp1
c
c     do iz=0,nnzp1
c        dsl_z(iz) = dslg
c     enddo
      if(l_root) write(6, 4033) (iz,dsl_z(iz),iz=0,nnz+1)
c
      gridr = 1.0
      sml_eg = smal_e*gridr
c
c -------------------- set viscosity model parameters
c                      now in setcon
c
c     if(ivis .ne. 1) then
c       viscon = 0.0
c       xksurf = 0.0
c       nmatch = -1
c       myid_newvis = 0
c       do iz=1,nnz
c          dfac(iz) = 1.0
c       enddo
c     endif
c ------------------- set stokes velocity for atmos/oceanic flow
c
      call stokesv
c
c --------- special for moving 3d surface
c
      if(i3d_surf .eq. 1) then
         call surf_setup
      elseif(i3d_surf .eq. 2) then
         call surf_setup_gabls
      elseif(i3d_surf .eq. 3) then
         call surf_setup_tank
      endif
c
c --------- can add a time factor so as to skip into any part of
c           the specified geostrophic arrays. time factor in seconds
c
      t_factor = 7200.0
c
c ---------- for print out to get more digits
c
      t_ref = t00
c
c -------------- for wind tunnel simulations
c                account for box height
c
c     t_ref      = 0.0
c
      if(icase .eq. surface_layer_case) dpdx_con_z = dpdx_con/zl
c
c -------------------- specify cooling rate and initial
c                      temperature even for restarts
c                      from runs with DM
c
      c_rate   = 0.375/3600.0
      t_surf_i = 287.99999
c
c -------------------- do not look for zi below zi_min
c
      zi_min = 30.0
      if(iocean .eq. 1) zi_min = -5.0
      iz_min = 1
      do iz=1,nnz-1
         if(zz(iz) .lt. zi_min .and.
     +      zz(iz+1) .ge. zi_min) iz_min = iz
      enddo
      if(l_root) then
         write(6,9000) zi_min, iz_min
      endif
c
c -------- for curvy bottom set the distribution
c          of specified heat flux. customize for
c          particular use
c
      call set_lower_bc
c
      call sponge
c
 9998 continue
      return
c --------------------------- format statements
    6 format(///,' DATA FROM RESTART FILE AT STEP =',I5,
     +       ' U_* = ',e15.6,' TS = ',e15.6,' Q_* = ',e15.6,///)
  510 format(' RESTART ***** CASE WITH : ******',/)
  520 format(' WT = ',e12.4,', U_* = ',e12.4,', L = ',e12.4,
     +       ', DTDZ FREE = ',e12.4,', ZODY = ',e12.4,/,10x,
     +       '  ZO(BTM) = ',e12.4,', CDBTM = ',e12.4,
     +       ', UG = ',e12.4)
    1 format(10x,' NNX = ',i5,',  NNY = ',i5,
     + ',  NNZ = ',i5,/,10x,' SFC SMLT = ',i1,
     + ',  FILTER = ',i1,
     + ',  ITI = ',i6,',  ITMAX = ',i6,/,10x,
     + ' IUPWIND = ',i1,',  BUYNCY = ',i1,
     + ',  ITCUT = ',i1,/,10x,
     + ' DT = ',e15.6,',  ZO = ',e15.6,',  TS = ',e15.6,
     + ',  SUBSD = ',i1,/,
     + 10x,' BRCLICITY = ',i1,',  METHOD = ',i1,',  IOCEAN = ',i1,
     + ',  IVIS = ',i1)
 4033 format(' Eddy viscosity length scale for variable z meshes',/,
     +          ' iz ',5x, ' dsl ',/,(i3,5x,e15.6))
 2000 format(10x,' DSL = ',e15.6)
 2100 format(10x,' DSL coarse = ',e15.6)
 9000 format(' Search for zi above the height = ',e15.6,/,
     +       ' iz_min = ',i5)
      end

      subroutine nblnk(word)
      parameter (nmax=304)
      character wordt*304, word*(*)
      nchar = len(word)
      if(nchar .gt. nmax) then
         write(6,6000) nchar,nmax
 6000    format(' TROUBLE, IN SR. NBLNK : NCHAR = ',i6,
     +          ' EXCEEDS NMAX = ',i6)
         stop
      endif
      jj = 0
      do j=1,nchar
         if(word(j:j) .ne. ' ') then
            jj = jj + 1
            wordt(jj:jj) = word(j:j)
         endif
         word(j:j) = ' '
      enddo
      do j=1,jj
         word(j:j) = wordt(j:j)
      enddo
c
      return
      end

      subroutine blnk(word)
      character word*(*)
      nchar = len(word)
      do j=1,nchar
         word(j:j) = ' '
      enddo
c
      return
      end

      subroutine iso(it)
c
CHECK new eddy viscosity ivis0 = 0 for testing
c
      use pars
      use fields
      use fftwk
      use con_data
      use con_stats
      include 'mpif.h'
c
      real sfk(1:nnz)
c
c ---- get isotropy factor and scale it to match at the matching
c      height. uses boundary conditions from lower and upper.
c
      do iz=1,nnz
c        dfac(iz) = 1.0
         dfac(iz) = 0.0
         sfk(iz)  = 0.0
      enddo
      do iz=izs,ize
         dfac(iz) = 1.0
      enddo
c
c ------ set nmatch equal to fraction of initial zi in sr. random
c
c     nmatch = izi/2
c     nmatch = 16
      nmatch = 48
      do i=0,numprocs-1,ncpu_s
         if(nmatch .ge. iz_s(i) .and.
     +      nmatch .le. iz_e(i)) myid_newvis = i
      enddo
c
      do iz=izs,min(ize,nmatch)
         izp1 = iz + 1
         izm1 = iz - 1
c        weit = dzw(iz)/(dzw(iz) + dzw(izp1))
c        weit1 = 1.0 - weit
c
c ---- get fluctuating strains
c
         do j=iys,iye
         do i=1,nnx
            s11 = weitm(iz)*ux(i,j,iz)**2 + weit(iz)*ux(i,j,izp1)**2
            s22 = weitm(iz)*vy(i,j,iz)**2 + weit(iz)*vy(i,j,izp1)**2
            wz  = (w(i,j,iz)-w(i,j,izm1))*dzw_i(iz)
            wzp = (w(i,j,izp1)-w(i,j,iz))*dzw_i(izp1)
            s33 = weit(iz)*wzp**2 + weitm(iz)*wz**2
            s12 = weitm(iz)*(uy(i,j,iz) + vx(i,j,iz))**2 +
     +            weit(iz)*(uy(i,j,izp1) + vx(i,j,izp1))**2
            s13 = (((u(i,j,izp1) - u(i,j,iz) +
     +            u_mn(iz) - u_mn(izp1))*dzu_i(izp1) +
     +            wx(i,j,iz)))**2
            s23 = (((v(i,j,izp1) - v(i,j,iz) +
     +          v_mn(iz) - v_mn(izp1))*dzu_i(izp1) +
     +          wy(i,j,iz)))**2
            sfk(iz) = sfk(iz) + 2.0*(s11 + s22 + s33) +
     +                       s12 + s13 + s23
         enddo
         enddo
         sfk(iz) = sfk(iz)*fnxy
      enddo
      call mpi_sum_z(sfk,i_root,myid,nnz,1)
c
      do iz=izs,min(ize,nmatch)
         izp1 = iz + 1
         izm1 = iz - 1
c
         sfk(iz) = sqrt(sfk(iz))
         smk = sqrt((u_mn(izp1)-u_mn(iz))**2 +
     +              (v_mn(izp1)-v_mn(iz))**2)*abs(dzu_i(izp1))
         if(sfk(iz) .le. 0. .and. smk .le. 0.) then
           dfac(iz) = 1.0
         else
           dfac(iz) = sfk(iz)/(sfk(iz) + smk)
         endif
c     if(l_root) write(6,6001) iz,sfk(iz),smk,dfac(iz)
 6001 format(' iz = ',i3,' sfk = ',e15.6,
     +       ' smk = ',e15.6,' dfac = ',e15.6)
      enddo
c
c
c ---- rescale ratio to give unity at match height
c      and if nested grid match value at upper boundary
c      of coarser grid
c
      if(myid .eq. myid_newvis) then
         dfacm = dfac(nmatch)
      endif
c
      call mpi_bcast(dfacm,1,mpi_real8,
     +              myid_newvis,mpi_comm_world,ierr)
c
      do iz=izs,min(ize,nmatch)
         dfac(iz) = dfac(iz)/dfacm
         dfac(iz) = amax1(dfac(iz), 0.1)
         dfac(iz) = amin1(dfac(iz), 1.0)
      enddo
c
c --------- gather dfac on all processes for printing and use in tke_vis
c           use reduce and divide by number of slab cpus
c
      call mpi_sum_z(dfac,i_root,myid,nnz,1)
      fncpu_s = 1.0/float(ncpu_s)
      do iz=1,nnz
         dfac(iz) = dfac(iz)*fncpu_s
      enddo
c
c     call mpi_gath_root(dfac(izs),dfac(1),iz_s,iz_e,izs,ize,nnz,
c    +                   myid,numprocs,ncpu_s)
c
c     if(l_root) write(6,6000) nmatch,ivis,(iz,dfac(iz),iz=1,nnz)
 6000 format(' in sr. iso, nmatch = ',i3,/,
     +       ' ivis = ',i3,'iz',5x,'dfac',/,(i3,1x,e15.6))
c     write(nprt,3001) (iz,dfac(iz),iz=1,nnz)
 3001 format(' iz ',5x,' dfac ',/,(i5,e15.6))
      return
      end

      subroutine surfvis(it)
c
c FIX for transformed grids
c
      use pars
      use fields
      use fftwk
      use con_data
      use con_stats
      include 'mpif.h'
      real xkvis(nnx,iys:iye), alwk(nnx,iys:iye)
c
      real send(3), buf(3)
c
      xksurf = 0.0
      viscon = 0.0
      vise   = 0.0
c
c ----------- only root process(es) compute
c
      if(iss .eq. 0) then

c     ck = 0.1
c     csmag = 0.18
c     xkmax  = dzdz/dt/5.
      iz   = 1
      izm1 = iz - 1
      izp1 = iz + 1
c     xkmax  = dzu(izp1)*dzu(izp1)/(5.0*dt)
      dz_i = dzu_i(izp1)
      if(iocean .eq. 1) then
         call sufto(it)
      else
         call suft(it)
      endif
      if(zol .eq. 0.0) then
         zeta = 0.0
      else
         zeta = abs(z(1))/amonin
      endif
      if(ismlt .eq. 1) then
          call busngr(zeta,phim,phis,psim,psis)
      else
          call fzol(zeta,phim,phis,psim,psis)
      endif
      viscon = vk*abs(z(1))/(utau*phim)
      vise   = utau*vk*abs(z(1))/phim
c
c ---- get special value at z1 to match with surface layer
c
      uws = 0.0
      vws = 0.0
      do iy=iys,iye
      do ix=1,nnx
         uws = uws + 0.5*(u(ix,iy,iz)-u_mn(iz) +
     +         u(ix,iy,izp1) - u_mn(izp1))*(w(ix,iy,iz)-w_mn(iz))
         vws = vws + 0.5*(v(ix,iy,iz)-v_mn(iz) +
     +         v(ix,iy,izp1) - v_mn(izp1))*(w(ix,iy,iz)-w_mn(iz))
      enddo
      enddo
      uws = uws*fnxy
      vws = vws*fnxy
c
c ---- get average fluctuating eddy viscsoity
c
      do iy=iys,iye
      do ix=1,nnx
         e(ix,iy,iz)=amax1(e(ix,iy,iz),sml_eg)
      enddo
      enddo
      dslk = amin1(dsl,vk*abs(z(iz))/csmag)
c     stabmin = 1.e-12
c     almin = 0.0001*dsl
      almin = almin_c*dsl_z(iz)
      do iy=iys,iye
      do ix=1,nnx
         alwk(ix,iy)=dslk
c
c --------no stability corrected length scales when
c         new eddy viscosity is on
c
c         stab=batag*(t(ix,iy,1,izp1)-t(ix,iy,1,iz))*dz_i
c         if(stab.gt.stabmin) then
c           als = stab_c*sqrt(e(ix,iy,iz)/stab)
c           alwk(ix,iy) = amin1(dslk,als)
c         endif
c         alwk(ix,iy)=amax1(almin,alwk(ix,iy))
         xkvis(ix,iy)=ck*alwk(ix,iy)*sqrt(e(ix,iy,iz))*dfac(1)
c        xkvis(ix,iy)=amin1(xkvis(ix,iy),xkmax)
      enddo
      enddo
c
c ---- get average viscosity
c
      xkavg = 0.0
      do iy=iys,iye
      do ix=1,nnx
         xkavg = xkavg + xkvis(ix,iy)
      enddo
      enddo
      xkavg = xkavg*fnxy
c
      buf(1) = uws
      buf(2) = vws
      buf(3) = xkavg
      call mpi_sum_xy(buf,myid,iss,ise,3)
c
      uws   = buf(1)
      vws   = buf(2)
      xkavg = buf(3)
c
      xkz1 = vise - sqrt(uws**2 + vws**2)*viscon
      xksurf =  xkz1 - xkavg
      xksurf = amax1(xksurf,0.0)
      xksurf = amin1(xksurf,vise)
c     if(l_root) write(6,6000) dfac(1), xkavg, xkz1, vise, xksurf
 6000 format(' dfac = ',e12.4,' xkavg = ',e12.4,' xkz1 = ',e12.4,/,
     +       ' vise = ',e12.4,' xksurf = ',e12.4)
c
      endif
c
c ---------- broadcast values to other processes
c
      send(1) = xksurf
      send(2) = viscon
      send(3) = vise
c
      call mpi_bcast(send,3,mpi_real8,
     +              i_root,mpi_comm_world,ierr)
c
      xksurf = send(1)
      viscon = send(2)
      vise   = send(3)
c
      return
      end

      subroutine comp1(istep,it)
c
c ----- 3-order runge-kutta time stepping and monotone scalar fluxes in x,y,z.
c       designed to use mpi in x & y directions.
c       variables advanced are (u,v,w,e,theta)/J
c
      use pars
      use fields
      use fftwk
      use con_data
      use con_stats
      include 'mpif.h'
      integer istatus(mpi_status_size)
c
      parameter(js = 8, ns = 3, nstat = js + ns*nscl)
      real stat(1:nnz,nstat), surface_flux(2+nscl)
c
c ------ temp arrays to hold rhs from step n-1 and
c        field variables from step n
c
      real urhs(nnx,iys:iye,izs:ize),
     +     vrhs(nnx,iys:iye,izs:ize),
     +     wrhs(nnx,iys:iye,izs:ize),
     +     erhs(nnx,iys:iye,izs:ize),
     +     trhs(nnx,iys:iye,nscl,izs:ize)
c
c ------------ build rhs with u/J from last time step
c              when the routine is entered (u,v,w,e,theta) are
c              free of (1/J)
c
      do k=izs,ize
         do j=iys,iye
         do i=1,nnx
            urhs(i,j,k) = u(i,j,k)*gm(i,j,k,1) + dtzeta*r1(i,j,k)
            vrhs(i,j,k) = v(i,j,k)*gm(i,j,k,1) + dtzeta*r2(i,j,k)
            wrhs(i,j,k) = w(i,j,k)*gm(i,j,k,1) + dtzeta*r3(i,j,k)
            erhs(i,j,k) = e(i,j,k)*gm(i,j,k,1) + dtzeta*r5(i,j,k)
         enddo
         enddo
      enddo
c
      do k=izs,ize
         do l=1,nscl
         do j=iys,iye
         do i=1,nnx
            trhs(i,j,l,k) = t(i,j,l,k)*gm(i,j,k,1) + dtzeta*r4(i,j,l,k)
         enddo
         enddo
         enddo
      enddo
c
c --------- get viscosity and rhs of (e,u,v,w)-equations
c           at next step
c
      call tke_vis(istep)
c
      call rhs_uvw(istep)
c
c -------- evaluate rhs of scalar equations
c
      do l=1,nscl
         call rhs_scl(istep,l)
      enddo
c
c -------- collect lower-face SGS fluxes at the same stage as profiles
c
      if(istep .eq. 1 .and. mhis) then
         surface_flux = 0.0
         if(izs .eq. 1) surface_flux =
     +                  [uwsb_surface,vwsb_surface,wtsb_surface]
         call mpi_sum_z(surface_flux,i_root,myid,2+nscl,0)
         if(l_root) then
            uwsb_surface = surface_flux(1)
            vwsb_surface = surface_flux(2)
            wtsb_surface = surface_flux(3:2+nscl)
         endif
      endif
c
c ---------- gather stat sums on root processor
c            using mpi_reduction over all processors
c
      if(istep .eq. 1) then
c
        do j=1,nstat
        do k=1,nnz
           stat(k,j) = 0.0
        enddo
        enddo
        do k=izs,ize
           stat(k,1) = uwsb(k)
           stat(k,2) = vwsb(k)
           stat(k,3) = wwsb(k)
           stat(k,4) = tr_tau(k)
           stat(k,5) = triz(k)
           stat(k,6) = shrz(k)
           stat(k,7) = t_diss(k)
           stat(k,8) = buyz(k)
        enddo
        m1 = js
        m2 = js + nscl
        m3 = js + 2*nscl
        do l=1,nscl
           do k=izs,ize
              stat(k,m1+l) = utsb(k,l)
              stat(k,m2+l) = vtsb(k,l)
              stat(k,m3+l) = wtsb(k,l)
           enddo
        enddo
        call mpi_sum_z(stat(1,1),i_root,myid,nstat*nnz,1)
        do k=1,nnz
           uwsb(k)   = stat(k,1)
           vwsb(k)   = stat(k,2)
           wwsb(k)   = stat(k,3)
           tr_tau(k) = stat(k,4)
           triz(k)   = stat(k,5)
           shrz(k)   = stat(k,6)
           t_diss(k) = stat(k,7)
        enddo
        do l=1,nscl
           do k=1,nnz
              utsb(k,l) = stat(k,m1+l)
              vtsb(k,l) = stat(k,m2+l)
              wtsb(k,l) = stat(k,m3+l)
           enddo
        enddo
        do k=1,nnz
           buyz(k) = batag*wtsb(k,1) + stat(k,8)
        enddo
c
c -------- end if block
c
      endif
c
c ------- save old rhs in field variables for RK-advancement
c         add new rhs for computation of flux velocities
c         at this stage field variables are (u,v,w,e,theta)/J
c
      do k=izs,ize
         do j=iys,iye
         do i=1,nnx
            u(i,j,k) = urhs(i,j,k) + dtgama*r1(i,j,k)
            v(i,j,k) = vrhs(i,j,k) + dtgama*r2(i,j,k)
            w(i,j,k) = wrhs(i,j,k) + dtgama*r3(i,j,k)
            e(i,j,k) = erhs(i,j,k) + dtgama*r5(i,j,k)
         enddo
         enddo
      enddo
      do k=izs,ize
         do l=1,nscl
         do j=iys,iye
         do i=1,nnx
            t(i,j,l,k) = trhs(i,j,l,k) + dtgama*r4(i,j,l,k)
         enddo
         enddo
         enddo
      enddo
c
c --------- generate rhs of contravariant flux velocities equations
c           at cell faces
c
      call rhs_flux_vel(istep)
c
      return
      end

      subroutine rhs_flux_vel(istep)
c
c ------ get rhs of intermediate velocity (uf,vf,wf)
c        by interpolating from cell center values.
c        extrapolate from interior to get surface value for wf.
c        assumes that rhs of the (u,v,w) equations are
c        multiplied by (1/J) from comp1, ie,
c        the right sides used in the interpolation here
c        are (u/J,v/J,w/J).
c
      use pars
      use fields
      use fftwk
      use con_data
      use con_stats
      include 'mpif.h'
      real fs(nnx,iys:iye,3), fr(nnx,iys:iye,3)
      integer istatus(mpi_status_size)
      real wfi_sum(0:nnz)
c
c --------- Send updated (u,v,w) (from comp1)
c           to processor below the current myid to
c           get the contravariant flux velocities.
c
      nb = myid - ncpu_s
      nt = myid + ncpu_s
      if(iss .eq. 0) then
         nb = mpi_proc_null
      endif
      if(ise .eq. numprocs-1) then
         nt = mpi_proc_null
      endif
      nsend = 3*nnx*(iye + 1 - iys)
      nrecv = nsend
      do j=iys,iye
      do i=1,nnx
         fs(i,j,1) = u(i,j,izs)
         fs(i,j,2) = v(i,j,izs)
         fs(i,j,3) = w(i,j,izs)
      enddo
      enddo
      call mpi_sendrecv(
     +     fs(1,iys,1),nsend,mpi_real8,nb,2,
     +     fr(1,iys,1),nrecv,mpi_real8,nt,2,
     +     mpi_comm_world,istatus,ierr)
      if(ise .ne. numprocs-1) then
         do j=iys,iye
         do i=1,nnx
            u(i,j,ize+1)  = fr(i,j,1)
            v(i,j,ize+1)  = fr(i,j,2)
            w(i,j,ize+1)  = fr(i,j,3)
         enddo
         enddo
      endif

c
c ---------- get mean of wfi
c
      do k=0,nnz
         wfi_sum(k) = 0.0
      enddo
c
      do k=izs,ize
         km1 = k - 1
         kp1 = k + 1
         if(k .eq. nnz) then
c
c ------------ don't worry about upper bc for wf,
c              correct value is used in psolver
c
           do j=iys,iye
           do i=1,nnx
              wfi(i,j,k) = wfbc(i,j,1)
              ufi(i,j,k) = u(i,j,k)
              vfi(i,j,k) = v(i,j,k)
           enddo
           enddo
         else
           do j=iys,iye
           do i=1,nnx
              ufi(i,j,k) = u(i,j,k)
              vfi(i,j,k) = v(i,j,k)
              wf_k       = w(i,j,k)*gm(i,j,k,4)  +
     +                     u(i,j,k)*gm(i,j,k,2)  +
     +                     v(i,j,k)*gm(i,j,k,3)
              wf_kp1     = w(i,j,kp1)*gm(i,j,kp1,4)  +
     +                     u(i,j,kp1)*gm(i,j,kp1,2)  +
     +                     v(i,j,kp1)*gm(i,j,kp1,3)
              wf_km1     = w(i,j,km1)*gm(i,j,km1,4)  +
     +                     u(i,j,km1)*gm(i,j,km1,2)  +
     +                     v(i,j,km1)*gm(i,j,km1,3)
              wfi(i,j,k) = wf_k*weitm(k) + wf_kp1*weit(k) - gm(i,j,k,5)
c
c -------- cubic interpolation
c
c             aa         = dzu(kp1)
c             bb         = -dzu(k)
c             cc         = dzu(kp1)**2
c             dd         = dzu(k)**2
c             det        = aa*dd - bb*cc
c
c             a_rhs      = wf_kp1 - wf_k
c             b_rhs      = wf_km1 - wf_k
c             det_x      = (a_rhs*dd - b_rhs*cc)/det
c             det_y      = (aa*b_rhs - bb*a_rhs)/det
c
c             dzw_2      = dzw(k)*0.5
c             wfi(i,j,k) = wf_k + dzw_2*det_x + dzw_2*dzw_2*det_y -
c    +                     gm(i,j,k,5)
           enddo
           enddo
         endif
c
         do j=iys,iye
         do i=1,nnx
            wfi_sum(k) = wfi_sum(k) + wfi(i,j,k)
         enddo
         enddo
         wfi_sum(k) = wfi_sum(k)*fnxy
c
c ------------ set surface value = boundary condition
c
         if(k == 1) then
            do j=iys,iye
            do i=1,nnx
               wfi(i,j,km1) = 0.0
            enddo
            enddo
         endif
c
      enddo
c
c
      call mpi_sum_z(wfi_sum(0),i_root,myid,nnz+1,1)
c
c -------  take out mean here
c
      do k=izs,ize
         do j=iys,iye
         do i=1,nnx
            wfi(i,j,k) = wfi(i,j,k) - wfi_sum(k)
         enddo
         enddo
      enddo
c
      if(izs == 1) then
         k = 0
         do j=iys,iye
         do i=1,nnx
            wfi(i,j,k) = wfi(i,j,k) - wfi_sum(k)
         enddo
         enddo
      endif
c
      return
      end

      subroutine rhs_uvw(istep)
c
c ---------- get right hand sides of (u,v,w) equations
c            for pencil size (nnx, iys:iye, izs:ize).
c            rhs are (r1,r2,r3)/J, but the field
c            variables used to build rhs are (u,v,w,e,theta).
c
      use pars
      use fields
      use fftwk
      use con_data
      use con_stats
      use moisture, only: buoyancy_temperature
c
      real fntd(nnx,iys:iye,izs:ize)
      real fnt1(nnx,iys:iye), fnt2(nnx,iys:iye), fnt3(nnx,iys:iye)
      real fnt4(nnx,iys:iye), fnt5(nnx,iys:iye)
      real tauij(nnx,iys:iye,6,2), sij(nnx,iys:iye,6)
      real pm_z(1:nnz)
      logical save_lower_stress
c
      if(iskew .eq. 0) then
         upfac = 0.5
      else
         upfac = 1.0
      endif
c
c --------- special first grid point arrays, to avoid repeating
c
      if(izs .eq. 1) then
         k   = 1
         kp1 = k + 1
         km1 = k - 1
         do j=iys,iye
         do i=1,nnx
            fnt4(i,j) = weit(k)*gm(i,j,kp1,1) + weitm(k)*gm(i,j,k,1)
            fnt4(i,j) = 2.0*(weit(k)*vis_m(i,j,kp1) +
     +                       weitm(k)*vis_m(i,j,k))*fnt4(i,j)
            fnt5(i,j) = weit(km1)*gm(i,j,k,1) + weitm(km1)*gm(i,j,km1,1)
         enddo
         enddo
      endif
c
      do k=izs,ize
c
      km1 = k - 1
      kp1 = k + 1
c
c ------------ large-scale pressure-gradient forcing
c
      if(icase .eq. surface_layer_case) then
         u_geo = dpdx_con_z
         v_geo = 0.0
      else
         u_geo = -fcor*vg(k)
         v_geo =  fcor*(ug(k)-ugal)
      endif
c
      do j=iys,iye
      do i=1,nnx
c
c ----------- boussinesq approximation for buoyancy (no hydro static piece)
c
         w_buy = batag*(buoyancy_temperature(t(i,j,1,k),
     +                                      t(i,j,iqv,k)) - t00)
c
c ------------ coriolis, vertical and horizontal components
c
         u_cor     =  fcor*v(i,j,k) - fcor_h*w(i,j,k)
         v_cor     = -fcor*u(i,j,k)
         w_cor     =  fcor_h*u(i,j,k)
c
c ------------ build rhs times 1/J
c
         r1(i,j,k) = (u_cor + u_geo)*gm(i,j,k,1)
         r2(i,j,k) = (v_cor + v_geo)*gm(i,j,k,1)
         r3(i,j,k) = (w_cor + w_buy)*gm(i,j,k,1)
      enddo
      enddo
c
      enddo ! end z-loop
c
c ---------- advection for skew symmetric form
c
      if(iskew .eq. 0) then    ! skew symmetric form no grid speed
c
      do k=izs,ize
      km1 = k - 1
      kp1 = k + 1
      do j=iys,iye
      do i=1,nnx
         uzm     = (u(i,j,k) - u(i,j,km1))*dzu_i(k)
         vzm     = (v(i,j,k) - v(i,j,km1))*dzu_i(k)
         wzm     = (w(i,j,k) - w(i,j,km1))*dzu_i(k)
         uz      = (u(i,j,kp1) - u(i,j,k))*dzu_i(kp1)
         vz      = (v(i,j,kp1) - v(i,j,k))*dzu_i(kp1)
         wz      = (w(i,j,kp1) - w(i,j,k))*dzu_i(kp1)
c
         u_avg_u = u(i,j,k)*weitm(k) + u(i,j,kp1)*weit(k)
         v_avg_u = v(i,j,k)*weitm(k) + v(i,j,kp1)*weit(k)
         w_avg_u = w(i,j,k)*weitm(k) + w(i,j,kp1)*weit(k)
         u_avg_l = u(i,j,k)*weit(km1) + u(i,j,km1)*weitm(km1)
         v_avg_l = v(i,j,k)*weit(km1) + v(i,j,km1)*weitm(km1)
         w_avg_l = w(i,j,k)*weit(km1) + w(i,j,km1)*weitm(km1)
c
         u_adv = 0.5*(uf(i,j,k)*ux(i,j,k) + vf(i,j,k)*uy(i,j,k) +
     +           (wf(i,j,k)*u_avg_u - wf(i,j,km1)*u_avg_l)*dzw_i(k)) +
     +           0.25*(wf(i,j,k)*uz + wf(i,j,km1)*uzm)
         v_adv = 0.5*(uf(i,j,k)*vx(i,j,k) + vf(i,j,k)*vy(i,j,k) +
     +           (wf(i,j,k)*v_avg_u - wf(i,j,km1)*v_avg_l)*dzw_i(k)) +
     +           0.25*(wf(i,j,k)*vz + wf(i,j,km1)*vzm)
         w_adv = 0.5*(uf(i,j,k)*wx(i,j,k) + vf(i,j,k)*wy(i,j,k) +
     +           (wf(i,j,k)*w_avg_u - wf(i,j,km1)*w_avg_l)*dzw_i(k)) +
     +           0.25*(wf(i,j,k)*wz + wf(i,j,km1)*wzm)
c
c ------------ totals
c
         r1(i,j,k) = r1(i,j,k) - u_adv
         r2(i,j,k) = r2(i,j,k) - v_adv
         r3(i,j,k) = r3(i,j,k) - w_adv
      enddo
      enddo
      enddo ! end z-loop
c
      else   ! flux form with grid speed
c
      do k=izs,ize
      km1 = k - 1
      kp1 = k + 1
      do j=iys,iye
      do i=1,nnx
c
         u_avg_u = u(i,j,k)*weitm(k) + u(i,j,kp1)*weit(k)
         v_avg_u = v(i,j,k)*weitm(k) + v(i,j,kp1)*weit(k)
         w_avg_u = w(i,j,k)*weitm(k) + w(i,j,kp1)*weit(k)
         u_avg_l = u(i,j,k)*weit(km1) + u(i,j,km1)*weitm(km1)
         v_avg_l = v(i,j,k)*weit(km1) + v(i,j,km1)*weitm(km1)
         w_avg_l = w(i,j,k)*weit(km1) + w(i,j,km1)*weitm(km1)
c
         wflx_u  = wf(i,j,k)
         wflx_l  = wf(i,j,km1)
c
         u_adv   = (wflx_u*u_avg_u - wflx_l*u_avg_l)*dzw_i(k)
         v_adv   = (wflx_u*v_avg_u - wflx_l*v_avg_l)*dzw_i(k)
         w_adv   = (wflx_u*w_avg_u - wflx_l*w_avg_l)*dzw_i(k)
c
c ------------ totals
c
         r1(i,j,k) = r1(i,j,k) - u_adv
         r2(i,j,k) = r2(i,j,k) - v_adv
         r3(i,j,k) = r3(i,j,k) - w_adv
      enddo
      enddo
      enddo ! end z-loop
c
      endif ! end of skew check
c
c ------------ sponge damping
c
      if(i_sponge == 1) then
         do k=izs,ize
         do iy=iys,iye
         do ix=1,nnx
            r1(ix,iy,k) = r1(ix,iy,k) -
     +              gm(ix,iy,k,1)*sigma_u(k)*(u(ix,iy,k) - u_mn(k))
            r2(ix,iy,k) = r2(ix,iy,k) -
     +              gm(ix,iy,k,1)*sigma_u(k)*(v(ix,iy,k) - v_mn(k))
c
c --------- cell centered w
c
            r3(ix,iy,k) = r3(ix,iy,k) -
     +              gm(ix,iy,k,1)*sigma_u(k)*(w(ix,iy,k) - w_mn(k))
c
c    +              gm(ix,iy,k,1)*sigma_w(k)*(w(ix,iy,k) - w_mn(k))
         enddo
         enddo
         enddo
      endif
c
c ----------- SGS cell center x-contributions + resolved fluxes
c             advective terms can be written in skew symmetric
c             or flux form. treat first point special if at lower boundary,
c             average boundary and upper cell tau flux
c
      do k=izs,ize
         if(k .eq. 1) then
            call strain_u(sij,k)
            do j=iys,iye
            do i=1,nnx
               tauij(i,j,1,2) = 0.5*(fnt4(i,j)*sij(i,j,1) -
     +                               t11bc(i,j)*fnt5(i,j))
               tauij(i,j,2,2) = 0.5*(fnt4(i,j)*sij(i,j,2) -
     +                               t12bc(i,j)*fnt5(i,j))
               tauij(i,j,3,2) = 0.5*(fnt4(i,j)*sij(i,j,3) -
     +                               t13bc(i,j)*fnt5(i,j))
            enddo
            enddo
         else
            call strain_c(sij,k)
            do j=iys,iye
            do i=1,nnx
               tauij(i,j,1,2) = 2.0*vis_m(i,j,k)*sij(i,j,1)*gm(i,j,k,1)
               tauij(i,j,2,2) = 2.0*vis_m(i,j,k)*sij(i,j,2)*gm(i,j,k,1)
               tauij(i,j,3,2) = 2.0*vis_m(i,j,k)*sij(i,j,3)*gm(i,j,k,1)
            enddo
            enddo
         endif
         do j=iys,iye
         do i=1,nnx
            fnt1(i,j) = tauij(i,j,1,2) - upfac*uf(i,j,k)*u(i,j,k)
            fnt2(i,j) = tauij(i,j,2,2) - upfac*uf(i,j,k)*v(i,j,k)
            fnt3(i,j) = tauij(i,j,3,2) - upfac*uf(i,j,k)*w(i,j,k)
         enddo
         enddo
         call xderivp(fnt1(1,iys),trigx(1,1),xk(1),nnx,iys,iye)
         call xderivp(fnt2(1,iys),trigx(1,1),xk(1),nnx,iys,iye)
         call xderivp(fnt3(1,iys),trigx(1,1),xk(1),nnx,iys,iye)
         do j=iys,iye
         do i=1,nnx
            r1(i,j,k) = r1(i,j,k) + fnt1(i,j)
            r2(i,j,k) = r2(i,j,k) + fnt2(i,j)
            r3(i,j,k) = r3(i,j,k) + fnt3(i,j)
         enddo
         enddo
      enddo
c
c ----------- SGS z-contributions
c
      if(izs .eq. 1) then
         if(istep .eq. 1 .and. mhis) then
            uwsb_surface = 0.0
            vwsb_surface = 0.0
         endif
         do j=iys,iye
         do i=1,nnx
            tauij(i,j,1,2) = -t11bc(i,j)
            tauij(i,j,2,2) = -t12bc(i,j)
            tauij(i,j,3,2) = -t13bc(i,j)
            tauij(i,j,4,2) = -t22bc(i,j)
            tauij(i,j,5,2) = -t23bc(i,j)
            tauij(i,j,6,2) = -t33bc(i,j)
         enddo
         enddo
      else
         call strain_u(sij,izs-1)
         do n=1,6
         do j=iys,iye
         do i=1,nnx
            fac   = 2.0*(weit(izs-1)*vis_m(i,j,izs) +
     +              weitm(izs-1)*vis_m(i,j,izs-1))
            tauij(i,j,n,2) = fac*sij(i,j,n)
         enddo
         enddo
         enddo
      endif
      do k=izs,ize
         kp1 = k + 1
         km1 = k - 1
         do n=1,6
         do j=iys,iye
         do i=1,nnx
            tauij(i,j,n,1) = tauij(i,j,n,2)
         enddo
         enddo
         enddo
         call strain_u(sij,k)
         do n=1,6
         do j=iys,iye
         do i=1,nnx
            fac   = 2.0*(weit(k)*vis_m(i,j,kp1) +
     +                   weitm(k)*vis_m(i,j,k))
            tauij(i,j,n,2) = fac*sij(i,j,n)
         enddo
         enddo
         enddo
         uw_sum = 0.0
         vw_sum = 0.0
         ww_sum = 0.0
         save_lower_stress = istep .eq. 1 .and. mhis .and. k .eq. 1
         do j=iys,iye
         do i=1,nnx
            gm_xu     = weit(k)*gm(i,j,kp1,1)*gm(i,j,kp1,2) +
     +                  weitm(k)*gm(i,j,k,1)*gm(i,j,k,2)
            gm_xl     = weit(km1)*gm(i,j,k,1)*gm(i,j,k,2) +
     +                  weitm(km1)*gm(i,j,km1,1)*gm(i,j,km1,2)
            gm_yu     = weit(k)*gm(i,j,kp1,1)*gm(i,j,kp1,3) +
     +                  weitm(k)*gm(i,j,k,1)*gm(i,j,k,3)
            gm_yl     = weit(km1)*gm(i,j,k,1)*gm(i,j,k,3) +
     +                  weitm(km1)*gm(i,j,km1,1)*gm(i,j,km1,3)
            tau_up    = tauij(i,j,1,2)*gm_xu + tauij(i,j,2,2)*gm_yu +
     +                  tauij(i,j,3,2)
            tau_lo    = tauij(i,j,1,1)*gm_xl + tauij(i,j,2,1)*gm_yl +
     +                  tauij(i,j,3,1)
            if(save_lower_stress) uwsb_surface = uwsb_surface - tau_lo
            uw_sum    = uw_sum + tau_up
            r1(i,j,k) = r1(i,j,k) + (tau_up - tau_lo)*dzw_i(k)
            tau_up    = tauij(i,j,2,2)*gm_xu + tauij(i,j,4,2)*gm_yu +
     +                  tauij(i,j,5,2)
            tau_lo    = tauij(i,j,2,1)*gm_xl + tauij(i,j,4,1)*gm_yl +
     +                  tauij(i,j,5,1)
            if(save_lower_stress) vwsb_surface = vwsb_surface - tau_lo
            vw_sum    = vw_sum + tau_up
            r2(i,j,k) = r2(i,j,k) + (tau_up - tau_lo)*dzw_i(k)
            tau_up    = tauij(i,j,3,2)*gm_xu + tauij(i,j,5,2)*gm_yu +
     +                  tauij(i,j,6,2)
            tau_lo    = tauij(i,j,3,1)*gm_xl + tauij(i,j,5,1)*gm_yl +
     +                  tauij(i,j,6,1)
            ww_sum    = ww_sum + tau_up
            r3(i,j,k) = r3(i,j,k) + (tau_up - tau_lo)*dzw_i(k)
         enddo
         enddo
c
c -------- save SGS fluxes for printout
c
      if(save_lower_stress) then
         uwsb_surface = uwsb_surface*fnxy
         vwsb_surface = vwsb_surface*fnxy
      endif
      if(istep .eq. 1) then
         tr_tau(k) = 0.0
         do j=iys,iye
         do i=1,nnx
            ufluc    = (u(i,j,kp1) - uxym(kp1))*weit(k) +
     +                 (u(i,j,k) - uxym(k))*weitm(k)
            vfluc    = (v(i,j,kp1) - vxym(kp1))*weit(k) +
     +                 (v(i,j,k) - vxym(k))*weitm(k)
            tr_tau(k) = tr_tau(k) -
     +                 tauij(i,j,3,2)*ufluc - tauij(i,j,5,2)*vfluc
         enddo
         enddo
         uwsb(k)   = -uw_sum*fnxy
         vwsb(k)   = -vw_sum*fnxy
         wwsb(k)   = -ww_sum*fnxy
         tr_tau(k) = tr_tau(k)*fnxy
      endif
c
c ---------- end z loop
c
      enddo
c
c ---------- SGS fluxes tau_12, tau_22, tau_23 that depend on
c            y-derivatives at cell centers. special treatment
c            of first point at lower boundary. assumes strain
c            at k = 1 is at upper face, see strain_12,_22,_23
c
      do k=izs,ize
         call strain_12(sij(1,iys,1),k)
         if(k .eq. 1) then
            do j=iys,iye
            do i=1,nnx
               tau_c       = 0.5*(fnt4(i,j)*sij(i,j,1) -
     +                            t12bc(i,j)*fnt5(i,j))
               fntd(i,j,k) = tau_c  - upfac*vf(i,j,k)*u(i,j,k)
            enddo
            enddo
         else
            do j=iys,iye
            do i=1,nnx
               tau_c       = 2.0*gm(i,j,k,1)*vis_m(i,j,k)*sij(i,j,1)
               fntd(i,j,k) = tau_c - upfac*vf(i,j,k)*u(i,j,k)
            enddo
            enddo
         endif
      enddo
      call yd_mpi(fntd(1,iys,izs),trigx(1,2),yk(1),
     +           nnx,nny,ixs,ixe,ix_s,ix_e,
     +           iys,iye,iy_s,iy_e,izs,ize,myid,ncpu_s,numprocs)
      do k=izs,ize
         do j=iys,iye
         do i=1,nnx
            r1(i,j,k)   = r1(i,j,k) + fntd(i,j,k)
         enddo
         enddo
      enddo
c
      do k=izs,ize
         call strain_22(sij(1,iys,1),k)
         if(k .eq. 1) then
            do j=iys,iye
            do i=1,nnx
               tau_c       = 0.5*(fnt4(i,j)*sij(i,j,1) -
     +                            t22bc(i,j)*fnt5(i,j))
               fntd(i,j,k) = tau_c  - upfac*vf(i,j,k)*v(i,j,k)
            enddo
            enddo
         else
            do j=iys,iye
            do i=1,nnx
               tau_c       = 2.0*gm(i,j,k,1)*vis_m(i,j,k)*sij(i,j,1)
               fntd(i,j,k) = tau_c - upfac*vf(i,j,k)*v(i,j,k)
            enddo
            enddo
         endif
      enddo
      call yd_mpi(fntd(1,iys,izs),trigx(1,2),yk(1),
     +           nnx,nny,ixs,ixe,ix_s,ix_e,
     +           iys,iye,iy_s,iy_e,izs,ize,myid,ncpu_s,numprocs)
      do k=izs,ize
         do j=iys,iye
         do i=1,nnx
            r2(i,j,k)   = r2(i,j,k) + fntd(i,j,k)
         enddo
         enddo
      enddo
c
      do k=izs,ize
         call strain_23(sij(1,iys,1),k)
         if(k .eq. 1) then
            do j=iys,iye
            do i=1,nnx
               tau_c       = 0.5*(fnt4(i,j)*sij(i,j,1) -
     +                            t23bc(i,j)*fnt5(i,j))
               fntd(i,j,k) = tau_c - upfac*vf(i,j,k)*w(i,j,k)
            enddo
            enddo
         else
            do j=iys,iye
            do i=1,nnx
               tau_c       = 2.0*gm(i,j,k,1)*vis_m(i,j,k)*sij(i,j,1)
               fntd(i,j,k) = tau_c - upfac*vf(i,j,k)*w(i,j,k)
            enddo
            enddo
         endif
      enddo
      call yd_mpi(fntd(1,iys,izs),trigx(1,2),yk(1),
     +           nnx,nny,ixs,ixe,ix_s,ix_e,
     +           iys,iye,iy_s,iy_e,izs,ize,myid,ncpu_s,numprocs)
      do k=izs,ize
         do j=iys,iye
         do i=1,nnx
            r3(i,j,k) = r3(i,j,k) + fntd(i,j,k)
         enddo
         enddo
      enddo
c
c --------- get average of r3 as estimate of mean pressure gradient
c           from turbulence and add it to right hand sides of all equations
c
      do k=1,nnz
         pm_z(k) = 0.0
      enddo
      do k=izs,ize
         do j=iys,iye
         do i=1,nnx
            pm_z(k) = pm_z(k) + r3(i,j,k)
         enddo
         enddo
         pm_z(k) = pm_z(k)*fnxy
      enddo
      call mpi_sum_z(pm_z,i_root,myid,nnz,1)
c
      do k=izs,ize
         do j=iys,iye
         do i=1,nnx
            r3(i,j,k) = r3(i,j,k) - pm_z(k)
         enddo
         enddo
      enddo
c
c ------- integrate p-gradient to get values at wf points
c
      pm(0) = p_surf
      do k=1,nnz
         pm(k) = pm(k-1) + pm_z(k)*dzw(k)
      enddo
c
      if(no_pgrad == 1) then
c
c --------- add mean p-gradients to right hand sides
c           of u and v equations using non-conservative form
c           to avoid specifying the surface pressure
c
      do k=izs,ize
         do j=iys,iye
         do i=1,nnx
            r1(i,j,k) = r1(i,j,k) - pm_z(k)*gm(i,j,k,1)*gm(i,j,k,2)
            r2(i,j,k) = r2(i,j,k) - pm_z(k)*gm(i,j,k,1)*gm(i,j,k,3)
         enddo
         enddo
      enddo
c
      endif ! check for no mean dpdx in (u,v)
c
c --------- leave with (r1,r2,r3)/J
c
      return
      end

      subroutine strain_u(sij_u,k)
c
c ---------- get strain matrix at the upper face at the k-level
c
c        strain definitions
c
c        ux   = uxi  + uzet*gm_x
c        uy   = ueta + uzet*gm_y
c        uz   = uzet*gm_z
c        vx   = vxi  + vzet*gm_x
c        vy   = veta + vzet*gm_y
c        vz   = vzet*gm_z
c        wx   = wxi  + wzet*gm_x
c        wy   = weta + wzet*gm_y
c        wz   = wzet*gm_z
c
      use pars
      use fields
      use fftwk
      use con_data
      use con_stats
      real sij_u(nnx,iys:iye,6)
c
      km1  = k - 1
      kp1  = k + 1
      w1   = weit(k)
      w1m  = weitm(k)
      w2   = weit(km1)
      w2m  = weitm(km1)
c
c -------- at upper face
c
      do j=iys,iye
      do i=1,nnx
         uzet  = (u(i,j,kp1) - u(i,j,k))*dzu_i(kp1)
         vzet  = (v(i,j,kp1) - v(i,j,k))*dzu_i(kp1)
         wzet  = (w(i,j,kp1) - w(i,j,k))*dzu_i(kp1)
         uxi   = w1*ux(i,j,kp1) + w1m*ux(i,j,k)
         vxi   = w1*vx(i,j,kp1) + w1m*vx(i,j,k)
         wxi   = w1*wx(i,j,kp1) + w1m*wx(i,j,k)
         ueta  = w1*uy(i,j,kp1) + w1m*uy(i,j,k)
         veta  = w1*vy(i,j,kp1) + w1m*vy(i,j,k)
         weta  = w1*wy(i,j,kp1) + w1m*wy(i,j,k)
         gm_x  = w1*gm(i,j,kp1,2) + w1m*gm(i,j,k,2)
         gm_y  = w1*gm(i,j,kp1,3) + w1m*gm(i,j,k,3)
         gm_z  = w1*gm(i,j,kp1,4) +  w1m*gm(i,j,k,4)
         sij_u(i,j,1) = uxi  + uzet*gm_x
         sij_u(i,j,2) = 0.5*(ueta + uzet*gm_y + vxi  + vzet*gm_x)
         sij_u(i,j,3) = 0.5*(uzet*gm_z + wxi  + wzet*gm_x)
         sij_u(i,j,4) = veta + vzet*gm_y
         sij_u(i,j,5) = 0.5*(vzet*gm_z + weta + wzet*gm_y)
         sij_u(i,j,6) = wzet*gm_z
      enddo
      enddo
c
      return
      end

      subroutine strain_c(sij_c,k)
c
c ---------- get strain matrix at the cell center
c            special if at first level off the wall
c
c        strain definitions
c
c        ux   = uxi  + uzet*gm_x
c        uy   = ueta + uzet*gm_y
c        uz   = uzet*gm_z
c        vx   = vxi  + vzet*gm_x
c        vy   = veta + vzet*gm_y
c        vz   = vzet*gm_z
c        wx   = wxi  + wzet*gm_x
c        wy   = weta + wzet*gm_y
c        wz   = wzet*gm_z
c
      use pars
      use fields
      use fftwk
      use con_data
      use con_stats
      real sij_c(nnx,iys:iye,6)
c
      km1  = k - 1
      kp1  = k + 1
      w1   = weit(k)
      w1m  = weitm(k)
      w2   = weit(km1)
      w2m  = weitm(km1)
c
      if(k == 1) then
c
c ------- vertical gradients at upper face
Cnew      now computed at cell centers using surface bcs
c
      do j=iys,iye
      do i=1,nnx
         uzet  = (u(i,j,kp1) - u(i,j,k))*dzu_i(kp1)
         vzet  = (v(i,j,kp1) - v(i,j,k))*dzu_i(kp1)
         wzet  = (w(i,j,kp1) - w(i,j,k))*dzu_i(kp1)
         gm_x  = gm(i,j,k,2)
         gm_y  = gm(i,j,k,3)
         gm_z  = gm(i,j,k,4)
         sij_c(i,j,1) = ux(i,j,k)  + uzet*gm_x
         sij_c(i,j,2) = 0.5*(uy(i,j,k) + uzet*gm_y +
     +                       vx(i,j,k)  + vzet*gm_x)
         sij_c(i,j,3) = 0.5*(uzet*gm_z + wx(i,j,k)  + wzet*gm_x)
         sij_c(i,j,4) = vy(i,j,k) + vzet*gm_y
         sij_c(i,j,5) = 0.5*(vzet*gm_z + wy(i,j,k) + wzet*gm_y)
         sij_c(i,j,6) = wzet*gm_z
      enddo
      enddo

      else
c
c -------- at cell center
c
      do j=iys,iye
      do i=1,nnx
         uup   = w1*u(i,j,kp1) + w1m*u(i,j,k)
         ulo   = w2*u(i,j,k) + w2m*u(i,j,km1)
         uzet  = (uup - ulo)*dzw_i(k)
         vup   = w1*v(i,j,kp1) + w1m*v(i,j,k)
         vlo   = w2*v(i,j,k) + w2m*v(i,j,km1)
         vzet  = (vup - vlo)*dzw_i(k)
         wup   = w1*w(i,j,kp1) + w1m*w(i,j,k)
         wlo   = w2*w(i,j,k) + w2m*w(i,j,km1)
         wzet  = (wup - wlo)*dzw_i(k)
         gm_x  = gm(i,j,k,2)
         gm_y  = gm(i,j,k,3)
         gm_z  = gm(i,j,k,4)
         sij_c(i,j,1) = ux(i,j,k)  + uzet*gm_x
         sij_c(i,j,2) = 0.5*(uy(i,j,k) + uzet*gm_y +
     +                       vx(i,j,k)  + vzet*gm_x)
         sij_c(i,j,3) = 0.5*(uzet*gm_z + wx(i,j,k)  + wzet*gm_x)
         sij_c(i,j,4) = vy(i,j,k) + vzet*gm_y
         sij_c(i,j,5) = 0.5*(vzet*gm_z + wy(i,j,k) + wzet*gm_y)
         sij_c(i,j,6) = wzet*gm_z
      enddo
      enddo
c
      endif
c
      return
      end

      subroutine strain_12(sij_y,k)
c
c ---------- get strain s12
c            for special evaluation of eta derivatives
c            using matrix transpose
c
c        strain definitions
c
c        ux   = uxi  + uzet*gm_x
c        uy   = ueta + uzet*gm_y
c        uz   = uzet*gm_z
c        vx   = vxi  + vzet*gm_x
c        vy   = veta + vzet*gm_y
c        vz   = vzet*gm_z
c        wx   = wxi  + wzet*gm_x
c        wy   = weta + wzet*gm_y
c        wz   = wzet*gm_z
c
      use pars
      use fields
      use fftwk
      use con_data
      use con_stats
      real sij_y(nnx,iys:iye)
c
      km1  = k - 1
      kp1  = k + 1
      w1   = weit(k)
      w1m  = weitm(k)
      w2   = weit(km1)
      w2m  = weitm(km1)
c
      if(k == 1) then
c
c ------ at upper face
c
      do j=iys,iye
      do i=1,nnx
         uzet       = (u(i,j,kp1) - u(i,j,k))*dzu_i(kp1)
         vzet       = (v(i,j,kp1) - v(i,j,k))*dzu_i(kp1)
         vxi        = w1*vx(i,j,kp1) + w1m*vx(i,j,k)
         ueta       = w1*uy(i,j,kp1) + w1m*uy(i,j,k)
         gm_x       = w1*gm(i,j,kp1,2) + w1m*gm(i,j,k,2)
         gm_y       = w1*gm(i,j,kp1,3) + w1m*gm(i,j,k,3)
         sij_y(i,j) = 0.5*(ueta + uzet*gm_y + vxi  + vzet*gm_x)
      enddo
      enddo
c
      else
c
c -------- at cell center
c
      do j=iys,iye
      do i=1,nnx
         uup   = w1*u(i,j,kp1) + w1m*u(i,j,k)
         ulo   = w2*u(i,j,k) + w2m*u(i,j,km1)
         uzet  = (uup - ulo)*dzw_i(k)
         vup   = w1*v(i,j,kp1) + w1m*v(i,j,k)
         vlo   = w2*v(i,j,k) + w2m*v(i,j,km1)
         vzet  = (vup - vlo)*dzw_i(k)
         sij_y(i,j) = 0.5*(uy(i,j,k) + uzet*gm(i,j,k,3) +
     +                     vx(i,j,k) + vzet*gm(i,j,k,2))
      enddo
      enddo
c
      endif
c
      return
      end

      subroutine strain_22(sij_y,k)
c
c ---------- get strain s22 at cell center
c            for special evaluation of eta derivatives
c            using matrix transpose
c
c        strain definitions
c
c        ux   = uxi  + uzet*gm_x
c        uy   = ueta + uzet*gm_y
c        uz   = uzet*gm_z
c        vx   = vxi  + vzet*gm_x
c        vy   = veta + vzet*gm_y
c        vz   = vzet*gm_z
c        wx   = wxi  + wzet*gm_x
c        wy   = weta + wzet*gm_y
c        wz   = wzet*gm_z
c
      use pars
      use fields
      use fftwk
      use con_data
      use con_stats
      real sij_y(nnx,iys:iye)
c
      km1  = k - 1
      kp1  = k + 1
      w1   = weit(k)
      w1m  = weitm(k)
      w2   = weit(km1)
      w2m  = weitm(km1)
c
      if(k == 1) then
c
c -------at upper face
c
      do j=iys,iye
      do i=1,nnx
         vzet       = (v(i,j,kp1) - v(i,j,k))*dzu_i(kp1)
         veta       = w1*vy(i,j,kp1) + w1m*vy(i,j,k)
         gm_y       = w1*gm(i,j,kp1,3) + w1m*gm(i,j,k,3)
         sij_y(i,j) = veta + vzet*gm_y
      enddo
      enddo
      else
c
c -------- at cell center
c
      do j=iys,iye
      do i=1,nnx
         vup   = w1*v(i,j,kp1) + w1m*v(i,j,k)
         vlo   = w2*v(i,j,k) + w2m*v(i,j,km1)
         vzet  = (vup - vlo)*dzw_i(k)
         sij_y(i,j) = vy(i,j,k) + vzet*gm(i,j,k,3)
      enddo
      enddo
c
      endif
c
      return
      end

      subroutine strain_23(sij_y,k)
c
c ---------- get strain s23 at cell center
c            for special evaluation of eta derivatives
c            using matrix transpose
c
c        strain definitions
c
c        ux   = uxi  + uzet*gm_x
c        uy   = ueta + uzet*gm_y
c        uz   = uzet*gm_z
c        vx   = vxi  + vzet*gm_x
c        vy   = veta + vzet*gm_y
c        vz   = vzet*gm_z
c        wx   = wxi  + wzet*gm_x
c        wy   = weta + wzet*gm_y
c        wz   = wzet*gm_z
c
      use pars
      use fields
      use fftwk
      use con_data
      use con_stats
      real sij_y(nnx,iys:iye)
c
      km1  = k - 1
      kp1  = k + 1
      w1   = weit(k)
      w1m  = weitm(k)
      w2   = weit(km1)
      w2m  = weitm(km1)
c
      if(k == 1) then
c
c -------- at upper face
c
      do j=iys,iye
      do i=1,nnx
         vzet       = (v(i,j,kp1) - v(i,j,k))*dzu_i(kp1)
         wzet       = (w(i,j,kp1) - w(i,j,k))*dzu_i(kp1)
         weta       = w1*wy(i,j,kp1) + w1m*wy(i,j,k)
         gm_y       = w1*gm(i,j,kp1,3) + w1m*gm(i,j,k,3)
         gm_z       = w1*gm(i,j,kp1,4) +  w1m*gm(i,j,k,4)
         sij_y(i,j) = 0.5*(vzet*gm_z + weta + wzet*gm_y)
      enddo
      enddo
      else
c
c -------- at cell center
c
      do j=iys,iye
      do i=1,nnx
         vup   = w1*v(i,j,kp1) + w1m*v(i,j,k)
         vlo   = w2*v(i,j,k) + w2m*v(i,j,km1)
         vzet  = (vup - vlo)*dzw_i(k)
         wup   = w1*w(i,j,kp1) + w1m*w(i,j,k)
         wlo   = w2*w(i,j,k) + w2m*w(i,j,km1)
         wzet  = (wup - wlo)*dzw_i(k)
         sij_y(i,j) = 0.5*(vzet*gm(i,j,k,4) +
     +                     wy(i,j,k) + wzet*gm(i,j,k,3))
      enddo
      enddo
c
      endif
c
      return
      end

      subroutine rhs_scl(istep,iscl)
c
c ------ get right hand side of scalar equation (iscl)
c        monotone scalar fluxes only in z
c        for pencil size (nnx, iys:iye, izs:ize)
c        care is taken so that if monotone is on then
c        conservative horizontal flux form is used!
c        uses flux conservation form for advection always
c
      use pars
      use fields
      use fftwk
      use con_data
      use con_stats
      use moisture, only: virtual_temperature_increment
c
      real fnt1(nnx,iys:iye), fntd(nnx,iys:iye,izs:ize)
      real tx(nnx,iys:iye,izs-1:ize+1), ty(nnx,iys:iye,izs-1:ize+1)
      real flux_u(nnx,iys:iye), flux_l(nnx,iys:iye)
      real tflx(nnx,iys:iye,3,2), scl_g(nnx,iys:iye,3)
      logical :: save_sgs_buoyancy
c
c --------- set sign for ocean simulations that use monotone
c
      sgn = 1.0
      if(iocean .eq. 1) sgn = -1.0
      if(iupwnd .eq. 1) then
         upfac = 1.0
      else
         upfac = 0.5
      endif
c
c --------- get x & y derivatives for [izs-1:ize+1]
c
      do k=izs-1,ize+1
         do j=iys,iye
         do i=1,nnx
            tx(i,j,k) = t(i,j,iscl,k)
            ty(i,j,k) = t(i,j,iscl,k)
         enddo
         enddo
         call xderivp(tx(1,iys,k),trigx(1,1),xk(1),nnx,iys,iye)
      enddo
      call yd_mpi(ty(1,iys,izs-1),trigx(1,2),yk(1),
     +           nnx,nny,ixs,ixe,ix_s,ix_e,
     +           iys,iye,iy_s,iy_e,izs-1,ize+1,myid,ncpu_s,numprocs)
c
c -------- SGS term tflx(.,.,1) + resolved flux at cell center
c          special treatment of first grid point off the wall,
c          average upper cell and boundary value to get cell
c          center value.
c
      do k=izs,ize
         kp1 = k + 1
         km1 = k - 1
         if(k .eq. 1) then
            call grads_u(scl_g,k,tx,ty,iscl)
            do j=iys,iye
            do i=1,nnx
               gm_u  = weit(k)*gm(i,j,kp1,1) + weitm(k)*gm(i,j,k,1)
               gm_l  = weit(km1)*gm(i,j,k,1) + weitm(km1)*gm(i,j,km1,1)
               fac   = weit(k)*vis_s(i,j,kp1) + weitm(k)*vis_s(i,j,k)
               tflx(i,j,1,1) = 0.5*(fac*scl_g(i,j,1)*gm_u -
     +                               t1tbc(i,j,iscl)*gm_l)
               tflx(i,j,2,1) = 0.5*(fac*scl_g(i,j,2)*gm_u -
     +                               t2tbc(i,j,iscl)*gm_l)
               fnt1(i,j)     = tflx(i,j,1,1) -
     +               upfac*uf(i,j,k)*t(i,j,iscl,k)
               fntd(i,j,k)   = tflx(i,j,2,1) -
     +               upfac*vf(i,j,k)*t(i,j,iscl,k)
            enddo
            enddo
c
         else
            call grads_c(scl_g,k,tx,ty,iscl)
            do j=iys,iye
            do i=1,nnx
               tflx(i,j,1,1) = vis_s(i,j,k)*scl_g(i,j,1)*gm(i,j,k,1)
               tflx(i,j,2,1) = vis_s(i,j,k)*scl_g(i,j,2)*gm(i,j,k,1)
               fnt1(i,j)     = tflx(i,j,1,1) -
     +               upfac*uf(i,j,k)*t(i,j,iscl,k)
               fntd(i,j,k)   = tflx(i,j,2,1) -
     +               upfac*vf(i,j,k)*t(i,j,iscl,k)
            enddo
            enddo
         endif
         call xderivp(fnt1(1,iys),trigx(1,1),xk(1),nnx,iys,iye)
         do j=iys,iye
         do i=1,nnx
            r4(i,j,iscl,k) = fnt1(i,j)
         enddo
         enddo
c
c -------- save SGS fluxes for printout
c
         if(istep .eq. 1) then
            utsb(k,iscl) = 0.0
            vtsb(k,iscl) = 0.0
            do j=iys,iye
            do i=1,nnx
               utsb(k,iscl) = utsb(k,iscl) - tflx(i,j,1,1)
               vtsb(k,iscl) = vtsb(k,iscl) - tflx(i,j,2,1)
            enddo
            enddo
            utsb(k,iscl) = utsb(k,iscl)*fnxy
            vtsb(k,iscl) = vtsb(k,iscl)*fnxy
         endif
      enddo
c
c ---------- SGS fluxes tflx(.,.,2) that depend on
c            y-derivative at cell centers
c
      call yd_mpi(fntd(1,iys,izs),trigx(1,2),yk(1),
     +           nnx,nny,ixs,ixe,ix_s,ix_e,
     +           iys,iye,iy_s,iy_e,izs,ize,myid,ncpu_s,numprocs)
      do k=izs,ize
         do j=iys,iye
         do i=1,nnx
            r4(i,j,iscl,k) = r4(i,j,iscl,k) + fntd(i,j,k)
         enddo
         enddo
      enddo
c
c ------- resolved advection for skew symmetric form
c         for no monotone
c
      if(iupwnd .ne. 1) then
c
      do k=izs,ize
         do j=iys,iye
         do i=1,nnx
            r4(i,j,iscl,k) = r4(i,j,iscl,k) -
     +            upfac*(uf(i,j,k)*tx(i,j,k) + vf(i,j,k)*ty(i,j,k))
         enddo
         enddo
      enddo
      endif ! end of iupwnd check for horizontal advection
c
c ----------- SGS z-contributions
c
      if(izs .eq. 1) then
         do j=iys,iye
         do i=1,nnx
            tflx(i,j,1,2) = -t1tbc(i,j,iscl)
            tflx(i,j,2,2) = -t2tbc(i,j,iscl)
            tflx(i,j,3,2) = -t3tbc(i,j,iscl)
         enddo
         enddo
      else
         call grads_u(scl_g,izs-1,tx,ty,iscl)
         do n=1,3
         do j=iys,iye
         do i=1,nnx
            fac   = weit(izs-1)*vis_s(i,j,izs) +
     +              weitm(izs-1)*vis_s(i,j,izs-1)
            tflx(i,j,n,2) = fac*scl_g(i,j,n)
         enddo
         enddo
         enddo
      endif
      do k=izs,ize
         kp1 = k + 1
         km1 = k - 1
         save_sgs_buoyancy = istep .eq. 1 .and. iscl .eq. 1
         if(save_sgs_buoyancy) buyz(k) = 0.0
         do n=1,3
         do j=iys,iye
         do i=1,nnx
            tflx(i,j,n,1) = tflx(i,j,n,2)
         enddo
         enddo
         enddo
         call grads_u(scl_g,k,tx,ty,iscl)
         do n=1,3
         do j=iys,iye
         do i=1,nnx
            fac   = weit(k)*vis_s(i,j,kp1) + weitm(k)*vis_s(i,j,k)
            tflx(i,j,n,2) = fac*scl_g(i,j,n)
         enddo
         enddo
         enddo
         do j=iys,iye
         do i=1,nnx
            gm_xu      = weit(k)*gm(i,j,kp1,1)*gm(i,j,kp1,2) +
     +                   weitm(k)*gm(i,j,k,1)*gm(i,j,k,2)
            gm_xl      = weit(km1)*gm(i,j,k,1)*gm(i,j,k,2) +
     +                   weitm(km1)*gm(i,j,km1,1)*gm(i,j,km1,2)
            gm_yu      = weit(k)*gm(i,j,kp1,1)*gm(i,j,kp1,3) +
     +                   weitm(k)*gm(i,j,k,1)*gm(i,j,k,3)
            gm_yl      = weit(km1)*gm(i,j,k,1)*gm(i,j,k,3) +
     +                   weitm(km1)*gm(i,j,km1,1)*gm(i,j,km1,3)
            tflx_up    = tflx(i,j,1,2)*gm_xu + tflx(i,j,2,2)*gm_yu +
     +                   tflx(i,j,3,2)
            tflx_lo    = tflx(i,j,1,1)*gm_xl + tflx(i,j,2,1)*gm_yl +
     +                   tflx(i,j,3,1)
            r4(i,j,iscl,k) = r4(i,j,iscl,k) +
     +                       (tflx_up - tflx_lo)*dzw_i(k)
         enddo
         enddo
c
c Add the SGS flux of the virtual-temperature increment at this face.
         if(save_sgs_buoyancy .and. ibuoy_moist .eq. 1 .and.
     +      ibuoy .ne. 0) then
            do j=iys,iye
            do i=1,nnx
               qtheta_up = virtual_temperature_increment(
     +                                  t(i,j,1,kp1),t(i,j,iqv,kp1))
               qtheta_lo = virtual_temperature_increment(
     +                                  t(i,j,1,k),t(i,j,iqv,k))
               gm_z = weit(k)*gm(i,j,kp1,4) + weitm(k)*gm(i,j,k,4)
               fac = weit(k)*vis_s(i,j,kp1) + weitm(k)*vis_s(i,j,k)
               buyz(k) = buyz(k) -
     +                   fac*(qtheta_up-qtheta_lo)*dzu_i(kp1)*gm_z
            enddo
            enddo
            buyz(k) = batag*buyz(k)*fnxy
         endif
c
c -------- save SGS fluxes for printout, gather sums on exit
c
         if(istep .eq. 1) then
            if(mhis .and. k .eq. 1)
     +         wtsb_surface(iscl) = -sum(tflx(:,:,3,1))*fnxy
            wtsb(k,iscl) = 0.0
            do j=iys,iye
            do i=1,nnx
               wtsb(k,iscl) = wtsb(k,iscl) - tflx(i,j,3,2)
            enddo
            enddo
            wtsb(k,iscl) = wtsb(k,iscl)*fnxy
         endif
c
c ---------- end z loop
c
      enddo
c
c ---------- resolved vertical advection
c
      if(iupwnd .ne. 1) then
c
c --------- skew symmetric advective form for
c           vertical flux = 0.5(wf*dt/dz + d/dz(wf*t))
c           no grid speed
c
      do k=izs,ize
         km1 = k - 1
         kp1 = k + 1
         do j=iys,iye
         do i=1,nnx
            tzm     = (t(i,j,iscl,k) - t(i,j,iscl,km1))*dzu_i(k)
            tz      = (t(i,j,iscl,kp1) - t(i,j,iscl,k))*dzu_i(kp1)
            theta_u = weitm(k)*t(i,j,iscl,k) +
     +                weit(k)*t(i,j,iscl,kp1)
            theta_l = weit(km1)*t(i,j,iscl,k) +
     +                weitm(km1)*t(i,j,iscl,km1)
            t_adv   = 0.5*(wf(i,j,k)*theta_u -
     +                wf(i,j,km1)*theta_l)*dzw_i(k) +
     +                0.25*(wf(i,j,k)*tz +
     +                      wf(i,j,km1)*tzm)
            r4(i,j,iscl,k) = r4(i,j,iscl,k) - t_adv
         enddo
         enddo
      enddo
c
      else
c
c ----------- z-direction special with monotone
c
      do k=izs,ize
         km2 = k - 2
         km1 = k - 1
         kp1 = k + 1
         kp2 = k + 2
         if(k .eq. 1) then
              do j=iys,iye
              do i=1,nnx
                 wflx_l      = wf(i,j,km1)
                 wflx_u      = wf(i,j,k)
                 flux_l(i,j) = sgn*0.5*wflx_l*
     +                        (t(i,j,iscl,k)+t(i,j,iscl,km1))
                 flux_u(i,j) =
     +           amax1(sgn*wflx_u,0.)*(t(i,j,iscl,k) +
     +           rlim(t(i,j,iscl,kp1),t(i,j,iscl,k),
     +                t(i,j,iscl,km1))) +
     +           amin1(sgn*wflx_u,0.)*(t(i,j,iscl,kp1) +
     +           rlim(t(i,j,iscl,k),t(i,j,iscl,kp1),
     +                t(i,j,iscl,kp2)))
              enddo
              enddo
c             j = iys
c             write(nprt,2105) (i, flux_l(i,j), flux_u(i,j),
c    +                          flux_u(i,j) - flux_l(i,j),
c    +                         t(i,j,iscl,k), t(i,j,iscl,km1), i=1,10)
c2105         format('2105: i ',5x,' flux_l ',5x, ' flux_u ',5x,
c    +               'diff ',5x,' T ',5x,' T km1'/,(i5,5e20.10))
         else if(k .eq. nnz) then
              do j=iys,iye
              do i=1,nnx
                 wflx_l      = wf(i,j,km1)
                 wflx_u      = wf(i,j,k)
                 flux_u(i,j) = sgn*0.5*wflx_u*
     +                        (t(i,j,iscl,kp1)+t(i,j,iscl,k))
                 flux_l(i,j) =
     +           amax1(sgn*wflx_l,0.)*(t(i,j,iscl,km1) +
     +           rlim(t(i,j,iscl,k),t(i,j,iscl,km1),
     +                t(i,j,iscl,km2))) +
     +           amin1(sgn*wflx_l,0.)*(t(i,j,iscl,k) +
     +           rlim(t(i,j,iscl,km1),t(i,j,iscl,k),
     +                t(i,j,iscl,kp1)))
              enddo
              enddo
         else
              do j=iys,iye
              do i=1,nnx
                 wflx_l      = wf(i,j,km1)
                 wflx_u      = wf(i,j,k)
                 flux_u(i,j) =
     +           amax1(sgn*wflx_u,0.)*(t(i,j,iscl,k) +
     +           rlim(t(i,j,iscl,kp1),t(i,j,iscl,k),
     +                t(i,j,iscl,km1))) +
     +           amin1(sgn*wflx_u,0.)*(t(i,j,iscl,kp1) +
     +           rlim(t(i,j,iscl,k),t(i,j,iscl,kp1),
     +                t(i,j,iscl,kp2)))
                 flux_l(i,j) =
     +           amax1(sgn*wflx_l,0.)*(t(i,j,iscl,km1) +
     +           rlim(t(i,j,iscl,k),t(i,j,iscl,km1),
     +                t(i,j,iscl,km2))) +
     +           amin1(sgn*wflx_l,0.)*(t(i,j,iscl,k) +
     +           rlim(t(i,j,iscl,km1),t(i,j,iscl,k),
     +                t(i,j,iscl,kp1)))
              enddo
              enddo
         endif
c
c ---------- sum vertical monotone flux
c
         do j=iys,iye
         do i=1,nnx
            r4(i,j,iscl,k) = r4(i,j,iscl,k)
     +          - sgn*(flux_u(i,j) - flux_l(i,j))*dzw_i(k)
         enddo
         enddo
c
c ---------- end z loop
c
      enddo
c
c -------- end monotone if block
c
      endif
c
c -------------- sponge damping
c
      if(i_sponge == 1) then
         do k=izs,ize
            do iy=iys,iye
            do ix=1,nnx
               r4(ix,iy,iscl,k) = r4(ix,iy,iscl,k) -
     +            gm(ix,iy,k,1)*sigma_u(k)*
     +            (t(ix,iy,iscl,k) - t_mn(k,iscl))
            enddo
            enddo
         enddo
      endif
c
      return
      end

      subroutine grads_u(scl_u,k,tx,ty,iscl)
c
c ---------- get scalar gradient at upper face at the k-level
c
c        gradient definitions
c
c        tx   = txi  + tzet*gm_x
c        ty   = teta + tzet*gm_y
c        tz   = tzet*gm_z
c
      use pars
      use fields
      use fftwk
      use con_data
      use con_stats
      real scl_u(nnx,iys:iye,3)
      real tx(nnx,iys:iye,izs-1:ize+1), ty(nnx,iys:iye,izs-1:ize+1)
c
      km1  = k - 1
      kp1  = k + 1
      w1   = weit(k)
      w1m  = weitm(k)
      w2   = weit(km1)
      w2m  = weitm(km1)
c
c -------- at upper face
c
      do j=iys,iye
      do i=1,nnx
         tzet  = (t(i,j,iscl,kp1) - t(i,j,iscl,k))*dzu_i(kp1)
         txi   = w1*tx(i,j,kp1) + w1m*tx(i,j,k)
         teta  = w1*ty(i,j,kp1) + w1m*ty(i,j,k)
         gm_x  = w1*gm(i,j,kp1,2) + w1m*gm(i,j,k,2)
         gm_y  = w1*gm(i,j,kp1,3) + w1m*gm(i,j,k,3)
         gm_z  = w1*gm(i,j,kp1,4) +  w1m*gm(i,j,k,4)
         scl_u(i,j,1) = txi  + tzet*gm_x
         scl_u(i,j,2) = teta + tzet*gm_y
         scl_u(i,j,3) = tzet*gm_z
      enddo
      enddo
c
      return
      end

      subroutine grads_c(scl_c,k,tx,ty,iscl)
c
c ---------- get scalar gradient at the cell center
c
c        gradient definitions
c
c        tx   = txi  + tzet*gm_x
c        ty   = teta + tzet*gm_y
c        tz   = tzet*gm_z
c
      use pars
      use fields
      use fftwk
      use con_data
      use con_stats
      real scl_c(nnx,iys:iye,3)
      real tx(nnx,iys:iye,izs-1:ize+1), ty(nnx,iys:iye,izs-1:ize+1)
c
      km1  = k - 1
      kp1  = k + 1
      w1   = weit(k)
      w1m  = weitm(k)
      w2   = weit(km1)
      w2m  = weitm(km1)
c
      if(k == 1) then
c
      do j=iys,iye
      do i=1,nnx
         tzet  = (t(i,j,iscl,kp1) - t(i,j,iscl,k))*dzu_i(kp1)
         scl_c(i,j,1) = tx(i,j,k) + tzet*gm(i,j,k,2)
         scl_c(i,j,2) = ty(i,j,k) + tzet*gm(i,j,k,3)
         scl_c(i,j,3) = tzet*gm(i,j,k,4)
      enddo
      enddo
      else
c
c -------- at cell center
c
      do j=iys,iye
      do i=1,nnx
         tup   = w1*t(i,j,iscl,kp1) + w1m*t(i,j,iscl,k)
         tlo   = w2*t(i,j,iscl,k) + w2m*t(i,j,iscl,km1)
         tzet  = (tup - tlo)*dzw_i(k)
         scl_c(i,j,1) = tx(i,j,k) + tzet*gm(i,j,k,2)
         scl_c(i,j,2) = ty(i,j,k) + tzet*gm(i,j,k,3)
         scl_c(i,j,3) = tzet*gm(i,j,k,4)
      enddo
      enddo
c
      endif
c
      return
      end

      subroutine tke_vis(istep)
c
c ------ get viscosity using deardorff tke model with
c        stability correction. fixes for surface layer.
c        get rhs of e-equation/J. field variables are
c        (u,v,w,e,theta) all at cell center. get viscosity
c        at cell center also.
c        "length scale" based on the volume in physical space
c
c        volume = gm(.,.,.,1)*d_zeta*d_eta*d_xi
c        (fletcher, vol2 1988, p. 51)
c
      use pars
      use fields
      use fftwk
      use con_data
      use con_stats
      use moisture, only: buoyancy_temperature
c
      real ex(nnx,iys:iye,izs-1:ize+1), ey(nnx,iys:iye,izs-1:ize+1)
      real fnt1(nnx,iys:iye), fntd(nnx,iys:iye,izs:ize)
      real dissp(nnx,iys:iye), alk(nnx,iys:iye), sij(nnx,iys:iye,6)
      real eflx(nnx,iys:iye,3,2), e_g(nnx,iys:iye,3)
      real rj3(nnx,iys:iye)
c
c -------- see par statments for setting k_stab
c
      do k=max(izs-1,1),min(nnz,ize+1)
c
      kp1  = k + 1
      km1  = k - 1
      w1   = weit(k)
      w1m  = weitm(k)
      w2   = weit(km1)
      w2m  = weitm(km1)
      dslk = dsl_z(k)
c
      do j=iys,iye
      do i=1,nnx
         rj3(i,j) = gm(i,j,k,1)**pow3
      enddo
      enddo
c
      if(k .gt. 0) dslk  = amin1(dsl_z(k),vk*abs(z(k))/csmag)
      almin = almin_c*dsl_z(k)
      if(k .eq. 0 .or. k .eq. nnz+1) then
         dfack = 1.0
      else
         dfack = dfac(k)
      endif
c     if(ivis .eq. 1 .and. k .le. nmatch) then
c
      if(k .le. k_stab) then
c
c --------------- no stability corrected length scales
c
         do j=iys,iye
         do i=1,nnx
            alk(i,j) = dslk*rj3(i,j)
         end do
         end do
      else
         do j=iys,iye
         do i=1,nnx
            alk(i,j) = dslk*rj3(i,j)
            theta_c = buoyancy_temperature(t(i,j,1,k),t(i,j,iqv,k))
            theta_u = buoyancy_temperature(t(i,j,1,kp1),
     +                                     t(i,j,iqv,kp1))
            theta_l = buoyancy_temperature(t(i,j,1,km1),
     +                                     t(i,j,iqv,km1))
            tup  = w1*theta_u + w1m*theta_c
            tlo  = w2*theta_c + w2m*theta_l
            stab = gm(i,j,k,4)*batag*(tup - tlo)*dzw_i(k)
            if(stab .gt. stabmin) then
              als = stab_c*sqrt(e(i,j,k)/stab)
              alk(i,j) = amin1(dslk,als)*rj3(i,j)
            endif
            alk(i,j)  = amax1(almin*rj3(i,j),alk(i,j))
         enddo
         enddo
      endif
      do j=iys,iye
      do i=1,nnx
         vis_m(i,j,k) = ck*alk(i,j)*sqrt(e(i,j,k))*dfack
         vis_s(i,j,k) = (1.0 + 2.0*alk(i,j)/(dslk*rj3(i,j)))*
     +                  vis_m(i,j,k)
      enddo
      enddo
c
c -------------- special case at bottom and top
c
      if(k == 1) then
         do j=iys,iye
         do i=1,nnx
            vis_m(i,j,km1) = vis_m(i,j,k)
            vis_s(i,j,km1) = vis_s(i,j,k)
         enddo
         enddo
      elseif(k == nnz) then
         do j=iys,iye
         do i=1,nnx
            vis_m(i,j,kp1) = vis_m(i,j,k)
            vis_s(i,j,kp1) = vis_s(i,j,k)
         enddo
         enddo
      endif
c
      if(k .ge. izs .and. k .le. ize) then
c
c -------- to avoid storing length scale get dissipation
c          and shear production with cell centered strains
c          special at lower boundary
c
      call strain_c(sij,k)
      if(k .eq. 1) then
         do j=iys,iye
         do i=1,nnx
            fac       = 2.0*(weit(k)*vis_m(i,j,k+1) +
     +                       weitm(k)*vis_m(i,j,k))
            tau11_s11 = 0.5*(fac*sij(i,j,1) - t11bc(i,j))*sij(i,j,1)
            tau12_s12 = 0.5*(fac*sij(i,j,2) - t12bc(i,j))*sij(i,j,2)
            tau13_s13 = 0.5*(fac*sij(i,j,3) - t13bc(i,j))*sij(i,j,3)
            tau22_s22 = 0.5*(fac*sij(i,j,4) - t22bc(i,j))*sij(i,j,4)
            tau23_s23 = 0.5*(fac*sij(i,j,5) - t23bc(i,j))*sij(i,j,5)
            tau33_s33 = 0.5*(fac*sij(i,j,6) - t33bc(i,j))*sij(i,j,6)
            fnt1(i,j) = tau11_s11 + tau22_s22 + tau33_s33 +
     +                  2.0*(tau12_s12 + tau13_s13 + tau23_s23)
         enddo
         enddo
      else
         do j=iys,iye
         do i=1,nnx
            fnt1(i,j)  = 2.0*vis_m(i,j,k)*(
     +            sij(i,j,1)**2 + sij(i,j,4)**2 + sij(i,j,6)**2 +
     +            2.0*(sij(i,j,2)**2 + sij(i,j,3)**2 + sij(i,j,5)**2))
         enddo
         enddo
      endif
c
      do j=iys,iye
      do i=1,nnx
         dissp(i,j) = (0.19 + 0.74*alk(i,j)/(dslk*rj3(i,j)))*
     +                 e(i,j,k)*sqrt(e(i,j,k))/alk(i,j)
         r5(i,j,k) = (fnt1(i,j) - dissp(i,j))*gm(i,j,k,1)
      enddo
      enddo
c
      if(istep .eq. 1) then
         t_diss(k) = 0.0
         shrz(k)   = 0.0
         triz(k)   = 0.0
         do j=iys,iye
         do i=1,nnx
            t_diss(k) = t_diss(k) + dissp(i,j)
            shrz(k)   = shrz(k) + fnt1(i,j)
         enddo
         enddo
         t_diss(k) = t_diss(k)*fnxy
         shrz(k)   = shrz(k)*fnxy
      endif
c
      endif   ! endif for k = [izs,ize]
c
c -------------- end z loop
c
      enddo
c
c -------------- if special 2 part surface layer model is on
c                get "mean" viscosity
CHECK 2-part for curvy?
c
c     do k=izs-1,ize
c        km1         = k - 1
c        kp1         = k + 1
c        vis_mean(k) = 0.0
c        if(ivis .eq. 1 .and. k .le. nmatch) then
c           if(k .le. 1) then
c             vis_mean(k) = xksurf
c           else
c             stravg = sqrt((u_mn(kp1)-u_mn(k))**2 +
c    +              (v_mn(kp1)-v_mn(k))**2)*abs(dzu_i(kp1))
c             vis_mean(k) = xksurf*viscon*stravg
c           endif
c        endif
c     enddo
c
c --------- get x & y derivatives for [izs-1:ize+1]
c
      do k=izs-1,ize+1
         do j=iys,iye
         do i=1,nnx
            ex(i,j,k) = e(i,j,k)
            ey(i,j,k) = e(i,j,k)
         enddo
         enddo
         call xderivp(ex(1,iys,k),trigx(1,1),xk(1),nnx,iys,iye)
      enddo
      call yd_mpi(ey(1,iys,izs-1),trigx(1,2),yk(1),
     +           nnx,nny,ixs,ixe,ix_s,ix_e,
     +           iys,iye,iy_s,iy_e,izs-1,ize+1,myid,ncpu_s,numprocs)
c
c -------- diffusion term eflx(.,.,1) + resolved flux at cell center
c
      do k=izs,ize
         call grd_e_c(e_g,k,ex,ey)
         do j=iys,iye
         do i=1,nnx
            eflx(i,j,1,1) = 2.0*vis_m(i,j,k)*e_g(i,j,1)
            eflx(i,j,2,1) = 2.0*vis_m(i,j,k)*e_g(i,j,2)
            fnt1(i,j)     = gm(i,j,k,1)*eflx(i,j,1,1) -
     +                      uf(i,j,k)*e(i,j,k)
            fntd(i,j,k)   = gm(i,j,k,1)*eflx(i,j,2,1) -
     +                      vf(i,j,k)*e(i,j,k)
         enddo
         enddo
         call xderivp(fnt1(1,iys),trigx(1,1),xk(1),nnx,iys,iye)
         do j=iys,iye
         do i=1,nnx
            r5(i,j,k) = r5(i,j,k) + fnt1(i,j)
         enddo
         enddo
      enddo
c
c -------- diffusion term eflx(.,.,2) + resolved flux at cell center
c
      call yd_mpi(fntd(1,iys,izs),trigx(1,2),yk(1),
     +           nnx,nny,ixs,ixe,ix_s,ix_e,
     +           iys,iye,iy_s,iy_e,izs,ize,myid,ncpu_s,numprocs)
      do k=izs,ize
         do j=iys,iye
         do i=1,nnx
            r5(i,j,k) = r5(i,j,k) + fntd(i,j,k)
         enddo
         enddo
      enddo
c
c --------- z-diffusion term + resolved vertical flux
c           no divergence of flux at first gridpoint
c
      k   = izs
      km1 = izs - 1
      kp1 = izs + 1
      if(izs .eq. 1) then
         do j=iys,iye
         do i=1,nnx
            e(i,j,km1)  = e(i,j,k)
            ex(i,j,km1) = ex(i,j,k)
            ey(i,j,km1) = ey(i,j,k)
         enddo
         enddo
      endif
      call grd_e_u(e_g,k,ex,ey)
      do n=1,3
      do j=iys,iye
      do i=1,nnx
         fac   = weit(k)*vis_m(i,j,kp1) +
     +              weitm(k)*vis_m(i,j,k)
         eflx(i,j,n,2) = 2.0*fac*e_g(i,j,n)
      enddo
      enddo
      enddo
c
      do k=izs,ize
         kp1 = k + 1
         km1 = k - 1
         do n=1,3
         do j=iys,iye
         do i=1,nnx
            eflx(i,j,n,1) = eflx(i,j,n,2)
         enddo
         enddo
         enddo
         call grd_e_u(e_g,k,ex,ey)
         do n=1,3
         do j=iys,iye
         do i=1,nnx
            fac   = weit(k)*vis_m(i,j,kp1) + weitm(k)*vis_m(i,j,k)
            eflx(i,j,n,2) = 2.0*fac*e_g(i,j,n)
         enddo
         enddo
         enddo
         do j=iys,iye
         do i=1,nnx
            gm_xu     = weit(k)*gm(i,j,kp1,1)*gm(i,j,kp1,2) +
     +                  weitm(k)*gm(i,j,k,1)*gm(i,j,k,2)
            gm_xl     = weit(km1)*gm(i,j,k,1)*gm(i,j,k,2) +
     +                  weitm(km1)*gm(i,j,km1,1)*gm(i,j,km1,2)
            gm_yu     = weit(k)*gm(i,j,kp1,1)*gm(i,j,kp1,3) +
     +                  weitm(k)*gm(i,j,k,1)*gm(i,j,k,3)
            gm_yl     = weit(km1)*gm(i,j,k,1)*gm(i,j,k,3) +
     +                  weitm(km1)*gm(i,j,km1,1)*gm(i,j,km1,3)
            eflx_up   = eflx(i,j,1,2)*gm_xu + eflx(i,j,2,2)*gm_yu +
     +                  eflx(i,j,3,2)
            eflx_lo   = eflx(i,j,1,1)*gm_xl + eflx(i,j,2,1)*gm_yl +
     +                  eflx(i,j,3,1)
            r5(i,j,k) = r5(i,j,k) + (eflx_up - eflx_lo)*dzw_i(k)
         enddo
         enddo
c
c ---------- resolved vertical advection, flux form
c            plus grid speed
c
         do j=iys,iye
         do i=1,nnx
            e_u       = weitm(k)*e(i,j,k) + weit(k)*e(i,j,kp1)
            e_l       = weit(km1)*e(i,j,k) + weitm(km1)*e(i,j,km1)
            wflx_u    = wf(i,j,k)
            wflx_l    = wf(i,j,km1)
            e_adv     = (wflx_u*e_u - wflx_l*e_l)*dzw_i(k)
            r5(i,j,k) = r5(i,j,k) - e_adv
         enddo
         enddo
c
c --------- get buoyancy term/J in sgs e equation
c
      if(k .eq. 1) then
         do j=iys,iye
         do i=1,nnx
            fac   = weit(k)*vis_s(i,j,kp1) + weitm(k)*vis_s(i,j,k)
            theta_c = buoyancy_temperature(t(i,j,1,k),t(i,j,iqv,k))
            theta_u = buoyancy_temperature(t(i,j,1,kp1),
     +                                     t(i,j,iqv,kp1))
            tzet = (theta_u - theta_c)*dzu_i(kp1)
            r5(i,j,k) = r5(i,j,k) - fac*tzet*batag*gm(i,j,k,1)
         enddo
         enddo
      else
         do j=iys,iye
         do i=1,nnx
            theta_c = buoyancy_temperature(t(i,j,1,k),t(i,j,iqv,k))
            theta_u = buoyancy_temperature(t(i,j,1,kp1),
     +                                     t(i,j,iqv,kp1))
            theta_l = buoyancy_temperature(t(i,j,1,km1),
     +                                     t(i,j,iqv,km1))
            tup = weit(k)*theta_u + weitm(k)*theta_c
            tlo = weit(km1)*theta_c + weitm(km1)*theta_l
            tzet  = (tup - tlo)*dzw_i(k)
            r5(i,j,k) = r5(i,j,k) - vis_s(i,j,k)*tzet*batag*gm(i,j,k,1)
         enddo
         enddo
      endif
c
c -------- end z loop
c
      enddo
c
c ------------- 9/1989 add ihflt=1 option--mean shear does not generate sgs tke
c
c     uxymm=0.
c     uxymp=0.
c     vxymm=0.
c     vxymp=0.
c     if(ivis .eq. 1 .and. k .le. nmatch) then
c        uxymm = u_mn(k)
c        uxymp = u_mn(kp1)
c        vxymm = v_mn(k)
c        vxymp = v_mn(kp1)
c     endif
c
c -------------- end z loop
c
c     enddo
c
c -------------- leave with r5/J
c
      return
      end

      subroutine grd_e_u(scl_u,k,ex,ey)
c
c ---------- get scalar gradient at upper face at the k-level
c
c        gradient definitions
c
c        ex   = exi  + ezet*gm_x
c        ey   = eeta + ezet*gm_y
c        ez   = tzet*gm_z
c
      use pars
      use fields
      use fftwk
      use con_data
      use con_stats
      real scl_u(nnx,iys:iye,3)
      real ex(nnx,iys:iye,izs-1:ize+1), ey(nnx,iys:iye,izs-1:ize+1)
c
      km1  = k - 1
      kp1  = k + 1
      w1   = weit(k)
      w1m  = weitm(k)
      w2   = weit(km1)
      w2m  = weitm(km1)
c
c -------- at upper face
c
      do j=iys,iye
      do i=1,nnx
         ezet  = (e(i,j,kp1) - e(i,j,k))*dzu_i(kp1)
         exi   = w1*ex(i,j,kp1) + w1m*ex(i,j,k)
         eeta  = w1*ey(i,j,kp1) + w1m*ey(i,j,k)
         gm_x  = w1*gm(i,j,kp1,2) + w1m*gm(i,j,k,2)
         gm_y  = w1*gm(i,j,kp1,3) + w1m*gm(i,j,k,3)
         gm_z  = w1*gm(i,j,kp1,4) +  w1m*gm(i,j,k,4)
         scl_u(i,j,1) = exi  + ezet*gm_x
         scl_u(i,j,2) = eeta + ezet*gm_y
         scl_u(i,j,3) = ezet*gm_z
      enddo
      enddo
c
      return
      end

      subroutine grd_e_c(scl_c,k,ex,ey)
c
c ---------- get scalar gradient at the cell center
c
c        gradient definitions
c
c        ex   = exi  + ezet*gm_x
c        ey   = eeta + ezet*gm_y
c        ez   = ezet*gm_z
c
      use pars
      use fields
      use fftwk
      use con_data
      use con_stats
      real scl_c(nnx,iys:iye,3)
      real ex(nnx,iys:iye,izs-1:ize+1), ey(nnx,iys:iye,izs-1:ize+1)
c
      km1  = k - 1
      kp1  = k + 1
      w1   = weit(k)
      w1m  = weitm(k)
      w2   = weit(km1)
      w2m  = weitm(km1)
c
      if(k == 1) then
c
      do j=iys,iye
      do i=1,nnx
         ezet  = (e(i,j,kp1) - e(i,j,k))*dzu_i(kp1)
         scl_c(i,j,1) = ex(i,j,k) + ezet*gm(i,j,k,2)
         scl_c(i,j,2) = ey(i,j,k) + ezet*gm(i,j,k,3)
         scl_c(i,j,3) = ezet*gm(i,j,k,4)
      enddo
      enddo
      else
c
c -------- at cell center
c
      do j=iys,iye
      do i=1,nnx
         eup   = w1*e(i,j,kp1) + w1m*e(i,j,k)
         elo   = w2*e(i,j,k) + w2m*e(i,j,km1)
         ezet  = (eup - elo)*dzw_i(k)
         scl_c(i,j,1) = ex(i,j,k) + ezet*gm(i,j,k,2)
         scl_c(i,j,2) = ey(i,j,k) + ezet*gm(i,j,k,3)
         scl_c(i,j,3) = ezet*gm(i,j,k,4)
      enddo
      enddo
c
      endif
c
      return
      end

      subroutine psolver(istage)
c
c -------- solver poisson equation for the pressure
c
c          iflat == 0 ; no iteration flat bottom
c          iflat /= 0 ; iterate using diagonal preconditioner
c                       set max number of iterations ip_max
c                       and convergence tolerance p_tol
c          solve for fluctuating pressure then mean value.
c          array p(.,.,.) is p' array pm(.) is the mean value
c
      use pars
      use fields
      use fftwk
      use con_data
      use con_stats
      real vertical_weight(0:nnz)
c
      call get_avg_j(vertical_weight)
c
      do k=izs-1,ize+1
         do j=iys,iye
         do i=1,nnx
            p(i,j,k) = 0.0
         enddo
         enddo
      enddo
c
c -------- special sequence for flat bottom
c
      if(iflat .eq. 0) then
         ip_iter = 0
         p_iter = 0.0
         p_err = 0.0
         call build_rhs(ip_iter)
         call div_flux_vel
         call pressure(vertical_weight)
         call build_rhs(ip_iter)
      else
c
c ------- iteration sequence
c
         ip_iter = 0
    1    continue
            ip_iter = ip_iter + 1
            call build_rhs(ip_iter)
            call div_flux_vel
            call precon_p(ip_iter,vertical_weight)
            call pressure(vertical_weight)
c           call dealias_p
            call update_p(istage,ip_iter,ip_con)
         if(ip_iter .lt. ip_max .and. ip_con .eq. 0) go to 1
c
c -------- use last pressure iteration in flux velocity
c
         call build_rhs(ip_iter)
      endif
c
      return
      end

      subroutine build_rhs(ip_iter)
c
c ---------- build the rhs of the poisson equation
c            and update the flux velocities
c            use new time metrics. use wf equation to
c            get dp/dz at k = 0
c
      use pars
      use fields
      use fftwk
      use con_data
      use con_stats
      real fnt1(nnx,iys:iye,izs:ize+1), fnt2(nnx,iys:iye)
      real wf_sum(0:nnz)
      include 'mpif.h'
      integer istatus(mpi_status_size)
      real fs(nnx,iys:iye), fr(nnx,iys:iye)
c
c ------------ Send p to processor above the current myid.
c              to get p(.,.,izs-1)
c
      nb = myid - ncpu_s
      nt = myid + ncpu_s
      if(iss .eq. 0) then
         nb = mpi_proc_null
      endif
      if(ise .eq. numprocs-1) then
         nt = mpi_proc_null
      endif
      nsend = nnx*(iye + 1 - iys)
      nrecv = nsend
      do j=iys,iye
      do i=1,nnx
         fs(i,j) = p(i,j,ize)
      enddo
      enddo
c
      call mpi_sendrecv(
     +     fs(1,iys),nsend,mpi_real8,nt,2,
     +     fr(1,iys),nrecv,mpi_real8,nb,2,
     +     mpi_comm_world,istatus,ierr)
      if(iss .ne. 0) then
         do j=iys,iye
         do i=1,nnx
            p(i,j,izs-1) = fr(i,j)
         enddo
         enddo
      endif
c
c --------- get ize + 1
c
c     nb = myid - ncpu_s
c     nt = myid + ncpu_s
c     if(iss .eq. 0) then
c        nb = mpi_proc_null
c     endif
c     if(ise .eq. numprocs-1) then
c        nt = mpi_proc_null
c     endif
c     nsend = nnx*(iye + 1 - iys)
c     nrecv = nsend
c     do j=iys,iye
c     do i=1,nnx
c        fs(i,j) = p(i,j,izs)
c     enddo
c     enddo
c
c     call mpi_sendrecv(
c    +     fs(1,iys),nsend,mpi_real8,nb,2,
c    +     fr(1,iys),nrecv,mpi_real8,nt,2,
c    +     mpi_comm_world,istatus,ierr)
c     if(ise .ne. numprocs-1) then
c        do j=iys,iye
c        do i=1,nnx
c           p(i,j,ize+1) = fr(i,j)
c        enddo
c        enddo
c     endif
c
      if(iss .eq. 0) then
c
c -------- flux velocity is set = grid speed at t = t_stage3
c          updated boundary speed at the next time step
c          picked to match future grid speed
c
         do j=iys,iye
         do i=1,nnx
            wf(i,j,izs-1) = wfbc(i,j,2)
         enddo
         enddo
      endif
c
c --------- get bottom ghost point for fluctuating pressure
c
      if(izs == 1) then
c
      if(lpbc == 2) then
        k    = 1
        kp1  = k+1
        km1  = k-1
        gami = 1.0/dtgama
        if(ip_iter <= 1) then
          do j=iys,iye
          do i=1,nnx
             fnt1(i,j,k) = p(i,j,k)
             fnt2(i,j)   = fnt1(i,j,k)
          enddo
          enddo
        else
          do j=iys,iye
          do i=1,nnx
             fnt1(i,j,k) = 0.5*(p(i,j,k) + p_old(i,j,km1))
             fnt2(i,j)   = fnt1(i,j,k)
          enddo
          enddo
        endif
        call xderivp(fnt2(1,iys),trigx(1,1),xk(1),nnx,iys,iye)
        call yd_mpi(fnt1(1,iys,izs),trigx(1,2),yk(1),
     +            nnx,nny,ixs,ixe,ix_s,ix_e,
     +            iys,iye,iy_s,iy_e,izs,izs,myid,ncpu_s,numprocs)
        do j=iys,iye
        do i=1,nnx
            fac   = gm(i,j,k,1)*(gm(i,j,k,2)**2 +
     +              gm(i,j,k,3)**2 + gm(i,j,k,4)**2)
            wbndy = (wfi(i,j,km1) - wf(i,j,km1))*gami
            facx  = gm(i,j,k,1)*gm(i,j,k,2)*fnt2(i,j)
            facy  = gm(i,j,k,1)*gm(i,j,k,3)*fnt1(i,j,k)
            p(i,j,km1) = p(i,j,k) - (wbndy - facx - facy)*dzu(k)/fac
        enddo
        enddo
c
      elseif(lpbc == 1) then
c
        w1 = -2.0*dzw(izs)/(dzw(izs) + dzw(izs+1))
        w2 = 1.0 - w1
        do j=iys,iye
        do i=1,nnx
           p(i,j,izs-1) = p(i,j,izs)*w2 + w1*p(i,j,izs+1)
        enddo
        enddo
c
      else
c
        do j=iys,iye
        do i=1,nnx
           p(i,j,izs-1) = p(i,j,izs)
        enddo
        enddo
      endif ! end of check for lpbc
c
      endif ! end of check for izs
c
      if(ize .eq. nnz) then
        do j=iys,iye
        do i=1,nnx
           p(i,j,ize+1) = p(i,j,ize)
        enddo
        enddo
      endif
c
c --------- save the last pressure iteration
c
      do k=izs-1,ize+1
         do j=iys,iye
         do i=1,nnx
            p_old(i,j,k) = p(i,j,k)
         enddo
         enddo
      enddo
c
      do k=izs,ize+1
         do j=iys,iye
         do i=1,nnx
            fnt1(i,j,k) = p_old(i,j,k)
         enddo
         enddo
         call xderivp(fnt1(1,iys,k),trigx(1,1),xk(1),nnx,iys,iye)
      enddo
c
      do k=izs,ize
         kp1   = k + 1
         km1   = k - 1
         do j=iys,iye
         do i=1,nnx
            pu_zeta   = weit(k)*p_old(i,j,kp1) + weitm(k)*p_old(i,j,k)
            pl_zeta   = weit(km1)*p_old(i,j,k) +
     +                  weitm(km1)*p_old(i,j,km1)
            dpdz_c    = (pu_zeta - pl_zeta)*dzw_i(k)
            uf(i,j,k) = ufi(i,j,k) - dtgama*dpdz_c*
     +                  gm(i,j,k,2)*gm(i,j,k,1)
            vf(i,j,k) = vfi(i,j,k) - dtgama*dpdz_c*
     +                  gm(i,j,k,3)*gm(i,j,k,1)
            dpdz      = (p_old(i,j,kp1) - p_old(i,j,k))*dzu_i(kp1)
c
            facu      = gm(i,j,kp1,1)*(gm(i,j,kp1,2)**2 +
     +                  gm(i,j,kp1,3)**2 + gm(i,j,kp1,4)**2)
            facl      = gm(i,j,k,1)*(gm(i,j,k,2)**2 +
     +                  gm(i,j,k,3)**2 + gm(i,j,k,4)**2)
            wf(i,j,k) = wfi(i,j,k) - dtgama*(weit(k)*facu +
     +                     weitm(k)*facl)*dpdz
c           wf(i,j,k) = wfi(i,j,k) - dtgama*(facu*p_old(i,j,kp1) -
c    +                     facl*p_old(i,j,k))*dzu_i(kp1)
         enddo
         enddo
         do j=iys,iye
         do i=1,nnx
            uf(i,j,k) = uf(i,j,k) - dtgama*fnt1(i,j,k)*gm(i,j,k,1)
            facu      = gm(i,j,kp1,1)*gm(i,j,kp1,2)*fnt1(i,j,kp1)
            facl      = gm(i,j,k,1)*gm(i,j,k,2)*fnt1(i,j,k)
            wf(i,j,k) = wf(i,j,k) - dtgama*
     +                 (weit(k)*facu + weitm(k)*facl)
         enddo
         enddo
      enddo
c
c -------- get the y contributions
c
      do k=izs,ize+1
         do j=iys,iye
         do i=1,nnx
            fnt1(i,j,k) = p_old(i,j,k)
         enddo
         enddo
      enddo
      call yd_mpi(fnt1(1,iys,izs),trigx(1,2),yk(1),
     +            nnx,nny,ixs,ixe,ix_s,ix_e,
     +            iys,iye,iy_s,iy_e,izs,ize+1,myid,ncpu_s,numprocs)
c
      do k=izs,ize
         kp1 = k + 1
         km1 = k - 1
         do j=iys,iye
         do i=1,nnx
            vf(i,j,k) = vf(i,j,k) - dtgama*fnt1(i,j,k)*gm(i,j,k,1)
            facu      = gm(i,j,kp1,1)*gm(i,j,kp1,3)*fnt1(i,j,kp1)
            facl      = gm(i,j,k,1)*gm(i,j,k,3)*fnt1(i,j,k)
            wf(i,j,k) = wf(i,j,k) - dtgama*
     +                  (weit(k)*facu + weitm(k)*facl)
         enddo
         enddo
      enddo
c
      if(ise .eq. numprocs-1) then
c
c -------- upper boundary speed at t = t_stage3
c
         do j=iys,iye
         do i=1,nnx
            wf(i,j,ize) = wfbc(i,j,4)
         enddo
         enddo
      endif
c
c ------------ Send wf to processor above the current myid.
c              to get wf(.,.,izs-1)
c
c     nb = myid - ncpu_s
c     nt = myid + ncpu_s
c     if(iss .eq. 0) then
c        nb = mpi_proc_null
c     endif
c     if(ise .eq. numprocs-1) then
c        nt = mpi_proc_null
c     endif
c     nsend = nnx*(iye + 1 - iys)
c     nrecv = nsend
c     do j=iys,iye
c     do i=1,nnx
c        fs(i,j) = wf(i,j,ize)
c     enddo
c     enddo
c
c     call mpi_sendrecv(
c    +     fs(1,iys),nsend,mpi_real8,nt,2,
c    +     fr(1,iys),nrecv,mpi_real8,nb,2,
c    +     mpi_comm_world,istatus,ierr)
c     if(iss .ne. 0) then
c        do j=iys,iye
c        do i=1,nnx
c           wf(i,j,izs-1) = fr(i,j)
c           wf(i,j,izs)   = fr(i,j)
c        enddo
c        enddo
c     endif
c
c ------------ make sure continuity is satisfied
c
      do k=0,nnz
         wf_sum(k) = 0.0
      enddo
      do k=izs,ize
         do j=iys,iye
         do i=1,nnx
            wf_sum(k) = wf_sum(k) + wf(i,j,k)
         enddo
         enddo
         wf_sum(k) = wf_sum(k)*fnxy
      enddo
c
c ---------- gather partial sums
c
      call mpi_sum_z(wf_sum(0),i_root,myid,nnz+1,1)
c
      do k=izs,ize
         do j=iys,iye
         do i=1,nnx
            wf(i,j,k) = wf(i,j,k) - wf_sum(k)
         enddo
         enddo
      enddo
c
      nb = myid - ncpu_s
      nt = myid + ncpu_s
      if(iss .eq. 0) then
         nb = mpi_proc_null
      endif
      if(ise .eq. numprocs-1) then
         nt = mpi_proc_null
      endif
      nsend = nnx*(iye + 1 - iys)
      nrecv = nsend
      do j=iys,iye
      do i=1,nnx
         fs(i,j) = wf(i,j,ize)
      enddo
      enddo
c
      call mpi_sendrecv(
     +     fs(1,iys),nsend,mpi_real8,nt,2,
     +     fr(1,iys),nrecv,mpi_real8,nb,2,
     +     mpi_comm_world,istatus,ierr)
      if(iss .ne. 0) then
         do j=iys,iye
         do i=1,nnx
            wf(i,j,izs-1) = fr(i,j)
c           wf(i,j,izs)   = fr(i,j)
         enddo
         enddo
      endif
c
      return
      end

      subroutine div_flux_vel
c
c ----------- get the divergence of the flux velocity
c             and impose the boundary conditions on wf
c             new time metrics and weight for pressure
c
      use pars
      use fields
      use fftwk
      use con_data
      use con_stats
      include 'mpif.h'
      integer istatus(mpi_status_size)
c
      real fnt1(nnx,iys:iye,izs:ize)
      real fs(nnx,iys:iye), fr(nnx,iys:iye)
      real sum_div(1:nnz)
c
      gami = 1.0/dtgama
c
      do k=izs,ize
         do j=iys,iye
         do i=1,nnx
            fnt1(i,j,k) = uf(i,j,k)
         enddo
         enddo
         call xderivp(fnt1(1,iys,k),trigx(1,1),xk(1),nnx,iys,iye)
         do j=iys,iye
         do i=1,nnx
            p(i,j,k) = fnt1(i,j,k)
         enddo
         enddo
      enddo
      do k=izs,ize
         do j=iys,iye
         do i=1,nnx
            fnt1(i,j,k) = vf(i,j,k)
         enddo
         enddo
      enddo
      call yd_mpi(fnt1(1,iys,izs),trigx(1,2),yk(1),
     +            nnx,nny,ixs,ixe,ix_s,ix_e,
     +            iys,iye,iy_s,iy_e,izs,ize,myid,ncpu_s,numprocs)
c
c ------------ Send updated wf (from psolver)
c              to processor above the current myid.
c
      nb = myid - ncpu_s
      nt = myid + ncpu_s
      if(iss .eq. 0) then
         nb = mpi_proc_null
      endif
      if(ise .eq. numprocs-1) then
         nt = mpi_proc_null
      endif
      nsend = nnx*(iye + 1 - iys)
      nrecv = nsend
      do j=iys,iye
      do i=1,nnx
         fs(i,j) = wf(i,j,ize)
      enddo
      enddo
c
      call mpi_sendrecv(
     +     fs(1,iys),nsend,mpi_real8,nt,2,
     +     fr(1,iys),nrecv,mpi_real8,nb,2,
     +     mpi_comm_world,istatus,ierr)
      if(iss .ne. 0) then
         do j=iys,iye
         do i=1,nnx
            wf(i,j,izs-1) = fr(i,j)
         enddo
         enddo
      endif
c
      do k=izs,ize
         do j=iys,iye
         do i=1,nnx
            div_wf   = (wf(i,j,k) - wf(i,j,k-1))*dzw_i(k)
            p(i,j,k) = (p(i,j,k) + fnt1(i,j,k) + div_wf)*gami
         enddo
         enddo
      enddo
c
c debug -------
c
      do k=1,nnz
         sum_div(k) = 0.0
      enddo
      do k=izs,ize
         do j=iys,iye
         do i=1,nnx
            sum_div(k) = sum_div(k) + (p(i,j,k)/gami)**2
         enddo
         enddo
         sum_div(k) = sum_div(k)*fnxy
      enddo
c
c ---------- gather partial sums for rj_dif
c
      call mpi_sum_z(sum_div,i_root,myid,nnz,1)
c
c     write(nprt,9011) (k, sum_div(k),k=izs,ize)
 9011 format(' 9011: debug div flux ',/,
     +       ' k ',5x,' div ',/,(i5,e20.10))
c
      return
      end

      subroutine get_avg_j(vertical_weight)
c
c ------- build horizontal and vertical preconditioner coefficients
c
c     gm(.,.,.,1)  = z_zeta = 1/J
c     gm(.,.,.,2)  = zeta_x = - z_xi*J
c     gm(.,.,.,3)  = zeta_y = - z_eta*J
c     gm(.,.,.,4)  = zeta_z = 1/z_zeta = J
c
      use pars
      use fields, only: gm
      use con_data, only: fnxy
      implicit none
      include 'mpif.h'
      real, intent(out) :: vertical_weight(0:nnz)
      real :: g33_center(nnz+1), global_max(nnz), fac, metric
      integer :: i,j,k,ierr
      logical :: use_max
c
c ------- horizontally average 1/J at cell centers
c
      avg_j(1:nnz) = 0.0
      do k=izs,ize
         do j=iys,iye
         do i=1,nnx
            avg_j(k) = avg_j(k) + gm(i,j,k,1)
         enddo
         enddo
         avg_j(k) = avg_j(k)*fnxy
      enddo
      call mpi_sum_z(avg_j(1),i_root,myid,nnz,1)
      avg_j(0)     = avg_j(1)
      avg_j(nnz+1) = avg_j(nnz)
c
c ------- invert the interpolated mean layer stretch for avg_j_i
c
      if(pressure_preconditioner .eq. 'avg_j_i') then
         do k=1,nnz
            fac = avg_j(k+1)*weit(k) + avg_j(k)*weitm(k)
            vertical_weight(k) = 1.0/fac
         enddo
         vertical_weight(0) = 1.0/avg_j(1)
         return
      endif
c
c ------- reduce the local metric at each center level
c
      use_max = pressure_preconditioner .eq. 'g33_max'
      g33_center(1:nnz) = 0.0
      do k=izs,ize
         do j=iys,iye
         do i=1,nnx
            fac = (gm(i,j,k,2)*gm(i,j,k,4))**2 +
     +            (gm(i,j,k,3)*gm(i,j,k,4))**2 +
     +            (gm(i,j,k,4)*gm(i,j,k,4))**2
            metric = fac*gm(i,j,k,1)
            if(use_max) then
               g33_center(k) = max(g33_center(k),metric)
            else
               g33_center(k) = g33_center(k) + metric
            endif
         enddo
         enddo
         if(.not. use_max) g33_center(k) = g33_center(k)*fnxy
      enddo
      if(use_max) then
         call mpi_allreduce(g33_center,global_max,nnz,mpi_real8,
     +                      mpi_max,mpi_comm_world,ierr)
         g33_center(1:nnz) = global_max
      else
         call mpi_sum_z(g33_center(1),i_root,myid,nnz,1)
      endif
c
c ------- interpolate the reduced levels to vertical cell faces
c
      g33_center(nnz+1) = g33_center(1)
      do k=1,nnz
         vertical_weight(k) = g33_center(k+1)*weit(k) +
     +                        g33_center(k)*weitm(k)
      enddo
      vertical_weight(0) = vertical_weight(1)
      return
      end

      subroutine precon_p(ip_iter,vertical_weight)
c
c -------- evaluate the preconditioner at the last iteration
c          for p, p_old has last iteration
c          new weight for pressure
c
      use pars
      use fields
      use fftwk
      use con_data
      use con_stats
c
      real, intent(in) :: vertical_weight(0:nnz)
      real fnt1(nnx,iys:iye,izs:ize)
c
      gami   = 1.0/dtgama
      relax  = accel(ip_iter)
      relax1 = 1.0 - relax
      relax1 = 1.0
c     write(nprt, 1017) ip_iter, relax
c1017 format(' 1017: precon ip_iter = ',i5,
c    +       ' relax = ',e15.6)
c
c ------- get x contribution
c
      do k=izs,ize
         do j=iys,iye
         do i=1,nnx
            fnt1(i,j,k) = p_old(i,j,k)
         enddo
         enddo
         call xdd(fnt1(1,iys,k),trigx(1,1),xkk(1),nnx,iys,iye)
         do j=iys,iye
         do i=1,nnx
            p(i,j,k) = fnt1(i,j,k)*avg_j(k)*relax1 + p(i,j,k)*relax
         enddo
         enddo
      enddo
c
c ------- get y contribution
c
      do k=izs,ize
         do j=iys,iye
         do i=1,nnx
            fnt1(i,j,k) = p_old(i,j,k)
         enddo
         enddo
      enddo
      call ydd_mpi(fnt1(1,iys,izs),trigx(1,2),ykk(1),
     +            nnx,nny,ixs,ixe,ix_s,ix_e,
     +            iys,iye,iy_s,iy_e,izs,ize,myid,ncpu_s,numprocs)
      do k=izs,ize
         do j=iys,iye
         do i=1,nnx
            p(i,j,k) = p(i,j,k) + fnt1(i,j,k)*avg_j(k)*relax1
         enddo
         enddo
      enddo
c
c ------- get z contribution
c         always use dp/dz = 0 for pre-conditioner
c         at izs=1
c
c
      do k=max(izs,2),ize
         kp1    = k + 1
         km1    = k - 1
         facu_i = vertical_weight(k)
         facl_i = vertical_weight(km1)
         do j=iys,iye
         do i=1,nnx
            dpdz_u = facu_i*(p_old(i,j,kp1) - p_old(i,j,k))*dzu_i(kp1)
            dpdz_l = facl_i*(p_old(i,j,k) - p_old(i,j,km1))*dzu_i(k)
            p(i,j,k) = p(i,j,k) + (dpdz_u - dpdz_l)*dzw_i(k)*relax1
         enddo
         enddo
      enddo
      if(izs == 1) then
         k      = izs
         kp1    = izs + 1
         facu_i = vertical_weight(k)
         do j=iys,iye
         do i=1,nnx
            dpdz_u   = facu_i*(p_old(i,j,kp1) - p_old(i,j,k))*dzu_i(kp1)
            p(i,j,k) = p(i,j,k) + dpdz_u*dzw_i(k)*relax1
         enddo
         enddo
      endif
c
      return
      end

      subroutine xdd(ax,trigx,xkk,nnx,iys,iye)
c
c -------- get multiple x second derivatives using fftpack routines
c          use fftpack storage a0, (a1,b1), (a2,b2),...,an
c          assumes that first wavenumber xk(1) = 0.0
c
c          assumes that wavenumbers are normalized by number of points
c
      real xkk(nnx), trigx(2*nnx+15), ax(nnx,iys:iye)
c
c     fn = 1.0/float(nnx)
      do iy=iys,iye
         call rfftf(nnx,ax(1,iy),trigx)
         ii = 1
         ax(1,iy) = 0.0
         ax(nnx,iy) = 0.0
         do ix=2,nnx-1,2
            ii          = ii + 1
            ax(ix,iy)   = -xkk(ii)*ax(ix,iy)
            ax(ix+1,iy) = -xkk(ii)*ax(ix+1,iy)
         enddo
         call rfftb(nnx,ax(1,iy),trigx)
      enddo
c
      return
      end

      subroutine ydd_mpi(ay,trigy,ykk,
     +           nx,ny,ixs,ixe,ix_s,ix_e,
     +           iys,iye,iy_s,iy_e,iz1,iz2,myid,ncpu,np)
c
c -------- get multiple y second derivatives using fftpack routines and mpi
c          use fftpack storage a_0, (a1,b1), (a2,b2), ...,
c          assumes that first wavenumber yk(1) = 0.0
c          wavenumbers are normalized by number of points, ny
c
      real ykk(ny), trigy(2*ny+15), ay(nx,iys:iye,iz1:iz2)
      real ayt(ny,ixs:ixe,iz1:iz2)
c
      integer ix_s(0:np-1), ix_e(0:np-1),
     +        iy_s(0:np-1), iy_e(0:np-1)
c
      call xtoy_trans(ay,ayt,nx,ny,ixs,ixe,ix_s,ix_e,
     +         iys,iye,iy_s,iy_e,iz1,iz2,myid,ncpu,np)
c
c     fn = 1.0/float(nny)
      do iz=iz1,iz2
         do ix=ixs,ixe
            call rfftf(ny,ayt(1,ix,iz),trigy)
            ii = 1
            ayt(1,ix,iz)  = 0.0
            ayt(ny,ix,iz) = 0.0
            do iy=2,ny-1,2
               ii              = ii + 1
               ayt(iy,ix,iz)   = -ykk(ii)*ayt(iy,ix,iz)
               ayt(iy+1,ix,iz) = -ykk(ii)*ayt(iy+1,ix,iz)
            enddo
            call rfftb(ny,ayt(1,ix,iz),trigy)
         enddo
      enddo
      call ytox_trans(ayt,ay,nx,ny,ixs,ixe,ix_s,ix_e,
     +         iys,iye,iy_s,iy_e,iz1,iz2,myid,ncpu,np)
c
      return
      end

      subroutine update_p(istage,ip_iter,ip_con)
c
c -------- check convergence and update p guess
c
      use pars
      use fields
      use fftwk
      use con_data
      use con_stats
      include 'mpif.h'
      integer istatus(mpi_status_size)
      data small_p /1.0e-10/
      save small_p
c
      pmax  = 0.0
      pdiff = 0.0
      do k=izs,ize
         p_temp  = abs(p(1,iys,k))
         pd_temp = abs(p(1,iys,k) - p_old(1,iys,k))
         do j=iys,iye
         do i=1,nnx
            p_temp  = amax1(abs(p(i,j,k)),p_temp)
            pd_temp = amax1(abs(p(i,j,k) - p_old(i,j,k)),pd_temp)
         enddo
         enddo
         pmax  = amax1(p_temp,pmax)
         pdiff = amax1(pd_temp,pdiff)
      enddo
      pmax      = amax1(pmax,small_p)
      ptest_loc = pdiff/pmax
c
      call mpi_allreduce(ptest_loc,ptest,1,mpi_real8,
     +     mpi_max,mpi_comm_world,ierror)
c
c     write(nprt,6000) ip_iter, pmax, ptest, ptol
c6000 format(' ip_iter = ',i5,' pmax = ',e15.6,
c    +       ' ptest = ',e15.6,' ptol = ',e15.6)
c
      ip_con = 0
      if(ptest .lt. ptol) ip_con = 1
      if(istage .eq. 1) then
         p_iter = float(ip_iter)
         p_err  = ptest
      endif
c
      return
      end

      subroutine comp2
c
c ------- add p gradients to rhs of (u,v,w). Use already defined p
c         at izs-1 and ize+1 to get (u,v,w). see build_rhs
c
c         multiplied by gm to get (u,v,w,e,theta) at the new time
c         pressure gradient is at new time and is weighted by dtgama
c
c         included mean pressure in vertical gradients in sr. rhs_uvw
c
      use pars
      use fields
      use fftwk
      use con_data
      use con_stats
      include 'mpif.h'
      integer istatus(mpi_status_size)
c
      real fnt1(nnx,iys:iye,izs:ize)
c
      do k=izs,ize
         km1 = k - 1
         kp1 = k + 1
         do j=iys,iye
         do i=1,nnx
            fnt1(i,j,k) = p(i,j,k)*gm(i,j,k,1)
         end do
         end do
         call xderivp(fnt1(1,iys,k),trigx(1,1),xk(1),nnx,iys,iye)
c
         do j=iys,iye
         do i=1,nnx
            p_kp1     = p(i,j,kp1)
            p_k       = p(i,j,k)
            p_km1     = p(i,j,km1)
c
c ------- u equation
c
            pu_zeta   = weit(k)*p_kp1*gm(i,j,kp1,2)*
     +                  gm(i,j,kp1,1) +
     +                  weitm(k)*p_k*gm(i,j,k,2)*gm(i,j,k,1)
            pl_zeta   = weit(km1)*p_k*gm(i,j,k,2)*gm(i,j,k,1) +
     +                  weitm(km1)*p_km1*gm(i,j,km1,2)*
     +                  gm(i,j,km1,1)
c
            dpdz_c    = (pu_zeta - pl_zeta)*dzw_i(k)
c
c --------  add pressure gradient to rhs
c
            r1(i,j,k) = r1(i,j,k) - (fnt1(i,j,k) + dpdz_c)
            u(i,j,k)  = (u(i,j,k) - dtgama*(fnt1(i,j,k) + dpdz_c))*
     +                  gm(i,j,k,4)
c
c
c ------- w equation (use zeta_z/J = 1)
c
            pu_zeta   = weit(k)*p_kp1 + weitm(k)*p_k
            pl_zeta   = weit(km1)*p_k + weitm(km1)*p_km1
            dpdz_c    = (pu_zeta - pl_zeta)*dzw_i(k)
c
c -------- add pressure gradient to rhs
c
            r3(i,j,k) = r3(i,j,k) - dpdz_c
            w(i,j,k)  = (w(i,j,k) - dtgama*dpdz_c)*gm(i,j,k,4)
c
c ------- e equation correct for Jacobian, result is e (not e/J)
c
            e(i,j,k) = e(i,j,k)*gm(i,j,k,4)
         enddo
         enddo
      enddo
c
c ------ v equation
c
      do k=izs,ize
         do j=iys,iye
         do i=1,nnx
            fnt1(i,j,k) = p(i,j,k)*gm(i,j,k,1)
         enddo
         enddo
      enddo
      call yd_mpi(fnt1(1,iys,izs),trigx(1,2),yk(1),
     +            nnx,nny,ixs,ixe,ix_s,ix_e,
     +            iys,iye,iy_s,iy_e,izs,ize,myid,ncpu_s,numprocs)
      do k=izs,ize
         kp1   = k + 1
         km1   = k - 1
         do j=iys,iye
         do i=1,nnx
            p_kp1     = p(i,j,kp1)
            p_k       = p(i,j,k)
            p_km1     = p(i,j,km1)
            pu_zeta   = weit(k)*p_kp1*gm(i,j,kp1,3)*
     +                  gm(i,j,kp1,1) +
     +                  weitm(k)*p_k*gm(i,j,k,3)*
     +                  gm(i,j,k,1)
            pl_zeta   = weit(km1)*p_k*gm(i,j,k,3)*
     +                  gm(i,j,k,1) +
     +                  weitm(km1)*p_km1*gm(i,j,km1,3)*
     +                  gm(i,j,km1,1)
            dpdz_c    = (pu_zeta - pl_zeta)*dzw_i(k)
c
c --------  add pressure gradient to rhs now
c
            r2(i,j,k) = r2(i,j,k) - (fnt1(i,j,k) + dpdz_c)
            v(i,j,k)  = (v(i,j,k) - dtgama*(fnt1(i,j,k) + dpdz_c))*
     +                  gm(i,j,k,4)
         enddo
         enddo
      enddo
c
c ------------ scalar equations correct for J, result is theta (not theta/J)
c
      do k=izs,ize
         do l=1,nscl
         do j=iys,iye
         do i=1,nnx
            t(i,j,l,k) = t(i,j,l,k)*gm(i,j,k,4)
         enddo
         enddo
         enddo
      enddo
c
      return
      end

      subroutine fix_wf_flux
c
c ------- sent u(.,.,izs) to task below myid to get u(.,.,ize+1)
c         fix fluxes based on wf in xy_stats
c
      use pars
      use fields
      use fftwk
      use con_data
      use con_stats
      include 'mpif.h'
      integer istatus(mpi_status_size)
c
      real fs(nnx,iys:iye,3+nscl), fr(nnx,iys:iye,3+nscl)
c
c
c --------- send kp1 values to processor below to
c           get fluxes at ize
c
      nb = myid - ncpu_s
      nt = myid + ncpu_s
      if(iss .eq. 0) then
         nb = mpi_proc_null
      endif
      if(ise .eq. numprocs-1) then
         nt = mpi_proc_null
      endif
      nsend = (3+nscl)*nnx*(iye + 1 - iys)
      nrecv = nsend
      do j=iys,iye
      do i=1,nnx
         fs(i,j,1) = u(i,j,izs)
         fs(i,j,2) = v(i,j,izs)
         fs(i,j,3) = w(i,j,izs)
      enddo
      enddo
      do iscl=1,nscl
         jloc = 3 + iscl
         do j=iys,iye
         do i =1,nnx
            fs(i,j,jloc) = t(i,j,iscl,izs)
         enddo
         enddo
      enddo
c
      call mpi_sendrecv(
     +     fs(1,iys,1),nsend,mpi_real8,nb,0,
     +     fr(1,iys,1),nrecv,mpi_real8,nt,0,
     +     mpi_comm_world,istatus,ierr)

      if(ise .ne. numprocs-1) then
         do j=iys,iye
         do i=1,nnx
            u(i,j,ize+1) = fr(i,j,1)
            v(i,j,ize+1) = fr(i,j,2)
            w(i,j,ize+1) = fr(i,j,3)
         enddo
         enddo
         do iscl=1,nscl
            jloc = 3 + iscl
            do j=iys,iye
            do i =1,nnx
               t(i,j,iscl,ize+1) = fr(i,j,jloc)
            enddo
            enddo
         enddo
      endif
c
      return
      end

      subroutine pressure(vertical_weight)
c
c -------- solve for fluctuating pressure using a matrix transpose
c          across mpi tasks and tridiagonal solver.
c          The transposed array
c          is dimensioned (0:nnz+1). Values
c          (0 & nnz+1) are not needed but are useful in the
c          matrix transpose when we return (see send_ztox).
c          On exit p is defined at all [izs-1:ize+1].
c
      use pars
      use fields
      use fftwk
      use con_data
      use con_stats
      real, intent(in) :: vertical_weight(0:nnz)
      real pfft(nny,jxs:jxe,izs-1:ize+1)
      real pt(0:nnz+1,jxs:jxe,jys:jye)
      real ptopfft(nny,jxs:jxe,1:2)
      real psum(1:nnz)
      include 'mpif.h'
      integer istatus(mpi_status_size)
c
c ------------ Fourier analyze the right hand side
c              at all iz = izs,ize. results are in pfft
c
c
      call fft2d_mpi(p(1,iys,izs),pfft(1,jxs,izs),trigx(1,1),trigc,
     +           nnx,nny,jxs,jxe,jx_s,jx_e,iys,iye,iy_s,iy_e,
     +           izs,ize,myid,ncpu_s,numprocs,-2)
c
c ------------ Fourier analyze the radiation bc arrays
c
      if(ibcu .eq. 1) then
        call fft2d_mpi(ptop(1,iys,1),ptopfft(1,jxs,1),
     +           trigx(1,1),trigc,
     +           nnx,nny,jxs,jxe,jx_s,jx_e,iys,iye,iy_s,iy_e,
     +           1,2,myid,ncpu_s,numprocs,-2)
      endif
c
c ---------- transpose first and last index of array
c            the order of pfft is (y,x,z)
c
      call xtoz_trans(pfft,pt,nny,nnz,jys,jye,jy_s,jy_e,
     +                jxs,jxe,izs,ize,iz_s,iz_e,myid,ncpu_s,
     +                numprocs)
      call solve_trid(pt,ptopfft,vertical_weight)
c
c ------------- transpose back
c
      call ztox_trans(pt,pfft,nny,nnz,jys,jye,jy_s,jy_e,
     +                jxs,jxe,izs,ize,iz_s,iz_e,myid,ncpu_s,
     +                numprocs)
c
      iz_ee = ize+1
      if(ise .eq. numprocs-1) then
         iz_ee = ize
      endif
c
c --------- inverse fft at all iz=izs,iz_ee to get p
c           see z indices
c
      call fft2d_mpi(p(1,iys,izs),pfft(1,jxs,izs),trigx(1,1),trigc,
     +           nnx,nny,jxs,jxe,jx_s,jx_e,iys,iye,iy_s,iy_e,
     +           izs,iz_ee,myid,ncpu_s,numprocs,2)
c
c -------- partial sums for pressure
c
      do iz=1,nnz
         psum(iz) = 0.0
      enddo
      do iz=izs,ize
         do iy=iys,iye
         do ix=1,nnx
            psum(iz) = psum(iz) + p(ix,iy,iz)
         enddo
         enddo
         psum(iz) = psum(iz)*fnxy
      enddo
      call mpi_sum_z(psum,i_root,myid,nnz,1)
c
      do iz=izs,iz_ee
c        psum(iz) = -psum(iz) + engz(iz) + c23*engsbz(iz)
         do iy=iys,iye
         do ix=1,nnx
            p(ix,iy,iz) = p(ix,iy,iz) - psum(iz)
         enddo
         enddo
      enddo
c
      return
      end

      subroutine solve_trid(pt,ptop,vertical_weight)
c
c --------- tridiagonal solver. odd order for ptop, ptop2
c           because of 2d-fft
c
      use pars
      use con_data
      use con_stats
c
      real, intent(in) :: vertical_weight(0:nnz)
      real ptop(nny,jxs:jxe,1:2)
      real pt(0:nnz+1,jxs:jxe,jys:jye)
      real aa(nnz,jxs:jxe),bb(nnz,jxs:jxe),
     +     dd(nnz,jxs:jxe),rh(nnz,jxs:jxe)
      real fac_u(nnz), fac_l(nnz), fac_a(nnz)
c
      do iz=1,nnz
         fac_u(iz) = vertical_weight(iz)/(dzw(iz)*dzu(iz+1))
         fac_l(iz) = vertical_weight(iz-1)/(dzw(iz)*dzu(iz))
         fac_a(iz) = fac_l(iz) + fac_u(iz)
      enddo
c
      do kp=jys,jye
         do lp=jxs,jxe
         do iz=2,nnz-1
            bb(iz,lp)  = fac_l(iz)
            aa(iz,lp)  = fac_u(iz)
            dd(iz,lp)  = -xks(lp,kp)*avg_j(iz) - fac_a(iz)
            rh(iz,lp)  = pt(iz,lp,kp)
         enddo
         enddo
c
c --------------- lower boundary, fill exterior pressure (not used)
c
         do lp=jxs,jxe
            bb(1,lp)  = 1.0
            aa(1,lp)  = fac_u(1)
            dd(1,lp)  = -xks(lp,kp)*avg_j(1) - fac_u(1)
            rh(1,lp)  = pt(1,lp,kp)
            pt(0,lp,kp) = 0.0
         enddo
c
c --------------- upper boundary, fill exterior pressure (not used)
c
         if(ibcu .eq. 1) then
            do lp=jxs,jxe
              bb(nnz,lp) = 0.0
              aa(nnz,lp) = 0.0
              dd(nnz,lp) = 1.0
              rh(nnz,lp) = ptop(kp,lp,1)*wavexy(lp,kp) + ptop(kp,lp,2)
              pt(nnz+1,lp,kp) = 0.0
            enddo
         else
            do lp=jxs,jxe
               bb(nnz,lp) = fac_l(nnz)
               aa(nnz,lp) = 1.0
               dd(nnz,lp) = -xks(lp,kp)*avg_j(nnz) - fac_l(nnz)
               rh(nnz,lp) = pt(nnz,lp,kp)
               pt(nnz+1,lp,kp) = 0.0
            enddo
         endif
c
c ---------------- special situation for zeroth mode
c                  makes mean pressure = 0
c
         if(kp .eq. 1 .and. jxs .eq. 1) then
           do iz=1,nnz
              dd(iz,1) = 1.0
              rh(iz,1) = 0.0
              aa(iz,1) = 0.0
              bb(iz,1) = 0.0
              dd(iz,2) = 1.0
              rh(iz,2) = 0.0
              aa(iz,2) = 0.0
              bb(iz,2) = 0.0
           enddo
         endif
c
c --------------- solve system
c
         call tridv(bb,dd,aa,rh,nnz,jxs,jxe)
         do lp=jxs,jxe
         do iz=1,nnz
            pt(iz,lp,kp) = rh(iz,lp)
         enddo
         enddo
      enddo
c
      return
      end

      subroutine trids(b,d,a,r,n)
c
c --- tridiagonal matrix solver with single vector
c
c --- input:   n   size of a,b,d and r
c              b   below diagonal elements (b(1) not used)
c              d   diagonal elements
c              a   above diagonal elements (a(n) not used)
c              r   right hand side
c
c --- output:  r   solution vector
c
      real b(n), d(n), a(n), r(n)
c
      if(n .le. 1 ) then
        r(1) = r(1)/d(1)
         go to 999
      endif
      d(1) = 1.0/d(1)
      do i=2,n
         fac = b(i)*d(i-1)
         d(i) = 1.0/(d(i) - fac*a(i-1))
         r(i) = r(i) - fac*r(i-1)
      enddo
      r(n) = r(n)*d(n)
      do i=n-1,1,-1
         r(i) = d(i)*(r(i) - a(i)*r(i+1))
      enddo
  999 continue
c
      return
      end

      subroutine tridv(b,d,a,r,n,j1,j2)
c
c --- tridiagonal matrix solver with multiple vectors
c     (note j and i loops are reversed from cray version)
c
c --- input:   n   size of a,b,d and r
c              b   below diagonal elements (b(1) not used)
c              d   diagonal elements
c              a   above diagonal elements (a(n) not used)
c              r   right hand side
c              j1:j2  range of input vectors
c
c --- output:  r   solution vector
c
      real b(n,j1:j2), d(n,j1:j2), a(n,j1:j2), r(n,j1:j2)
c
      if(n .le. 1 ) then
         do j=j1,j2
            r(1,j) = r(1,j)/d(1,j)
         enddo
         go to 999
      endif
      do j=j1,j2
         d(1,j) = 1.0/d(1,j)
      enddo
      do j=j1,j2
      do i=2,n
         fac = b(i,j)*d(i-1,j)
         d(i,j) = 1.0/(d(i,j) - fac*a(i-1,j))
         r(i,j) = r(i,j) - fac*r(i-1,j)
      enddo
      enddo
      do j=j1,j2
         r(n,j) = r(n,j)*d(n,j)
      enddo
      do j=j1,j2
      do i=n-1,1,-1
         r(i,j) = d(i,j)*(r(i,j) - a(i,j)*r(i+1,j))
      enddo
      enddo
  999 continue
c
      return
      end

      subroutine get_derv
c
c ------- get ux,uy,vx,vy at all z for this node
c         using parallel fft. can be improved (?)
c         by using exchange to send derivatives
c
      use pars
      use fields
      use fftwk
      use con_data
      use con_stats
c
      iz_ss = izs-1
      iz_ee = ize+1
      if(iss .eq. 0) then
         iz_ss = izs
      endif
      if(ise .eq. numprocs-1) then
         iz_ee = ize
      endif
c
c ------- make sure <w> = 0
c
      do iz=izs-1,ize+1
         w_sum = 0.0
         do iy=iys,iye
         do ix=1,nnx
            w_sum = w_sum + w(ix,iy,iz)
         enddo
         enddo
         w_sum = w_sum*fnxy
         call mpi_sum_xy(w_sum,myid,iss,ise,1)
         do iy=iys,iye
         do ix=1,nnx
            w(ix,iy,iz) = w(ix,iy,iz) - w_sum
         enddo
         enddo
      enddo
c
      do iz=izs-1,ize+1
         do iy=iys,iye
         do ix=1,nnx
            ux(ix,iy,iz) = u(ix,iy,iz)
            vx(ix,iy,iz) = v(ix,iy,iz)
            wx(ix,iy,iz) = w(ix,iy,iz)
            uy(ix,iy,iz) = u(ix,iy,iz)
            vy(ix,iy,iz) = v(ix,iy,iz)
            wy(ix,iy,iz) = w(ix,iy,iz)
         enddo
         enddo
c        endif
         call xderivp(ux(1,iys,iz),trigx(1,1),xk(1),
     +                 nnx,iys,iye)
         call xderivp(vx(1,iys,iz),trigx(1,1),xk(1),
     +                 nnx,iys,iye)
         call xderivp(wx(1,iys,iz),trigx(1,1),xk(1),
     +                 nnx,iys,iye)
      enddo
c
c ---------- get y derivatives for (u,v,w)
c
      call yd_mpi(uy(1,iys,izs-1),trigx(1,2),yk(1),
     +           nnx,nny,ixs,ixe,ix_s,ix_e,
     +           iys,iye,iy_s,iy_e,izs-1,ize+1,myid,ncpu_s,numprocs)
      call yd_mpi(vy(1,iys,izs-1),trigx(1,2),yk(1),
     +           nnx,nny,ixs,ixe,ix_s,ix_e,
     +           iys,iye,iy_s,iy_e,izs-1,ize+1,myid,ncpu_s,numprocs)
      call yd_mpi(wy(1,iys,izs-1),trigx(1,2),yk(1),
     +           nnx,nny,ixs,ixe,ix_s,ix_e,
     +           iys,iye,iy_s,iy_e,izs-1,ize+1,myid,ncpu_s,numprocs)
c
      return
      end

      subroutine chk_div
c
      use pars
      use fields
      use fftwk
      use con_data
      use con_stats
      real fnt1(nnx,iys:iye,izs:ize+1), fnt2(nnx,iys:iye)
      real div_c(nnz)
c
      do iz=1,nnz
         div_c(iz) = 0.0
      enddo
        do k=izs,ize
           do j=iys,iye
           do i=1,nnx
              fnt1(i,j,k) = vf(i,j,k)
           enddo
           enddo
        enddo
        call yd_mpi(fnt1(1,iys,izs),trigx(1,2),yk(1),
     +              nnx,nny,ixs,ixe,ix_s,ix_e,
     +              iys,iye,iy_s,iy_e,izs,ize,myid,ncpu_s,numprocs)
        do k=izs,ize
           do j=iys,iye
           do i=1,nnx
              fnt2(i,j) = uf(i,j,k)
           enddo
           enddo
           call xderivp(fnt2(1,iys),trigx(1,1),xk(1),nnx,iys,iye)
           km1 = k - 1
           do j=iys,iye
           do i=1,nnx
              div_c(k) = div_c(k) +
     +                  (fnt2(i,j) + fnt1(i,j,k) +
     +                  (wf(i,j,k) - wf(i,j,km1))*dzw_i(k))**2
           enddo
           enddo
           div_c(k) = div_c(k)*fnxy
        enddo
        call mpi_sum_z(div_c(1),i_root,myid,nnz,1)
c
      if(l_debug) write(nprt,9010) (k, div_c(k),k=izs,ize)
 9010 format(' 9010: debug chk div',/,
     +       ' k ',5x,' div ',/,(i5,e20.10))
c
      return
      end

      subroutine chk_flux
c
c ------------ get statistics.
c              fluxes that appear in transformed equations
c              are based on (UF,VF,WF-Z_t) located at cell centers
c              and upper cell face.
c
c              f_avg = [\int \int f * fac dx dy]/area
c              fac   = [sqrt(zeta_x^2 + zeta_y^2 + zeta_z^2]/J
c
      use pars
      use fields
      use con_data
      use con_stats
      include 'mpif.h'
      integer istatus(mpi_status_size)
c
c ------- indices for indexing array stat(.,.)
c         js = number of non-scalar stats
c         ns = number of scalar stats
c
      parameter(js = 17, ns = 6, nstat = js + ns*nscl)
      real stat(1:nnz,nstat), buf(4), wf_sum(nnz)
c
c -------- stat(.,1) = u*u = ups
c          stat(.,2) = v*v = vps
c          stat(.,3) = w*w = wps
c          stat(.,4) = w**3 = wcube
c          stat(.,5) = w**4 = wfour
c          stat(.,6) = resolved tke at zu = englez
c          stat(.,7) = sgs e at zu = engsbz
c          stat(.,8) = sgs e at zu = eavg
c          stat(.,9) = resolved uw_f at zw = uwle
c          stat(.,10) = resolved vw_f at zw = vwle
c          stat(.,11) = resolved uw at zu = uwcle
c          stat(.,12) = resolved vw at zu = vwcle
c          stat(.,13) = form drag in x direction at zu
c          stat(.,14) = form drag in y direction at zu
c          stat(.,15) = x form drag at zu correlated with surface [p(z)*z_xi(1)]
c          stat(.,16) = y form drag at zu correlated with surface [p(z)*z_eta(1)]
c          stat(.,17) = resolved w*w_f flux at zw = wwle
c          stat(.,m1) = resolved scalar flux w_ft at zw = wtle
c          stat(.,m2) = resolved scalar flux u_ft at zu = utle
c          stat(.,m3) = resolved scalar flux v_ft at zu = vtle
c          stat(.,m4) = scalar t*t at zu = tps
c          stat(.,m5) = scalar t*t*t at zu = tcube
c          stat(.,m6) = resolved scalar flux wct at zu = wctle
c
c --------- use a trick with mpi reduce over all z to get averages
c           by setting stat array = 0 for all z on each process
c
      do i=1,nstat
      do k=1,nnz
         stat(k,i) = 0.0
      enddo
      enddo
c
c -------- indices for scalars
c
      m1 = js
      m2 = js + nscl
      m3 = js + 2*nscl
      m4 = js + 3*nscl
      m5 = js + 4*nscl
      m6 = js + 5*nscl
c
      sgn = 1.0
      if(iocean .eq. 1 .and. iupwnd .eq. 1) sgn = -1.0
c
      do k=1,nnz
         wf_sum(k) = 0.0
      enddo
      do k=izs,ize
      do j=iys,iye
      do i=1,nnx
         wf_sum(k) = wf_sum(k) + wf(i,j,k)
      enddo
      enddo
      enddo
      call mpi_sum_z(wf_sum(1),i_root,myid,nnz,1)
c
      do k=izs,ize
c
      kp2 = k + 2
      kp1 = k + 1
      km1 = k - 1
c
c ------- simple average along coordinate lines
c
      do j=iys,iye
      do i=1,nnx
         stat(k,1) = stat(k,1) + (u(i,j,k) - uxym(k))**2
         stat(k,2) = stat(k,2) + (v(i,j,k) - vxym(k))**2
         stat(k,3) = stat(k,3) + (w(i,j,k) - wxym(k))**2
         stat(k,4) = stat(k,4) + (w(i,j,k) - wxym(k))**3
         stat(k,5) = stat(k,5) + (w(i,j,k) - wxym(k))**4
         stat(k,6) = stat(k,6) +
     +                ((w(i,j,k)- wxym(k))**2 +
     +                 (u(i,j,k)- uxym(k))**2 +
     +                 (v(i,j,k)- vxym(k))**2)*0.5
c
         stat(k,7) = stat(k,7) + e(i,j,k)
         stat(k,8) = stat(k,8) + e(i,j,k)
c        stat(k,9) = stat(k,9) + 0.5*wf(i,j,k)*
c    +               (u(i,j,k)-uxym(k) + u(i,j,kp1) - uxym(kp1))
c        stat(k,10) = stat(k,10) + 0.5*wf(i,j,k)*
c    +               (v(i,j,k)-vxym(k) + v(i,j,kp1) - vxym(kp1))
c
         u_avg_u = (u(i,j,k)-uxym(k))*weitm(k) +
     +             (u(i,j,kp1)-uxym(kp1))*weit(k)
         stat(k,9) = stat(k,9) + (wf(i,j,k) - wf_sum(k))*u_avg_u
c
         v_avg_u = (v(i,j,k)-vxym(k))*weitm(k) +
     +             (v(i,j,kp1)-vxym(kp1))*weit(k)
         stat(k,10) = stat(k,10) + (wf(i,j,k) - wf_sum(k))*v_avg_u
c
         stat(k,11) = stat(k,11) + (w(i,j,k)-wxym(k))*
     +                           (u(i,j,k)-uxym(k))
         stat(k,12) = stat(k,12) + (w(i,j,k)-wxym(k))*
     +                             (v(i,j,k)-vxym(k))
c
c --------- get drag [p(z)*z_xi(z), p(z)*z_eta(z)]
c
         stat(k,13) = stat(k,13) + p(i,j,k)*gm(i,j,k,1)*gm(i,j,k,2)
         stat(k,14) = stat(k,14) + p(i,j,k)*gm(i,j,k,1)*gm(i,j,k,3)
c
c --------- get drag [p(z)*z_xi(1), p(z)*z_eta(1)]
c
         stat(k,15) = stat(k,15) + p(i,j,k)*gms(i,j,1)*gms(i,j,2)
         stat(k,16) = stat(k,16) + p(i,j,k)*gms(i,j,1)*gms(i,j,3)
c
         stat(k,17) = stat(k,17) + 0.5*wf(i,j,k)*
     +               (w(i,j,k)-wxym(k) + w(i,j,kp1) - wxym(kp1))
      enddo
      enddo
c
c ------------ get scalar resolved fluxes and variances
c
      do l=1,nscl
         if(iupwnd .ne. 1 .or. k .eq. nnz) then
            do j=iys,iye
            do i=1,nnx
               stat(k,m1+l)=stat(k,m1+l) +
     +               0.5*wf(i,j,k)*
     +          (t(i,j,l,k)-txym(k,l) + t(i,j,l,kp1) - txym(kp1,l))
            enddo
            enddo
         else
c
c ------------------- monotone fluxes
c
           do j=iys,iye
           do i=1,nnx
              wflx = wf(i,j,k)
              stat(k,m1+l) = stat(k,m1+l) +
     +    amax1(sgn*wflx,0.)*(t(i,j,l,k) +
     + rlim(t(i,j,l,kp1),t(i,j,l,k),t(i,j,l,km1))) +
     +    amin1(sgn*wflx,0.)*(t(i,j,l,kp1) +
     + rlim(t(i,j,l,k),t(i,j,l,kp1),t(i,j,l,kp2)))
           enddo
           enddo
         endif
         stat(k,m1+l)= sgn*stat(k,m1+l)
c
           do j=iys,iye
           do i=1,nnx
              stat(k,m6+l) = stat(k,m6+l) +
     +                       (w(i,j,k) - wxym(k))*
     +                       (t(i,j,l,k)-txym(k,l))
           enddo
           enddo
c
c ------------ get horizontal scalar resolved fluxes
c
         do j=iys,iye
         do i=1,nnx
            stat(k,m2+l) = stat(k,m2+l)+
     +               uf(i,j,k)*(t(i,j,l,k)-txym(k,l))
            stat(k,m3+l) = stat(k,m3+l)+
     +               vf(i,j,k)*(t(i,j,l,k)-txym(k,l))
         enddo
         enddo
c
c ------------------- scalar variances & higher moments
c
         do j=iys,iye
         do i=1,nnx
            stat(k,m4+l) = stat(k,m4+l) +
     +                (t(i,j,l,k) - txym(k,l))**2
            stat(k,m5+l) = stat(k,m5+l) +
     +                (t(i,j,l,k) - txym(k,l))**3
         enddo
         enddo
c
c ------ end scalar loop
c
      enddo
c
c ------ end z loop
c
      enddo
c
c -------- add partial sums and send it to all
c
      call mpi_sum_z(stat(1,1),i_root,myid,nnz*nstat,1)
c
      return
      end

      subroutine get_means(istage)
c
c ------------ get means for all variables
c              for use in iso, surfvis, comp1, tke_stats.
c              simple average along coordinate lines
c
      use pars
      use fields
      use fftwk
      use con_data
      use con_stats
      real fnt1(nnx,iys:iye,izs:ize+1), fnt2(nnx,iys:iye)
c
      do iz=0,nnz+1
         u_mn(iz)   = 0.0
         v_mn(iz)   = 0.0
         w_mn(iz)   = 0.0
         engz(iz)   = 0.0
         engsbz(iz) = 0.0
         divz(iz)   = 0.0
         pxym(iz)   = 0.0
      enddo
      do iscl=1,nscl
         do iz=0,nnz+1
            t_mn(iz,iscl) = 0.0
         enddo
      enddo
      iz_ee = ize
      if(ize .eq. nnz) iz_ee = nnzp1
      do iz=izs,iz_ee
         do iy=iys,iye
         do ix=1,nnx
            u_mn(iz) = u_mn(iz) + u(ix,iy,iz)
            v_mn(iz) = v_mn(iz) + v(ix,iy,iz)
            w_mn(iz) = w_mn(iz) + w(ix,iy,iz)
         enddo
         enddo
         u_mn(iz) = u_mn(iz)*fnxy
         v_mn(iz) = v_mn(iz)*fnxy
         w_mn(iz) = w_mn(iz)*fnxy
         do iscl=1,nscl
            t_mn(iz,iscl) = 0.0
            do iy=iys,iye
            do ix=1,nnx
               t_mn(iz,iscl) = t_mn(iz,iscl) + t(ix,iy,iscl,iz)
            enddo
            enddo
            t_mn(iz,iscl) = t_mn(iz,iscl)*fnxy
         enddo
      enddo
      call mpi_sum_z(u_mn(1),i_root,myid,nnzp1,1)
      call mpi_sum_z(v_mn(1),i_root,myid,nnzp1,1)
      call mpi_sum_z(w_mn(1),i_root,myid,nnzp1,1)
      do iscl=1,nscl
         call mpi_sum_z(t_mn(1,iscl),i_root,myid,nnzp1,1)
      enddo
c
c -------- set e to minimum value
c
      do iz=izs-1,ize+1
         do iy=iys,iye
         do ix=1,nnx
            e(ix,iy,iz) = amax1(e(ix,iy,iz ),sml_eg)
         enddo
         enddo
      enddo
c
c ------- get terms which contribute to mean pressure
c         careful with the sum, get the mean p_star pressure
c         CHECK if rotational form of the equations correct pxym see flat code
c
      do iz=izs,ize
         izm1 = iz - 1
         do iy=iys,iye
         do ix=1,nnx
            q_temp     =  0.5*(u(ix,iy,iz)**2 +
     +                         v(ix,iy,iz)**2 +
     +                         w(ix,iy,iz)**2)
            engz(iz)   = engz(iz) + q_temp
            engsbz(iz) = engsbz(iz) + e(ix,iy,iz)
            pxym(iz)   = pxym(iz) + (p(ix,iy,iz) - c23*e(ix,iy,iz))
         enddo
         enddo
         engz(iz)   = engz(iz)*fnxy
         engsbz(iz) = engsbz(iz)*fnxy
         pxym(iz)   = pxym(iz)*fnxy
      enddo
      call mpi_sum_z(engz(1),i_root,myid,nnzp1,1)
      call mpi_sum_z(engsbz(1),i_root,myid,nnzp1,1)
      call mpi_sum_z(pxym(1),i_root,myid,nnz,1)
c
c ------------ save means and divergence for printout and compmn
c              all cpus have means over all z
c
c     if(istage .eq. 1) then
c
        do k=izs,ize
           do j=iys,iye
           do i=1,nnx
              fnt1(i,j,k) = vf(i,j,k)
           enddo
           enddo
        enddo
        call yd_mpi(fnt1(1,iys,izs),trigx(1,2),yk(1),
     +              nnx,nny,ixs,ixe,ix_s,ix_e,
     +              iys,iye,iy_s,iy_e,izs,ize,myid,ncpu_s,numprocs)
        do k=izs,ize
           do j=iys,iye
           do i=1,nnx
              fnt2(i,j) = uf(i,j,k)
           enddo
           enddo
           call xderivp(fnt2(1,iys),trigx(1,1),xk(1),nnx,iys,iye)
           km1 = k - 1
           do j=iys,iye
           do i=1,nnx
              divz(k) = divz(k) +
     +                  (fnt2(i,j) + fnt1(i,j,k) +
     +                  (wf(i,j,k) - wf(i,j,km1))*dzw_i(k))**2
           enddo
           enddo
           divz(k) = divz(k)*fnxy
        enddo
        call mpi_sum_z(divz(1),i_root,myid,nnz,1)
c
        do iz=1,nnz+1
           uxym(iz) = u_mn(iz)
           vxym(iz) = v_mn(iz)
           wxym(iz) = w_mn(iz)
        enddo
        do iscl=1,nscl
           do iz=1,nnz
              txym(iz,iscl) = t_mn(iz,iscl)
           enddo
        enddo
c
c     endif
c
      return
      end

      subroutine xderivp(ax,trigx,xk,nnx,iys,iye)
c
c -------- choose fft routine to use
c
      use pars, only : i_fft
c
      if(i_fft == 1) then
         call xd_fftw(ax,xk,nnx,iys,iye)
      else
         call xd_pack(ax,trigx,xk,nnx,iys,iye)
      endif
c
      return
      end

      subroutine xd_pack(ax,trigx,xk,nnx,iys,iye)
c
c -------- get multiple x derivatives using fftpack routines
c          use fftpack storage a0, (a1,b1), (a2,b2),...,an
c          assumes that first wavenumber xk(1) = 0.0
c
c          assumes that wavenumbers are normalized by number of points
c
      real xk(nnx), trigx(2*nnx+15), ax(nnx,iys:iye)
c
c     fn = 1.0/float(nnx)
      do iy=iys,iye
         call rfftf(nnx,ax(1,iy),trigx)
         ii = 1
         ax(1,iy) = 0.0
         ax(nnx,iy) = 0.0
         do ix=2,nnx-1,2
            ii          = ii + 1
            temp        = ax(ix,iy)
            ax(ix,iy)   = -xk(ii)*ax(ix+1,iy)
            ax(ix+1,iy) = xk(ii)*temp
         enddo
         call rfftb(nnx,ax(1,iy),trigx)
      enddo
c
      return
      end

      subroutine xd_fftw(ax,xk,nnx,iys,iye)
c
c -------- get multiple x derivatives using fftw routines
c
      use fftw_wrk
      real xk(nnx), ax(nnx,iys:iye)
c
c     fn = 1.0/float(nnx)
      do iy=iys,iye
         do i=1,nnx
            x_in(i) = ax(i,iy)
         enddo
         call dfftw_execute_dft_r2c(pln_xf, x_in, x_out)
         ii           = 1
         x_out(1)     = 0.0
         x_out(2)     = 0.0
         do i=3,nnx-1,2
            ii         = ii + 1
            temp       = x_out(i)
            x_out(i)   = -xk(ii)*x_out(i+1)
            x_out(i+1) = xk(ii)*temp
         enddo
         x_out(nnx+1) = 0.0
         x_out(nnx+2) = 0.0
         call dfftw_execute_dft_c2r(pln_xb, x_out, x_out)
         do i=1,nnx
            ax(i,iy) = x_out(i)
         enddo
      enddo
c
      return
      end

      subroutine fft2d_mpi(ax,at,trigx,trigc,nx,ny,
     +           jxs,jxe,jx_s,jx_e,iys,iye,iy_s,iy_e,
     +           iz1,iz2,myid,ncpu,np,isgn)
c
c ---------- choose fft to use
c
      use pars, only : i_fft
c
      if(i_fft == 1) then
         call fft2d_mpi_fftw(ax,at,nx,ny,
     +           jxs,jxe,jx_s,jx_e,iys,iye,iy_s,iy_e,
     +           iz1,iz2,myid,ncpu,np,isgn)
      else
         call fft2d_mpi_pack(ax,at,trigx,trigc,nx,ny,
     +           jxs,jxe,jx_s,jx_e,iys,iye,iy_s,iy_e,
     +           iz1,iz2,myid,ncpu,np,isgn)
      endif
c
      return
      end

      subroutine fft2d_cmplx_mpi(ax,at,trigx,trigc,nx,nx2,ny,
     +           i2xs,i2xe,i2x_s,i2x_e,iys,iye,iy_s,iy_e,
     +           iz1,iz2,myid,ncpu,np)
c
c ---------- choose fft to use
c
      use pars, only : i_fft
c
      if(i_fft == 1) then
         call fft2d_cmplx_fftw(ax,at,nx,nx2,ny,
     +           i2xs,i2xe,i2x_s,i2x_e,iys,iye,iy_s,iy_e,
     +           iz1,iz2,myid,ncpu,np)
      else
         call fft2d_cmplx_pack(ax,at,trigx,trigc,nx,nx2,ny,
     +           i2xs,i2xe,i2x_s,i2x_e,iys,iye,iy_s,iy_e,
     +           iz1,iz2,myid,ncpu,np)
      endif
c
      return
      end

      subroutine fft2d_mpi_pack(ax,at,trigx,trigc,nx,ny,
     +           jxs,jxe,jx_s,jx_e,iys,iye,iy_s,iy_e,
     +           iz1,iz2,myid,ncpu,np,isgn)
c
c -------- get 2d fft using fftpack routines and parallel mpi
c          use fftpack storage a0, (a1,b1), (a2,b2),...,
c
c         isgn = -1 do forward transform, get coefficients
c                   incoming array is ax(nx+2,iys:iye,iz1:iz2)
c                   outgoing array is ax(nx+2,iys:iye,iz1:iz2)
c
c         isgn = -2 do forward transform, get coefficients
c                   incoming array is ax(nx+2,iys:iye,iz1:iz2)
c                   outgoing array is at(ny,jxs:jxe,iz1:iz2)
c
c         isgn =  1 do inverse transform, move to physical space
c                   incoming array is ax(nx+2,iys:iye,iz1:iz2)
c                   outgoing array is ax(nx+2,iys:iye,iz1:iz2)
c
c         isgn =  2 do inverse transform, move to physical space
c                   incoming array is at(ny,jxs:jxe,iz1:iz2)
c                   outgoing array is ax(nx+2,iys:iye,iz1:iz2)
c
      real ax(nx+2,iys:iye,iz1:iz2), at(ny,jxs:jxe,iz1:iz2),
     +     trigx(2*nx+15), trigc(4*ny+15),
     +     a2d(2,ny), a_wrk(nx)
      integer jx_s(0:np-1), jx_e(0:np-1),
     +        iy_s(0:np-1), iy_e(0:np-1)
c
      nxp2 = nx + 2
      if(isgn .lt. 0) then
         fn   = 1.0/(float(nx)*float(ny))
c
c ------ 1d fft in x over [iys,iye] for all z
c
         do iz=iz1,iz2
            do iy=iys,iye
               do ix=1,nx
                  a_wrk(ix) = ax(ix,iy,iz)*fn
               enddo
               call rfftf(nx,a_wrk(1),trigx(1))
               ax(1,iy,iz) = a_wrk(1)
               ax(2,iy,iz) = 0.0
               do ix=2,nx
                  ax(ix+1,iy,iz) = a_wrk(ix)
               enddo
               ax(nx+2,iy,iz) = 0.0
            enddo
         enddo
         call xtoy_trans(ax,at,nxp2,ny,jxs,jxe,jx_s,jx_e,
     +        iys,iye,iy_s,iy_e,iz1,iz2,myid,ncpu,np)
c
c ------ 1d fft in y over [jxs,jxe] for all z
c
         do iz=iz1,iz2
            do ix=jxs,jxe,2
               do iy=1,ny
                  a2d(1,iy) = at(iy,ix,iz)
                  a2d(2,iy) = at(iy,ix+1,iz)
               enddo
               call cfftf(ny,a2d(1,1),trigc(1))
               do iy=1,ny
                  at(iy,ix,iz)   = a2d(1,iy)
                  at(iy,ix+1,iz) = a2d(2,iy)
               enddo
            enddo
         enddo
c
c ---- decide whether to transpose back or leave as is
c
         if(isgn .eq. -1) then
            call ytox_trans(at,ax,nxp2,ny,jxs,jxe,jx_s,jx_e,
     +           iys,iye,iy_s,iy_e,iz1,iz2,myid,ncpu,np)
         endif
c
      else
c
c ---- decide whether to first transpose or leave as is
c
         if(isgn .eq. 1) then
            call xtoy_trans(ax,at,nxp2,ny,jxs,jxe,jx_s,jx_e,
     +           iys,iye,iy_s,iy_e,iz1,iz2,myid,ncpu,np)
         endif
c
c ------ 1d fft in y over [jxs,jxe] for all z
c
         do iz=iz1,iz2
            do ix=jxs,jxe,2
               do iy=1,ny
                  a2d(1,iy) = at(iy,ix,iz)
                  a2d(2,iy) = at(iy,ix+1,iz)
               enddo
               call cfftb(ny,a2d(1,1),trigc(1))
               do iy=1,ny
                  at(iy,ix,iz)   = a2d(1,iy)
                  at(iy,ix+1,iz) = a2d(2,iy)
               enddo
            enddo
         enddo
         call ytox_trans(at,ax,nxp2,ny,jxs,jxe,jx_s,jx_e,
     +        iys,iye,iy_s,iy_e,iz1,iz2,myid,ncpu,np)
c
c ------  1d fft in x over [iys,iye] for all z
c
         do iz=iz1,iz2
            do iy=iys,iye
               a_wrk(1) = ax(1,iy,iz)
               do ix=2,nx
                  a_wrk(ix) = ax(ix+1,iy,iz)
               enddo
               call rfftb(nx,a_wrk(1),trigx(1))
               do ix=1,nx
                  ax(ix,iy,iz) = a_wrk(ix)
               enddo
            enddo
         enddo
      endif
c
      return
      end

      subroutine fft2d_mpi_fftw(ax,at,nx,ny,
     +           jxs,jxe,jx_s,jx_e,iys,iye,iy_s,iy_e,
     +           iz1,iz2,myid,ncpu,np,isgn)
c
c -------- get 2d fft using fftw routines and parallel mpi
c
c         isgn = -1 do forward transform, get coefficients
c                   incoming array is ax(nx+2,iys:iye,iz1:iz2)
c                   outgoing array is ax(nx+2,iys:iye,iz1:iz2)
c
c         isgn = -2 do forward transform, get coefficients
c                   incoming array is ax(nx+2,iys:iye,iz1:iz2)
c                   outgoing array is at(ny,jxs:jxe,iz1:iz2)
c
c         isgn =  1 do inverse transform, move to physical space
c                   incoming array is ax(nx+2,iys:iye,iz1:iz2)
c                   outgoing array is ax(nx+2,iys:iye,iz1:iz2)
c
c         isgn =  2 do inverse transform, move to physical space
c                   incoming array is at(ny,jxs:jxe,iz1:iz2)
c                   outgoing array is ax(nx+2,iys:iye,iz1:iz2)
c
      use fftw_wrk
c
      real ax(nx+2,iys:iye,iz1:iz2), at(ny,jxs:jxe,iz1:iz2)
      integer jx_s(0:np-1), jx_e(0:np-1),
     +        iy_s(0:np-1), iy_e(0:np-1)
c
      nxp2 = nx + 2
      if(isgn .lt. 0) then
         fn   = 1.0/(float(nx)*float(ny))
c
c ------ 1d fft in x over [iys,iye] for all z
c
         do iz=iz1,iz2
            do j=iys,iye
               do i=1,nx
                  x_in(i)  = ax(i,j,iz)*fn
               enddo
               call dfftw_execute_dft_r2c(pln_xf, x_in, x_out)
               do i=1,nxp2
                  ax(i,j,iz) = x_out(i)
               enddo
            enddo
         enddo
         call xtoy_trans(ax,at,nxp2,ny,jxs,jxe,jx_s,jx_e,
     +        iys,iye,iy_s,iy_e,iz1,iz2,myid,ncpu,np)
c
c ------ 1d fft in y over [jxs,jxe] for all z
c
         do iz=iz1,iz2
            do ix=jxs,jxe,2
               do iy=1,ny
                  c_in(1,iy) = at(iy,ix,iz)
                  c_in(2,iy) = at(iy,ix+1,iz)
               enddo
               call dfftw_execute_dft(pln_cf, c_in, c_out)
               do iy=1,ny
                  at(iy,ix,iz)   = c_out(1,iy)
                  at(iy,ix+1,iz) = c_out(2,iy)
               enddo
            enddo
         enddo
c
c ---- decide whether to transpose back or leave as is
c
         if(isgn .eq. -1) then
            call ytox_trans(at,ax,nxp2,ny,jxs,jxe,jx_s,jx_e,
     +           iys,iye,iy_s,iy_e,iz1,iz2,myid,ncpu,np)
         endif
c
      else
c
c ---- decide whether to first transpose or leave as is
c
         if(isgn .eq. 1) then
            call xtoy_trans(ax,at,nxp2,ny,jxs,jxe,jx_s,jx_e,
     +           iys,iye,iy_s,iy_e,iz1,iz2,myid,ncpu,np)
         endif
c
c ------ 1d fft in y over [jxs,jxe] for all z
c
         do iz=iz1,iz2
            do ix=jxs,jxe,2
               do iy=1,ny
                  c_in(1,iy) = at(iy,ix,iz)
                  c_in(2,iy) = at(iy,ix+1,iz)
               enddo
               call dfftw_execute_dft(pln_cb, c_in, c_out)
               do iy=1,ny
                  at(iy,ix,iz)   = c_out(1,iy)
                  at(iy,ix+1,iz) = c_out(2,iy)
               enddo
            enddo
         enddo
         call ytox_trans(at,ax,nxp2,ny,jxs,jxe,jx_s,jx_e,
     +        iys,iye,iy_s,iy_e,iz1,iz2,myid,ncpu,np)
c
c ------  1d fft in x over [iys,iye] for all z
c
         do iz=iz1,iz2
            do iy=iys,iye
               do ix=1,nxp2
                  x_out(ix) = ax(ix,iy,iz)
               enddo
               call dfftw_execute_dft_c2r(pln_xb, x_out, x_out)
               do ix=1,nx
                  ax(ix,iy,iz) = x_out(ix)
               enddo
            enddo
         enddo
      endif
c
      return
      end

      subroutine fft2d_cmplx_pack(ax,at,trigx,trigy,nx,nx2,ny,
     +           i2xs,i2xe,i2x_s,i2x_e,iys,iye,iy_s,iy_e,
     +           iz1,iz2,myid,ncpu,np)
c
c -------- get 2d inverse fft using complex fftpack routines
c          move from fourier space to physical space. specifically
c          designed for flow over waves with full complex wave spectrum
c
      real trigx(4*nx+15), trigy(4*ny+15), ax(nx2,iys:iye,iz1:iz2)
      real a2d(2,ny), at(ny,i2xs:i2xe,iz1:iz2)
      integer i2x_s(0:np-1), i2x_e(0:np-1), iy_s(0:np-1), iy_e(0:np-1)
c
c --------- transform in x direction
c
      do k=iz1,iz2
      do j=iys,iye
         call cfftb(nx,ax(1,j,k),trigx(1))
      enddo
      enddo
c
c --------- transform in y direction
c
      call xtoy_trans(ax,at,nx2,ny,i2xs,i2xe,i2x_s,i2x_e,
     +         iys,iye,iy_s,iy_e,iz1,iz2,myid,ncpu,np)
c
      do k=iz1,iz2
      do i=i2xs,i2xe,2
         do j=1,ny
            a2d(1,j) = at(j,i,k)
            a2d(2,j) = at(j,i+1,k)
         enddo
         call cfftb(ny,a2d(1,1),trigy(1))
         do j=1,ny
            at(j,i,k)   = a2d(1,j)
            at(j,i+1,k) = a2d(2,j)
         enddo
      enddo
      enddo
c
      call ytox_trans(at,ax,nx2,ny,i2xs,i2xe,i2x_s,i2x_e,
     +         iys,iye,iy_s,iy_e,iz1,iz2,myid,ncpu,np)
c
c     do iy=1,ny
c        call cfftb(nx,ax(1,1,iy),trigx(1))
c     enddo
c
      return
      end

      subroutine fft2d_cmplx_fftw(ax,at,nx,nx2,ny,
     +           i2xs,i2xe,i2x_s,i2x_e,iys,iye,iy_s,iy_e,
     +           iz1,iz2,myid,ncpu,np)
c
c -------- get 2d inverse fft using complex fftw routines, see plans,
c          move from fourier space to physical space. specifically
c          designed for flow over waves with full complex wave spectrum
c
      use fftw_wrk
c
      real ax(2,nx,iys:iye,iz1:iz2)
      real a2d(2,ny), at(ny,i2xs:i2xe,iz1:iz2)
      integer i2x_s(0:np-1), i2x_e(0:np-1), iy_s(0:np-1), iy_e(0:np-1)
c
c --------- transform in x direction
c
      do k=iz1,iz2
      do j=iys,iye
         do ix=1,nx
            cx_in(1,ix) = ax(1,ix,j,k)
            cx_in(2,ix) = ax(2,ix,j,k)
         enddo
         call dfftw_execute_dft(pln_cxb, cx_in, cx_out)
         do ix=1,nx
            ax(1,ix,j,k) = cx_out(1,ix)
            ax(2,ix,j,k) = cx_out(2,ix)
         enddo
      enddo
      enddo
c
c --------- transform in y direction
c
      call xtoy_trans(ax,at,nx2,ny,i2xs,i2xe,i2x_s,i2x_e,
     +         iys,iye,iy_s,iy_e,iz1,iz2,myid,ncpu,np)
c
      do k=iz1,iz2
      do i=i2xs,i2xe,2
         do j=1,ny
            c_in(1,j) = at(j,i,k)
            c_in(2,j) = at(j,i+1,k)
         enddo
         call dfftw_execute_dft(pln_cb, c_in, c_out)
         do j=1,ny
            at(j,i,k)   = c_out(1,j)
            at(j,i+1,k) = c_out(2,j)
         enddo
      enddo
      enddo
c
      call ytox_trans(at,ax,nx2,ny,i2xs,i2xe,i2x_s,i2x_e,
     +         iys,iye,iy_s,iy_e,iz1,iz2,myid,ncpu,np)
c
      return
      end

      subroutine yderiv(ay,trigy,yk,nnx,nny)
c
c -------- get multiple y derivatives using fftpack routines
c          use fftpack storage a_0, (a1,b1), (a2,b2), ...,
c          assumes that first wavenumber yk(1) = 0.0
c
c          assumes that wavenumbers are normalized by number of points
c
      real yk(nny), trigy(2*nny+15), ay(nnx,nny)
      real a_trans(nny)
c
c     fn = 1.0/float(nny)
      do ix=1,nnx
         do iy=1,nny
            a_trans(iy) = ay(ix,iy)
         enddo
         call rfftf(nny,a_trans(1),trigy)
         ii = 1
         a_trans(1)   = 0.0
         a_trans(nny) = 0.0
         do iy=2,nny-1,2
            ii            = ii + 1
            temp          = a_trans(iy)
            a_trans(iy)   = -yk(ii)*a_trans(iy+1)
            a_trans(iy+1) = yk(ii)*temp
         enddo
         call rfftb(nny,a_trans(1),trigy)
         do iy=1,nny
            ay(ix,iy) = a_trans(iy)
         enddo
      enddo
c
      return
      end

      subroutine yd_mpi(ay,trigy,yk,
     +           nx,ny,ixs,ixe,ix_s,ix_e,
     +           iys,iye,iy_s,iy_e,iz1,iz2,myid,ncpu,np)
c
c -------- choose fft routine to use
c
      use pars, only : i_fft
c
      if(i_fft == 1) then
         call yd_mpi_fftw(ay,yk,nx,ny,ixs,ixe,ix_s,ix_e,
     +                    iys,iye,iy_s,iy_e,iz1,iz2,myid,ncpu,np)
      else
         call yd_mpi_pack(ay,trigy,yk,nx,ny,ixs,ixe,ix_s,ix_e,
     +                    iys,iye,iy_s,iy_e,iz1,iz2,myid,ncpu,np)
      endif
c
      return
      end

      subroutine yd_mpi_pack(ay,trigy,yk,
     +           nx,ny,ixs,ixe,ix_s,ix_e,
     +           iys,iye,iy_s,iy_e,iz1,iz2,myid,ncpu,np)
c
c -------- get multiple y derivatives using fftpack routines and mpi
c          use fftpack storage a_0, (a1,b1), (a2,b2), ...,
c          assumes that first wavenumber yk(1) = 0.0
c          wavenumbers are normalized by number of points, ny
c
      real yk(ny), trigy(2*ny+15), ay(nx,iys:iye,iz1:iz2)
      real ayt(ny,ixs:ixe,iz1:iz2)
c
      integer ix_s(0:np-1), ix_e(0:np-1),
     +        iy_s(0:np-1), iy_e(0:np-1)
c
      call xtoy_trans(ay,ayt,nx,ny,ixs,ixe,ix_s,ix_e,
     +         iys,iye,iy_s,iy_e,iz1,iz2,myid,ncpu,np)
c
c     fn = 1.0/float(nny)
      do iz=iz1,iz2
         do ix=ixs,ixe
            call rfftf(ny,ayt(1,ix,iz),trigy)
            ii = 1
            ayt(1,ix,iz)  = 0.0
            ayt(ny,ix,iz) = 0.0
            do iy=2,ny-1,2
               ii              = ii + 1
               temp            = ayt(iy,ix,iz)
               ayt(iy,ix,iz)   = -yk(ii)*ayt(iy+1,ix,iz)
               ayt(iy+1,ix,iz) = yk(ii)*temp
            enddo
            call rfftb(ny,ayt(1,ix,iz),trigy)
         enddo
      enddo
      call ytox_trans(ayt,ay,nx,ny,ixs,ixe,ix_s,ix_e,
     +         iys,iye,iy_s,iy_e,iz1,iz2,myid,ncpu,np)
c
      return
      end

      subroutine yd_mpi_fftw(ay,yk,
     +           nx,ny,ixs,ixe,ix_s,ix_e,
     +           iys,iye,iy_s,iy_e,iz1,iz2,myid,ncpu,np)
c
c -------- get multiple y derivatives using fftw routines
c
      use fftw_wrk
      real yk(ny), ay(nx,iys:iye,iz1:iz2)
      real ayt(ny,ixs:ixe,iz1:iz2)
c
      integer ix_s(0:np-1), ix_e(0:np-1),
     +        iy_s(0:np-1), iy_e(0:np-1)
c
      call xtoy_trans(ay,ayt,nx,ny,ixs,ixe,ix_s,ix_e,
     +         iys,iye,iy_s,iy_e,iz1,iz2,myid,ncpu,np)
c
c     fn = 1.0/float(nny)
      do iz=iz1,iz2
         do ix=ixs,ixe
            do j=1,ny
               y_in(j) = ayt(j,ix,iz)
            enddo
            call dfftw_execute_dft_r2c(pln_yf, y_in, y_out)
            ii       = 1
            y_out(1) = 0.0
            y_out(2) = 0.0
            do j=3,ny-1,2
               ii         = ii + 1
               temp       = y_out(j)
               y_out(j)   = -yk(ii)*y_out(j+1)
               y_out(j+1) = yk(ii)*temp
            enddo
            y_out(ny+1) = 0.0
            y_out(ny+2) = 0.0
            call dfftw_execute_dft_c2r(pln_yb, y_out, y_out)
            do j=1,ny
               ayt(j,ix,iz) = y_out(j)
            enddo
         enddo
      enddo
      call ytox_trans(ayt,ay,nx,ny,ixs,ixe,ix_s,ix_e,
     +         iys,iye,iy_s,iy_e,iz1,iz2,myid,ncpu,np)
c
      return
      end

      function rlim(d1,d2,d3)
c
c ------------- Cees's kappa=1/3 scheme
c
      r = (d1-d2+1.e-100)/(d2-d3-1.e-100)
      rlim = (d2-d3)*amax1(0.,amin1(r,amin1(1./6.+1./3.*r,1.)))
c
c ------------- Cees's kappa=-1 scheme
c
c     r = (d1-d2+1.e-100)/(d2-d3-1.e-100)
c     rlim = (d2-d3)*amin1(abs(r),0.5)
c
c ------------- first order upwind
c
c     rlim = 0.0
c
c ------------- QUICK scheme
c
c     rlim = -0.25*d2 - 0.125*d3 + 0.375*d1
c
      return
      end

      function ran1(idum)
c
c ----------- stolen from numerical recipes,p. 271
c
      integer idum, ia, im, iq, ir, ntab, ndiv
      real ran1, am, eps, rnmx
      parameter (ia=16807,im=2147483647,am=1.0/im,iq=127773,ir=2836.0,
     +           ntab=32,ndiv=1+(im-1)/ntab,eps=1.2e-07,rnmx=1.0-eps)
      integer j, k, iv(ntab), iy
      save iv, iy
      data iv /ntab*0/, iy /0/
      if(idum .le. 0 .or. iy .eq. 0) then
         idum = max(-idum,1)
         do j=ntab+8,1,-1
            k = idum/iq
            idum = ia*(idum - k*iq) - ir*k
            if(idum .lt. 0) idum = idum + im
            if(j .le. ntab) iv(j) = idum
         enddo
         iy = iv(1)
      endif
      k     = idum/iq
      idum  = ia*(idum - k*iq) - ir*k
      if(idum .lt. 0) idum = idum + im
      j     = 1 + iy/ndiv
      iy    = iv(j)
      iv(j) = idum
      ran1  = min(am*iy, rnmx)
c
      return
      end

      function ranf()
      data inc /1/
      save inc, ix, ia, m, fm
      if(inc.eq.1) then
        inc = 2
        m = 2**20
        fm = float(m)
        ix = 566387
        ia = 2**10 + 3
      endif
      ix = mod(ia*ix,m)
      fx = float(ix)
      ranf = fx/fm
      return
      end

      subroutine stokesv
c
c ----------- get stokes drift velocity for assumed wavelength stokesw
c             and wave amplitude stokesa. Changed sign for z.
c
c
      use pars
      use con_data
      use con_stats
      include 'mpif.h'
c
      if(iocean .eq. 1) then
c
c ----------- compute stokes velocity for ocean pbls
c
c        stokesw = pi2/20.0
         stokesw = pi2/76.5
c        ak      = 0.04
         ak      = 0.00
c        stokesa = 1.0
         stokesa = ak/stokesw
         sigma = sqrt(abs(grav)*stokesw)
         stokess = sigma*stokesw*stokesa**2
         do iz=1,nnzp1
            stokes(iz) = stokess*exp(2.0*stokesw*zz(iz))
         enddo
         if(l_root) then
            write(6,6000) (iz,zz(iz),stokes(iz),iz=1,nnz)
 6000       format(' iz ',10x,' zz',10x,' stokes',/,(1x,i3,2e12.4))
         endif
c
      else
c
c ----------------- set stokes velocity = 0 for atmos. pbls
c
         do iz=1,nnzp1
            stokes(iz) = 0.0
         enddo
         stokess = 0.0
         udrift = 0.0
         vdrift = 0.0
      endif
c
      return
      end

      subroutine init
c
      use pars
      use fields
      use con_data
      use con_stats
      use moisture, only: dry_air_heat_capacity
c
      pi   = 4.0*atan(1.0)
      pi2  = 2.0*pi
      grav = gravity
      t00 = reference_temperature
      gcp = grav/dry_air_heat_capacity
      batag = grav/t00
      if(ibuoy .eq. 0) batag = 0.0
      fcor = coriolis
      fcor_h = 0.0
      wtsfc(1) = heat_flux
      qstar(1) = heat_flux
      dtdzf(1) = free_atmosphere_gradient
      wtsfc(iqv) = 0.0
      qstar(iqv) = 0.0
      dtdzf(iqv) = free_atmosphere_humidity_gradient
      dtjump = 0.0
      divgls = 0.0
      ugcont = geostrophic_u
      vgcont = geostrophic_v
      zo = roughness
      xl = domain_x
      yl = domain_y
      zl = domain_z
      zi = initial_boundary_layer_height
      if(iz_space .eq. 4) zl = zl + zw1
c
      time     = 0.0
      t_stage  = 0.0
      t_zero   = 0.0
c
c ---------- set mesh stationary flag
c
      imesh = 0
c
c ---------- outermost coarse grid  indicies are bounds of grid
c
      izlow = 1
      izup  = nnz
      dz    = zl/nnz
      dzg   = abs(dz)
      if(l_root) write(6,4040) zl,nnz,dzg
c
c --------------- generate z grids for particular mesh from
c                 iz = 0,1,...,nnz+1; this allows indexing
c                 to array elements z(0), etc.
c
      zwstrt = 0.0
c
c ------------ if uniform vertical spacing then
c
      if(iz_space .eq. 0) then
c
c ------------ build z grid for w points
c
         do iz=0,nnz+1
            z(iz) = dz*float(iz) + zwstrt
         enddo
      else
        z_gues = 1.1
        call vgrid(zw1,zi,zl,z_gues,nnz,z(0),l_root,l_debug)
      endif
c
      call get_dz
c
      if(l_root) then
         write(6,8002) zwstrt
         write(6,8003) (iz,z(iz),zz(iz),iz=0,nnz+1)
      endif
c
      nnzm1 = nnz-1
      dx    = xl/nnx
      dy    = yl/nny
      fnxy  = 1./float(nxy)
      dzdz  = dzw(1)*dzw(1)
      z1    = zz(1)
c
      c23  = 2.0/3.0
      dsl  = (dx*1.5*dy*1.5*abs(dzw(1)))**(1./3.)
      dslg = dsl
      cs   = 0.2
c
      vk     = 0.4
      batagk = batag*vk
      vkin   = 1./vk
      ttmean = 0.
      zody   = alog(abs(z1/zo))
      if(l_debug) write(nprt,9901) z1,zo,zody
 9901 format(' 9901 z1 = ',e15.6,' zo = ',e15.6,/,
     +       ' zody = ',e15.6)
      zodyin = 1./zody
      wstar  = abs(batag*zi*wtsfc(1))**(1./3.)
      if(ismlt .eq. 1) then
c
c ---- set constants for businger similarity functions
c
         vk74   = vk*0.74
         vk74in = 0.74/vk
         zody74 = zody*0.74
      else
c
c ---- set constants for large similarity functions
c
        vk74    = vk
        vk74in  = 1.0/vk
        zody74  = zody
      endif
      ugal   = 0.0
c     ugal   = ugcont*0.5
c     ugcont = ugcont - ugal
      cdbtm  = vk*vk/zody/zody
      if(iocean .eq. 1) then
c ----------- set surface friction velocity here and in sr. sufto
c        utau = 4.29e-03
         utau = 7.00e-03
      elseif(icase .eq. surface_layer_case) then
         utau = surface_layer_ustar
      else
         ufree = 0.07*(abs(batag*qstar(1)*dzw(1)))**(1./3.)
c
c ---- note : new estimate for utau !!!
c
         utau  = vk*(ufree+ugcont)/zody
c        utau  = vk*(ufree)/zody
      endif
      utau2    = utau*utau
      if(ibuoy .eq. 0 .or. qstar(1) .eq. 0.) then
        amonin = 1000.0
      else
        amonin = -utau2*utau/(batagk*qstar(1))
      endif
      hol   = abs(zi)/amonin
      zol   = abs(z1)/amonin
      uwsfc = -utau*utau
      vwsfc = -utau*utau
c
c ------- make sure tsfcc is gt than t00 for both isfc=0 or 1
c
c     tsfcc(1) = t00+qstar(1)/utau*zody*vk74in
      tsfcc(1) = surface_temperature
c     tsfcc(2) = 1.0
c
      if(l_root) then
         write(6,80)
         write(6,2)wtsfc(1),utau,amonin,dtdzf(1),zody,zo
     +         ,cdbtm,ugcont
      endif
c
      if(l_debug) then
         write(nprt,80)
         write(nprt,2)wtsfc(1),utau,amonin,dtdzf(1),zody,zo
     +         ,cdbtm,ugcont
      endif
c
      return
c ------------------------
   2  format(10x,' WT =',e12.4,',  U* =',e12.4,',  L =',e12.4,/,
     +       10x,' DTDZ FREE =',e12.4,',  ZODY=',e12.4,/,10x,
     +       ' ZO(BTM) =',e12.4,',  CDBTM=',e12.4,
     +       ',  UG = ',e12.4)
  80  format(///,' ***** SCRATCH RUN ***** ',//)
 4040 format(' zl = ',e15.6,' nnz = ',i5,' dzg = ',e15.6)
 4043 format(' znest = ',e15.6,' nnz = ',i5,' dzg = ',e15.6)
 8002 format(' zwstrt = ',e12.4)
 8003 format(' iz ',5x,' zw',5x,' zu ',5x,/,(i3,2e12.4))
      end

      subroutine cgrid(zl,nnz,z)
c
c --------- uniform vertical grid
c
      real z(0:nnz+1)
c
      ddz = zl/float(nnz)
      do k=1,nnz
         z(k) = float(k)*ddz
      enddo
      z(nnz) = zl
      z(0)   = 0.0
      z(nnz+1) = z(nnz) + (z(nnz) - z(nnz-1))
c
      return
      end

      real function ran2(idum)
c
c -------- random number generator stolen from numerical recipes
c          generate uniform distribution
c
      integer idum, im1, im2, imm1, ia1, ia2,
     +        iq1, iq2, ir1, ir2, ntab, ndiv
      real    am, eps, rnmx
      parameter (im1=2147483563, im2=2147483399, am=1.0/im1, imm1=im1-1,
     +           ia1=40014, ia2=40692, iq1=53668, iq2=52774, ir1=12211,
     +           ir2=3791, ntab=32, ndiv=1+imm1/ntab,
     +           eps=1.2e-07, rnmx=1.0-eps)
      integer idum2, j, k, iv(ntab), iy
      save iv, iy, idum2
      data idum2/123456789/, iv/ntab*0/, iy/0/
      if(idum <= 0) then
         idum  = max(-idum,1)
         idum2 = idum
         do j=ntab+8,1,-1
            k =idum/iq1
            idum = ia1*(idum-k*iq1)-k*ir1
            if(idum < 0) idum = idum+im1
            if(j <= ntab) iv(j) = idum
         enddo
         iy = iv(1)
      endif
      k     = idum/iq1
      idum  = ia1*(idum-k*iq1)-k*ir1
      if(idum < 0) idum = idum+im1
      k     = idum2/iq2
      idum2 = ia2*(idum2-k*iq2)-k*ir2
      if(idum2 < 0) idum2 = idum2+im2
      j     = 1+iy/ndiv
      iy    = iv(j)-idum2
      iv(j) = idum
      if(iy < 1) iy = iy+imm1
      ran2  = min(am*iy,rnmx)
c
      return
      end

      real function gasdev(idum)
      integer idum, iset
      real fac, gset, rsq, v1, v2, ran1
      save iset, gset
      data iset /0/
      if(iset .eq. 0) then
    1 continue
        v1  = 2.0*ran1(idum) - 1.0
        v2  = 2.0*ran1(idum) - 1.0
        rsq = v1**2 + v2**2
        if(rsq .ge. 1.0 .or. rsq .eq. 0.0) go to 1
        fac    = sqrt(-2.0*log(rsq)/rsq)
        gset   = v1*fac
        gasdev = v2*fac
        iset   = 1
      else
        gasdev = gset
        iset   = 0
      endif
c
      return
      end

      subroutine mesh
c
c ---------- get the mesh of the terrain following or flat grid
c            metrics stored at cell centers
c            should be made more general to avoid grid generation
c            by every processor
c
      use pars
      use fields
      use fftwk
      use con_data
      use con_stats
      include 'mpif.h'
      logical there
      real fs(nnx,iys:iye), fr(nnx,iys:iye)
      integer istatus(mpi_status_size)
c
      integer(kind=mpi_offset_kind) :: offset, disp
      integer(kind=k8)                 nsize, nsize2
      parameter(nvar_g = 4)
c
      real ztemp(0:nnz+2), fnt1(nnx,iys:iye,izs-1:ize+1)
      real, allocatable, dimension(:,:,:) :: temp
c
      allocate(temp(nvar_g,nnx,iys:iye))
c
c ------------ metric definitions
c
c     gm(.,.,.,1)  = z_zeta = 1/J
c     gm(.,.,.,2)  = zeta_x = - z_xi*J
c     gm(.,.,.,3)  = zeta_y = - z_eta*J
c     gm(.,.,.,4)  = zeta_z = 1/z_zeta = J
c     gm(.,.,.,5)  = z_t = grid speed; zeta_t = - z_t*J
c
      dx = xl/float(nnx)
      do i=1,nnx
         xgrid(i) = float(i-1)*dx
      enddo
      dy = yl/float(nny)
      do j=1,nny
         ygrid(j) = float(j-1)*dy
      enddo
c
      if(iflat .eq. 0) then
         do k=izs-1,ize+1
            do j=iys,iye
            do i=1,nnx
               zgrid_w(i,j,k,1) = z(k)
               zgrid_u(i,j,k)   = zz(k)
               z_zeta           = 1.0
               gm(i,j,k,1)      = z_zeta
               gm(i,j,k,4)      = 1.0/z_zeta
               gm(i,j,k,2)      = 0.0
               gm(i,j,k,3)      = 0.0
               gm(i,j,k,5)      = 0.0
            enddo
            enddo
         enddo
         do j=iys,iye
         do i=1,nnx
            z1b(i,j)      = zz(1)
            bndy(i,j)     = 0.0
            hdot(i,j)     = 0.0
            bndy_t(i,j,1) = 0.0
            hdot_t(i,j,1) = 0.0
            bndy_t(i,j,2) = 0.0
            hdot_t(i,j,2) = 0.0
         enddo
         enddo
c
         if(l_debug) then
            ix = nnx/2
            iy = iys
            write(nprt,1020) (k,xgrid(ix),zgrid_u(ix,iy,k),
     +                  zgrid_w(ix,iy,k,1), k=izs-1,ize+1)
         endif
c
      else
c
c --------- the z mesh
c
c        if(imesh .eq. 0) then
c          t_bndy = 0.0
c        else
c          t_bndy = amax1(0.,time - t_zero)
c        endif
c
         t_bndy = 0.0
         if(i_move_step .gt. 0 .and. iti .ge. i_move_step)
     +      t_bndy = amax1(0.,time - t_zero)
c
         if(l_debug) write(nprt,2001) t_bndy, time, t_zero
 2001    format(' 2001: mesh ',/,
     +          ' t_bndy = ',e15.6,' time = ',e15.6,
     +          ' t_zero = ',e15.6)
c
         if(i3d_surf .eq. 0) then
            call l_bndy(t_bndy)
         elseif(i3d_surf .eq. 1) then
            call get_surf(t_bndy)
         elseif(i3d_surf .eq. 2) then
            call get_surf_gabls(t_bndy)
         elseif(i3d_surf .eq. 3) then
            call get_surf_tank(t_bndy)
         endif
c
c -------- initial guess for stretching factor
c
         z_gues = 1.1
c
         do j=iys,iye
         do i=1,nnx
            if(iz_space == 1) then
               call vgrid(zw1,zi,zl-bndy(i,j),z_gues,nnz,
     +                    ztemp(0),l_root,l_debug)
            elseif(iz_space == 2) then
               z_first = zw1*(1.0 - bndy(i,j)/zl)
               call vgrid(z_first,zi,zl-bndy(i,j),z_gues,nnz,
     +                    ztemp(0),l_root,l_debug)
            elseif(iz_space == 3) then
               call exp_grid(bndy(i,j),zl,z(0),ztemp(0),nnz,a_exp_grd)
            elseif(iz_space == 4) then
               call exp_grid2(bndy(i,j),zl,z(0),ztemp(0),nnz,a_exp_grd2)
            elseif(iz_space == 5) then
               call algeb_grid(bndy(i,j),zl,z(0),ztemp(0),nnz,a_decay)
            else
               call cgrid(zl-bndy(i,j),nnz,ztemp(0))
            endif
            do k=izs-1,ize+1
               zgrid_w(i,j,k,1) = ztemp(k) + bndy(i,j)
            enddo
            do k=izs,ize+1
               zgrid_u(i,j,k) = bndy(i,j) + 0.5*(ztemp(k) + ztemp(k-1))
            enddo
            if(izs == 1) then
               zgrid_u(i,j,izs-1) = 2.0*zgrid_w(i,j,izs-1,1) -
     +                              zgrid_u(i,j,izs)
            else
               zgrid_u(i,j,izs-1) = bndy(i,j) +
     +                              0.5*(ztemp(izs-1) + ztemp(izs-2))
            endif
c
c --------- distance off the surface (every processor)
c
            z1b(i,j)      = 0.5*(ztemp(1) + ztemp(0))
            bndy_t(i,j,1) = bndy(i,j)
            bndy_t(i,j,2) = bndy(i,j)
            hdot_t(i,j,1) = 0.0
            hdot_t(i,j,2) = 0.0
         enddo
         enddo
c
      endif
c
         if(l_debug) then
            ix = nnx/2
            iy = iys
            write(nprt,1020) (k,xgrid(ix),zgrid_u(ix,iy,k),
     +                     zgrid_w(ix,iy,k,1),
     +                     k=izs-1,ize+1)
         endif
c
c ------ generate metric components at cell centers
c        set metric components outside domain = to boundary values
c
        do k=izs,ize+1
           do j=iys,iye
           do i=1,nnx
              gm(i,j,k,1) = (zgrid_w(i,j,k,1) - zgrid_w(i,j,k-1,1))*
     +                       dzw_i(k)
           enddo
           enddo
        enddo
c
c ---------- pass the vertical gradient at ize
c            to the processor above at level izs-1
c
      nb = myid - ncpu_s
      nt = myid + ncpu_s
      if(iss .eq. 0) then
         nb = mpi_proc_null
      endif
      if(ise .eq. numprocs-1) then
         nt = mpi_proc_null
      endif
      nsend = nnx*(iye + 1 - iys)
      nrecv = nsend
      do j=iys,iye
      do i=1,nnx
         fs(i,j) = gm(i,j,ize,1)
      enddo
      enddo
      call mpi_sendrecv(
     +     fs(1,iys),nsend,mpi_real8,nt,2,
     +     fr(1,iys),nrecv,mpi_real8,nb,2,
     +     mpi_comm_world,istatus,ierr)
      if(iss .ne. 0) then
         do j=iys,iye
         do i=1,nnx
            gm(i,j,izs-1,1) = fr(i,j)
         enddo
         enddo
      else
         do j=iys,iye
         do i=1,nnx
            gm(i,j,izs-1,1) = gm(i,j,izs,1)
         enddo
         enddo
      endif
c
c ------- at t = 0 set grid speeds and orbital velocity
c
        do j=iys,iye
        do i=1,nnx
           u_orbit(i,j) = 0.0
           v_orbit(i,j) = 0.0
           w_orbit(i,j) = 0.0
        enddo
        enddo
c
        do k=izs-1,ize+1
           do j=iys,iye
           do i=1,nnx
              gm(i,j,k,4)  = 1.0/gm(i,j,k,1)
              fnt1(i,j,k)  = zgrid_u(i,j,k)
              gm(i,j,k,5)  = 0.0
           enddo
           enddo
           call xderivp(fnt1(1,iys,k),trigx(1,1),xk(1),nnx,iys,iye)
           do j=iys,iye
           do i=1,nnx
              gm(i,j,k,2) = -fnt1(i,j,k)*gm(i,j,k,4)
           enddo
           enddo
        enddo
c
        if(l_debug .and. ize .eq. nnz) then
         k = ize + 1
         j = (iys + iye )/2
         write(nprt,3131) (i,zgrid_u(i,j,k),gm(i,j,k,4),
     +       gm(i,j,k,2),i=1,nnx)
 3131 format('3131 mesh',/,
     +       ' i ',5x,' zu ',5x,' gm 4 ',5x,' gm 2',/,
     +      (i5,3e15.6))
        endif
c
        do k=izs-1,ize+1
           do j=iys,iye
           do i=1,nnx
              fnt1(i,j,k) = zgrid_u(i,j,k)
           enddo
           enddo
        enddo
        call yd_mpi(fnt1(1,iys,izs-1),trigx(1,2),yk(1),
     +              nnx,nny,ixs,ixe,ix_s,ix_e,
     +              iys,iye,iy_s,iy_e,izs-1,ize+1,myid,ncpu_s,numprocs)
        do k=izs-1,ize+1
           do j=iys,iye
           do i=1,nnx
              gm(i,j,k,3) = -fnt1(i,j,k)*gm(i,j,k,4)
           enddo
           enddo
        enddo
c
      if(l_debug) then
         ix = nnx/2
         iy = iys
         write(nprt,1010) (k,gm(ix,iy,k,1),gm(ix,iy,k,2),
     +                  gm(ix,iy,k,3),gm(ix,iy,k,4),
     +                  gm(ix,iy,k,5),k=izs-1,ize+1)
 1010    format(' ind ',5x,' 1/J',5x,' -z_xi*J',5x,' -z_eta*J',5x,
     +          ' J',5x,' -z_t*J',/,
     +          (i5,5e15.6))
 1020    format(' k',5x,' xgrid',5x,' zgrid_u',5x,'zgrid_w',/,
     +          (i5,3e15.6))
         k  = izs-1
         iy = iys
         write(nprt,1010) (ix,gm(ix,iy,k,1),gm(ix,iy,k,2),
     +                  gm(ix,iy,k,3),gm(ix,iy,k,4),
     +                  gm(ix,iy,k,5),ix=1,nnx)
         k  = izs-1
         ix = nnx/2
         write(nprt,1010) (iy,gm(ix,iy,k,1),gm(ix,iy,k,2),
     +                  gm(ix,iy,k,3),gm(ix,iy,k,4),
     +                  gm(ix,iy,k,5),iy=iys,iye)
      endif
c
c ----------- save the grid file
c
      path_sav_g = trim(path_sav)//'/'//case(1:3)//'.grid'
c     write(nprt,9001) path_sav_g
c9001 format(' 9001: path = ',a80)
c
      call mpi_file_open(mpi_comm_world, path_sav_g,
     +                   mpi_mode_create+mpi_mode_rdwr,
     +                   mpi_info_null, ngrd, ierr)
c
c ---- set file view
c
      disp = 0
      call mpi_file_set_view(ngrd,disp,mpi_real8,mpi_real8,
     +                      'native',mpi_info_null,ierr)
c
c ---- write data
c
      nsize   = int(nvar_g,k8)*nnx*nny
      nsize2  = int(nvar_g,k8)*nnx*(iys-1)
      n_write = nvar_g*nnx*(iye+1-iys)
c
      if(ize .eq. nnz) then
         izen = ize + 1
      else
         izen = ize
      endif
c     do k=izs,ize
      do k=izs,izen
         do j=iys,iye
         do i=1,nnx
            temp(1,i,j) = zgrid_w(i,j,k-1,1)
            temp(2,i,j) = gm(i,j,k-1,1)
            temp(3,i,j) = gm(i,j,k-1,2)
            temp(4,i,j) = gm(i,j,k-1,3)
         enddo
         enddo
c
         offset = int((k-1),k8)*nsize + nsize2
c
c -------- mpi i/o with non-uniform blocks of data use _at
c
         call mpi_file_write_at(ngrd,offset,temp,n_write,
     +                              mpi_real8,status,ierr)
         if (ierr /= 0) goto 9991

      enddo
c
c ---- close file
c
      call mpi_file_close(ngrd, ierr)
c
c ---- check file
c
      if (l_root) then
         inquire(file=path_sav_g,exist=there)
         if(.not.there) then
            write(6,8000) ngrd,myid
            call mpi_abort(mpi_comm_world,icode,ierr)
         endif
         write(6,7000) path_sav_g
      endif
c
      deallocate(temp)
c
c ----------- store metrics for possible time variation
c
      do l=1,5
         do k=izs-1,ize+1
         do j=iys,iye
         do i=1,nnx
            gm2(i,j,k,l) = gm(i,j,k,l)
         enddo
         enddo
         enddo
      enddo
c
      do k=izs-1,ize+1
      do j=iys,iye
      do i=1,nnx
         zgrid_w(i,j,k,2) = zgrid_w(i,j,k,1)
      enddo
      enddo
      enddo
c
      do j=iys,iye
      do i=1,nnx
         z1b_2(i,j)    = z1b(i,j)
         bndy_t(i,j,2) = bndy_t(i,j,1)
         hdot_t(i,j,2) = hdot_t(i,j,1)
      enddo
      enddo
c
      return
c --------------------------  errors in writing grid file
 9991 continue
      write(6,6000) ngrd, k
 6000 format(' SR. MESH:',/,
     +       '    trouble cannot write grid file on unit = ',i2,/,
     +       '             at iz = ',i4)
      call mpi_abort(mpi_comm_world,icode,ierr)
c --------------------
 7000 format(' **** GRID IS WRITTEN IN FILE  ',a80)
 8000 format(' in MESH: trouble writing file ',i5,'  myid = ',i5)
      end

      subroutine new_mesh(mesh_dt)
c
c ---------- get a new mesh at time step t_stage3
c
      use pars
      use fields
      use fftwk
      use con_data
      use con_stats
      include 'mpif.h'
      real, intent(in) :: mesh_dt
      logical there
      real fs(nnx,iys:iye), fr(nnx,iys:iye)
      integer istatus(mpi_status_size)
c
      real ztemp(0:nnz+2), fnt1(nnx,iys:iye,izs-1:ize+1)
c
c ------------ metric definitions
c
c     gm(.,.,.,1)  = z_zeta = 1/J
c     gm(.,.,.,2)  = zeta_x = - z_xi*J
c     gm(.,.,.,3)  = zeta_y = - z_eta*J
c     gm(.,.,.,4)  = zeta_z = 1/z_zeta = J
c     gm(.,.,.,5)  = z_t = grid speed; zeta_t = - z_t*J
c
c
c --------- save distance off the surface
c
         do j=iys,iye
         do i=1,nnx
            z1b(i,j)      = z1b_2(i,j)
            bndy_t(i,j,1) = bndy_t(i,j,2)
            hdot_t(i,j,1) = hdot_t(i,j,2)
         enddo
         enddo
c
         t_bndy = t_stage3 - t_zero
c
c        write(nprt, 1010) t_bndy, t_stage3, t_zero
c1010    format(' 1010: new mesh',/,
c    +          ' t_bndy = ',e15.6,
c    +          ' t_stage3 = ',e15.6,' t_zero = ',e15.6)
c
         if(i3d_surf .eq. 0) then
            call l_bndy(t_bndy)
         elseif(i3d_surf .eq. 1) then
            call get_surf(t_bndy)
         elseif(i3d_surf .eq. 2) then
            call get_surf_gabls(t_bndy)
         elseif(i3d_surf .eq. 3) then
            call get_surf_tank(t_bndy)
         endif
c
c -------- initial guess for stretching factor
c
         z_gues = 1.1
c
         do j=iys,iye
         do i=1,nnx
            if(iz_space == 1) then
               call vgrid(zw1,zi,zl-bndy(i,j),z_gues,nnz,
     +                    ztemp(0),l_root,l_debug)
            elseif(iz_space == 2) then
               z_first = zw1*(1.0 - bndy(i,j)/zl)
               call vgrid(z_first,zi,zl-bndy(i,j),z_gues,nnz,
     +                    ztemp(0),l_root,l_debug)
            elseif(iz_space == 3) then
               call exp_grid(bndy(i,j),zl,z(0),ztemp(0),nnz,a_exp_grd)
            elseif(iz_space == 4) then
               call exp_grid2(bndy(i,j),zl,z(0),ztemp(0),nnz,a_exp_grd2)
            elseif(iz_space == 5) then
               call algeb_grid(bndy(i,j),zl,z(0),ztemp(0),nnz,a_decay)
            else
               call cgrid(zl-bndy(i,j),nnz,ztemp(0))
            endif
            do k=izs-1,ize+1
               zgrid_w(i,j,k,2) = ztemp(k) + bndy(i,j)
            enddo
            do k=izs,ize+1
               zgrid_u(i,j,k) = bndy(i,j) + 0.5*(ztemp(k) + ztemp(k-1))
            enddo
            if(izs == 1) then
               zgrid_u(i,j,izs-1) = 2.0*zgrid_w(i,j,izs-1,2) -
     +                              zgrid_u(i,j,izs)
            else
               zgrid_u(i,j,izs-1) = bndy(i,j) +
     +                              0.5*(ztemp(izs-1) + ztemp(izs-2))
            endif
c
c --------- distance off the surface (every processor)
c
            z1b_2(i,j)    = 0.5*(ztemp(1) + ztemp(0))
            bndy_t(i,j,2) = bndy(i,j)
         enddo
         enddo
c
c ------ generate metric components at cell centers
c        set metric components outside domain = to boundary values
c
        do k=izs,ize+1
           do j=iys,iye
           do i=1,nnx
              gm2(i,j,k,1) = (zgrid_w(i,j,k,2) - zgrid_w(i,j,k-1,2))*
     +                       dzw_i(k)
           enddo
           enddo
        enddo
        if(izs == 1) then
           do j=iys,iye
           do i=1,nnx
              hdot_t(i,j,2) = (bndy_t(i,j,2) - bndy_t(i,j,1))/mesh_dt
           enddo
           enddo
        endif
c
c ---------- pass the 1/J at ize
c            to the processor above at level izs-1
c
      nb = myid - ncpu_s
      nt = myid + ncpu_s
      if(iss .eq. 0) then
         nb = mpi_proc_null
      endif
      if(ise .eq. numprocs-1) then
         nt = mpi_proc_null
      endif
      nsend = nnx*(iye + 1 - iys)
      nrecv = nsend
      do j=iys,iye
      do i=1,nnx
         fs(i,j) = gm2(i,j,ize,1)
      enddo
      enddo
      call mpi_sendrecv(
     +     fs(1,iys),nsend,mpi_real8,nt,2,
     +     fr(1,iys),nrecv,mpi_real8,nb,2,
     +     mpi_comm_world,istatus,ierr)
      if(iss .ne. 0) then
         do j=iys,iye
         do i=1,nnx
            gm2(i,j,izs-1,1) = fr(i,j)
         enddo
         enddo
      else
         do j=iys,iye
         do i=1,nnx
            gm2(i,j,izs-1,1) = gm2(i,j,izs,1)
         enddo
         enddo
      endif
c
      do k=izs-1,ize+1
         do j=iys,iye
         do i=1,nnx
            gm2(i,j,k,4) = 1.0/gm2(i,j,k,1)
            fnt1(i,j,k) = zgrid_u(i,j,k)
         enddo
         enddo
         call xderivp(fnt1(1,iys,k),trigx(1,1),xk(1),nnx,iys,iye)
         do j=iys,iye
         do i=1,nnx
            gm2(i,j,k,2) = -fnt1(i,j,k)*gm2(i,j,k,4)
         enddo
         enddo
      enddo
c
      do k=izs-1,ize+1
         do j=iys,iye
         do i=1,nnx
            fnt1(i,j,k) = zgrid_u(i,j,k)
         enddo
         enddo
      enddo
      call yd_mpi(fnt1(1,iys,izs-1),trigx(1,2),yk(1),
     +            nnx,nny,ixs,ixe,ix_s,ix_e,
     +            iys,iye,iy_s,iy_e,izs-1,ize+1,myid,ncpu_s,numprocs)
      do k=izs-1,ize+1
         do j=iys,iye
         do i=1,nnx
            gm2(i,j,k,3) = -fnt1(i,j,k)*gm2(i,j,k,4)
         enddo
         enddo
      enddo
c
      return
      end

      subroutine start_mesh(it,i_restart)
c
c ---------- case with moving mesh
c            initialize results at time step t_stage3
c            compute grid speed gm2(.,.,.,5) in sr. grid_speed
c
c
      use pars
      use fields
      use fftwk
      use con_data
      use con_stats
      include 'mpif.h'
      logical there
      real fs(nnx,iys:iye), fr(nnx,iys:iye)
      integer istatus(mpi_status_size)
c
      real ztemp(0:nnz+2), fnt1(nnx,iys:iye,izs-1:ize+1)
c
c ------------ metric definitions
c
c     gm2(.,.,.,1)  = z_zeta = 1/J
c     gm2(.,.,.,2)  = zeta_x = - z_xi*J
c     gm2(.,.,.,3)  = zeta_y = - z_eta*J
c     gm2(.,.,.,4)  = zeta_z = 1/z_zeta = J
c     gm2(.,.,.,5)  = z_t = grid speed; zeta_t = - z_t*J
c
c --------- update the metrics [note gm2(.,.,.,5) = 0]
c
c        do l=1,5
c           do k=izs-1,ize+1
c           do j=iys,iye
c           do i=1,nnx
c              gm2(i,j,k,l)  = gm(i,j,k,l)
c           enddo
c           enddo
c           enddo
c        enddo
c
c     do j=iys,iye
c     do i=1,nnx
c        z1b_2(i,j)    = z1b(i,j)
c        bndy_t(i,j,2) = bndy_t(i,j,1)
c        hdot_t(i,j,2) = hdot_t(i,j,1)
c     enddo
c     enddo
c
c --------- get the new boundary shape
c           at t = t_stage3
c
         t_bndy = t_stage2 - t_zero
c
         if(i3d_surf .eq. 0) then
            call l_bndy(t_bndy)
         elseif(i3d_surf .eq. 1) then
            call get_surf(t_bndy)
         elseif(i3d_surf .eq. 2) then
            call get_surf_gabls(t_bndy)
         elseif(i3d_surf .eq. 3) then
            call get_surf_tank(t_bndy)
         endif
c
c -------- initial guess for stretching factor
c
         z_gues = 1.1
c
         do j=iys,iye
         do i=1,nnx
            if(iz_space == 1) then
               call vgrid(zw1,zi,zl-bndy(i,j),z_gues,nnz,
     +                    ztemp(0),l_root,l_debug)
            elseif(iz_space == 2) then
               z_first = zw1*(1.0 - bndy(i,j)/zl)
               call vgrid(z_first,zi,zl-bndy(i,j),z_gues,nnz,
     +                    ztemp(0),l_root,l_debug)
            elseif(iz_space == 3) then
               call exp_grid(bndy(i,j),zl,z(0),ztemp(0),nnz,a_exp_grd)
            elseif(iz_space == 4) then
               call exp_grid2(bndy(i,j),zl,z(0),ztemp(0),nnz,a_exp_grd2)
            elseif(iz_space == 5) then
               call algeb_grid(bndy(i,j),zl,z(0),ztemp(0),nnz,a_decay)
            else
               call cgrid(zl-bndy(i,j),nnz,ztemp(0))
            endif
            do k=izs-1,ize+1
               zgrid_w(i,j,k,2) = ztemp(k) + bndy(i,j)
            enddo
            do k=izs,ize+1
               zgrid_u(i,j,k) = bndy(i,j) + 0.5*(ztemp(k) + ztemp(k-1))
            enddo
            if(izs == 1) then
               zgrid_u(i,j,izs-1) = 2.0*zgrid_w(i,j,izs-1,2) -
     +                              zgrid_u(i,j,izs)
            else
               zgrid_u(i,j,izs-1) = bndy(i,j) +
     +                              0.5*(ztemp(izs-1) + ztemp(izs-2))
            endif
c
c --------- distance off the surface (every processor)
c
            z1b_2(i,j)    =  0.5*(ztemp(1) + ztemp(0))
            bndy_t(i,j,2) =  bndy(i,j)
            hdot_t(i,j,2) = 0.0
         enddo
         enddo
c
c ------ generate metric components at cell centers
c        set metric components outside domain = to boundary values
c
        do k=izs,ize+1
           do j=iys,iye
           do i=1,nnx
              gm2(i,j,k,1) = (zgrid_w(i,j,k,2) - zgrid_w(i,j,k-1,2))*
     +                       dzw_i(k)
           enddo
           enddo
        enddo
c
c ---------- pass the 1/J at ize
c            to the processor above at level izs-1
c
      nb = myid - ncpu_s
      nt = myid + ncpu_s
      if(iss .eq. 0) then
         nb = mpi_proc_null
      endif
      if(ise .eq. numprocs-1) then
         nt = mpi_proc_null
      endif
      nsend = nnx*(iye + 1 - iys)
      nrecv = nsend
      do j=iys,iye
      do i=1,nnx
         fs(i,j) = gm2(i,j,ize,1)
      enddo
      enddo
      call mpi_sendrecv(
     +     fs(1,iys),nsend,mpi_real8,nt,2,
     +     fr(1,iys),nrecv,mpi_real8,nb,2,
     +     mpi_comm_world,istatus,ierr)
      if(iss .ne. 0) then
         do j=iys,iye
         do i=1,nnx
            gm2(i,j,izs-1,1) = fr(i,j)
         enddo
         enddo
      else
         do j=iys,iye
         do i=1,nnx
            gm2(i,j,izs-1,1) = gm2(i,j,izs,1)
         enddo
         enddo
      endif
c
      do k=izs-1,ize+1
         do j=iys,iye
         do i=1,nnx
            gm2(i,j,k,4) = 1.0/gm2(i,j,k,1)
            fnt1(i,j,k) = zgrid_u(i,j,k)
         enddo
         enddo
         call xderivp(fnt1(1,iys,k),trigx(1,1),xk(1),nnx,iys,iye)
         do j=iys,iye
         do i=1,nnx
            gm2(i,j,k,2) = -fnt1(i,j,k)*gm2(i,j,k,4)
         enddo
         enddo
      enddo
c
      do k=izs-1,ize+1
         do j=iys,iye
         do i=1,nnx
            fnt1(i,j,k) = zgrid_u(i,j,k)
         enddo
         enddo
      enddo
      call yd_mpi(fnt1(1,iys,izs-1),trigx(1,2),yk(1),
     +            nnx,nny,ixs,ixe,ix_s,ix_e,
     +            iys,iye,iy_s,iy_e,izs-1,ize+1,myid,ncpu_s,numprocs)
      do k=izs-1,ize+1
         do j=iys,iye
         do i=1,nnx
            gm2(i,j,k,3) = -fnt1(i,j,k)*gm2(i,j,k,4)
         enddo
         enddo
      enddo
c
c ------- set grid_speed = 0?
c
      do k=izs-1,ize+1
         do j=iys,iye
         do i=1,nnx
            gm2(i,j,k,5) = 0.0
         enddo
         enddo
      enddo
c
c ------- set gm = gm2 for first time thru
c
      do l=1,5
         do k=izs-1,ize+1
         do j=iys,iye
         do i=1,nnx
            gm(i,j,k,l)  = gm2(i,j,k,l)
         enddo
         enddo
         enddo
      enddo
c
      return
      end

      subroutine grid_speed(mesh_dt)
c
c ---------- get grid speeds for the mesh at t = t_stage3
c
      use pars
      use fields
      use fftwk
      use con_data
      use con_stats
      real, intent(in) :: mesh_dt
      real fs(nnx,iys:iye), fr(nnx,iys:iye), rh(nnz)
      real gt(0:nnz+1,iys:iye,mxs:mxe)
      include 'mpif.h'
      integer istatus(mpi_status_size)
c
c ------- elapsed time between the two mesh states
c
      gami = 1.0/mesh_dt
c
      do j=iys,iye
      do i=1,nnx
         hdot_t(i,j,2) = (bndy_t(i,j,2) - bndy_t(i,j,1))/mesh_dt
      enddo
      enddo
      if(imesh == 0) then
         do j=iys,iye
         do i=1,nnx
            hdot_t(i,j,1) = hdot_t(i,j,2)
         enddo
         enddo
      endif
c
      do k=izs-1,ize+1
         do j=iys,iye
         do i=1,nnx
            gm(i,j,k,5) = dzw(k)*gami*(gm2(i,j,k,1) - gm(i,j,k,1))
         enddo
         enddo
      enddo
      call xtoz_trans(gm(1,iys,izs-1,5),gt,nnx,nnz,mxs,mxe,mx_s,mx_e,
     +                iys,iye,izs,ize,iz_s,iz_e,myid,ncpu_s,
     +                numprocs)
c
c ---------- integrate from bottom up to find grid speeds
c            using surface value as boundary condition
c            hdot comes from boundary
c
      do i=mxs,mxe
      do j=iys,iye
         do k=1,nnz
            rh(k) = gt(k,j,i)
         enddo
c
c ------- should be hdot_t(i,j,1) ...?
c
c        gt(0,j,i) = hdot_t(i,j,2)

         gt(0,j,i) = hdot_t(i,j,1)
         do k=1,nnz
            gt(k,j,i) = rh(k) + gt(k-1,j,i)
         enddo
         gt(nnz+1,j,i) = gt(nnz,j,i)
      enddo
      enddo
c
c --------- transpose back defining ghost point values [izs-1,ize+1]
c           surface value [izs-1] /= value at [izs]
c           with non-uniform spacing of first gridline.
c
      call ztox_trans(gt,gm(1,iys,izs-1,5),nnx,nnz,mxs,mxe,mx_s,mx_e,
     +                iys,iye,izs,ize,iz_s,iz_e,myid,ncpu_s,
     +                numprocs)
c
c ---------- determine boundary speeds at new time
c            for use in psolver
c
      if(iss .eq. 0) then
         k = 0
         do j=iys,iye
         do i=1,nnx
            wfbc(i,j,2)  = 0.0
         enddo
         enddo
      endif
c
      if(ise .eq. numprocs-1) then
         k = nnz
         do j=iys,iye
         do i=1,nnx
            wfbc(i,j,4) = 0.0
         enddo
         enddo
      endif
c
c --------- update the metrics now
c           **** except for the grid speed ****
c           use value computed from above
c
      do l=1,4
         do k=izs-1,ize+1
         do j=iys,iye
         do i=1,nnx
            gm(i,j,k,l)  = gm2(i,j,k,l)
         enddo
         enddo
         enddo
      enddo
c
      do k=izs-1,ize+1
      do j=iys,iye
      do i=1,nnx
         zgrid_w(i,j,k,1) = zgrid_w(i,j,k,2)
      enddo
      enddo
      enddo
c
      return
      end

      subroutine algeb_grid(h,zl,zeta,zw,nz,alp)
c
c ----------- algebraic mapping with grid decay.
c             nicely maps boundary shape as function of(x,y)
c             on to computational coordinates. Use a_decay (alp)
c             to control how fast bumps decay with height.
c             Large values cause non-uniform spacing of
c             first grid point. see hres test code
c
      real zeta(0:nz+1), zw(0:nz+1)
      data scale, fac /100.0, 16.0/
c     data scale, fac /60.0, 16.0/
c     data scale, fac /20.0, 16.0/
      save scale, fac
c
      do i=0,nz
         zw(i) = zeta(i) + h*(1.0 - zeta(i)/zl)**alp
      enddo
      zw(nz+1) = zw(nz) + (zw(nz) - zw(nz-1))
c
c --------- fix to match rest of code
c
      do i=0,nz+1
         zw(i) = zw(i) - h
      enddo
c
      return
      end

      subroutine exp_grid(h,zl,zeta,zw,nz,alp)
c
c ----------- simple decaying exponential grid
c
      real zeta(0:nz+1), zw(0:nz+1)
c
c --------- choose alp to match physical problem
c
c     alp = 0.017
c     alp = 0.020
c
c ----------- tank simulations
c
c     alp = 66.67
c     alp = 50.00
c
      do i=0,nz
         zw(i) = zeta(i) + h*exp(-alp*zeta(i))
      enddo
c     zw(nz)   = zeta(nz)
      zw(nz+1) = zw(nz) + (zw(nz) - zw(nz-1))
c
c --------- fix to match rest of code
c
      do i=0,nz+1
         zw(i) = zw(i) - h
      enddo
c
      return
      end

      subroutine exp_grid2(h,zl,zeta,zw,nz,alp)
c
c ----------- simple decaying exponential grid
c             but with first grid z(1) = zeta(1)
c             works best to pick box height
c             zl(code) = zl(desired) + zeta(1)
c             otherwise top of box in physical space
c             will be shorter by first grid point off the
c             surface
c
      real zeta(0:nz+1), zw(0:nz+1)
c
c     alp = 0.020
c     alp = 0.030
c     alp = 0.017
c     alp = 0.00005
c     alp = 0.00010
c
      zw(0) = h
      do i=1,nz
         d_zeta = zeta(i) - zeta(1)
         zw(i) = d_zeta + (h + zeta(1))*exp(-alp*d_zeta**2)
      enddo
c     zw(nz)   = zeta(nz)
      zw(nz+1) = zw(nz) + (zw(nz) - zw(nz-1))
c
c --------- fix to match rest of code
c
      do i=0,nz+1
         zw(i) = zw(i) - h
      enddo
c
      return
      end

      subroutine vgrid(z1,zi,zl,z_gues,nnz,z,l_root,ldebug)
c
c ------ iterate sufficiently so that z(nnz) = zl (use r8)
c
      real z(0:nnz+1)
      logical l_root, l_debug
      data ig_max /500/
      save ig_max
c
c ----------------- build grid up to zi first
c
      z_frst = z1
      z_cntr = zl
      n_pbl  = nnz
      z_fac1 = z_cntr/z_frst
      z_fac2 = 1.0/float(nnz)
      z_fac  = z_gues
      knt    = 0
      tol    = 1.0e-10
   10 continue
        knt = knt + 1
        z_facn = (z_fac1*(z_fac - 1.0) + 1.0)**z_fac2
        test   = abs(1.0 - z_facn/z_fac)
        if(knt .gt. ig_max) then
            if(l_root) write(6,9000) z_fac, z_facn, knt
 9000       format(' Cannot find stretching factor',/,
     +             ' z_fac = ',e15.6,' z_facn = ',e15.6,' knt = ',i3)
            stop
        endif
        z_fac = z_facn
        if(test .gt. tol) go to 10
c
c     if(l_root) write(6,9100) z_fac, z_cntr, z1, knt
c9100 format(' Stretching factor = ',e15.6,/,
c    +       ' Match point       = ',e15.6,/,
c    +       ' First z           = ',e15.6,/,
c    +       ' Number of iters   = ',i4)
      z(1) = z_frst
      do iz=2,nnz
         z(iz) = z_frst*(z_fac**(float(iz)) - 1.0)/(z_fac - 1.0)
      enddo
      z(nnz)   = zl
      z(0)     = 0.0
      z(nnz+1) = z(nnz) + (z(nnz) - z(nnz-1))
c
      return
      end

      subroutine get_dz
c
c --------------- compute spacing for given vertical
c                 point distribution
c
      use pars
      use fields
      use con_data
      use con_stats
      include 'mpif.h'
c
      do iz=1,nnz+1
         dzw(iz) = z(iz) - z(iz-1)
      enddo
      dzw(0)     = dzw(1)
      dzw(nnz+2) = dzw(nnz+1)
      do iz=0,nnz+2
         dzw_i(iz) = 1.0/dzw(iz)
      enddo
c
c ------------ build weights for vertical interpolation
c              of a centered variable to a wf-level
c
      do iz=0,nnz+1
         weit(iz)  = dzw(iz)/(dzw(iz) + dzw(iz+1))
         weitm(iz) = 1.0 - weit(iz)
      enddo
c
c ------------ build z grid for u points
c
      dzovr2 = dz*0.5
      do iz=1,nnz+1
         zz(iz) = 0.5*(z(iz) + z(iz-1))
      enddo
      zz(0) = - zz(1)
      do iz=1,nnz+1
         dzu(iz) = zz(iz) - zz(iz-1)
      enddo
      dzu(0)     = dzu(1)
      dzu(nnz+2) = dzu(nnz+1)
      do iz=0,nnz+2
         dzu_i(iz) = 1.0/dzu(iz)
      enddo
c
      return
      end

      subroutine random
c
c ----------- geostrophic winds designed for comparison case
c
      use pars
      use fields
      use fftwk
      use con_data
      use con_stats
      real psi(nnx,iys:iye), psix(nnx,iys:iye),
     +     psiy(nnx,iys:iye,izs:izs), uxx(nnx,iys:iye),
     +     vyy(nnx,iys:iye,izs:izs)
c
c ------------ note set nmatch in sr. iso so that
c              it is compatible with conditions here
c
      do iz=1,nnz
c        ug(iz)   = ugcont*(zz(iz)/zl)
         ug(iz)   = ugcont
         vg(iz)   = vgcont
         divz(iz) = 0.0
      enddo
c
CHECK
c
c     izi = (50*nnz)/100
c
      izi = min(92,nnz)
      zi  = z(izi)
c
c     z_lower = zi - 50.0
c     t_lower = 300.0
c     z_upper = zi + 50.0
c     t_upper = 308.0
c     slope   = (t_upper - t_lower)/(z_upper - z_lower)
c
c -------- alternate strategy for specifying theta
c
      z_lower = 300.0
      t_lower = t00
c
      do iz=izs,ize
         do iy=iys,iye
         do ix=1,nnx
            u(ix,iy,iz) = ugcont-ugal
c           u(ix,iy,iz) = ug(iz) - ugal
            v(ix,iy,iz) = vgcont
            w(ix,iy,iz) = 0.0
            e(ix,iy,iz) = 0.0
         enddo
         enddo
         do iy=iys,iye
         do ix=1,nnx
            if(zgrid_w(ix,iy,iz,1) .le. z_lower) then
              t(ix,iy,1,iz) = t_lower
            else
              t(ix,iy,1,iz) = t_lower +
     +                        (zgrid_u(ix,iy,iz+1) - z_lower)*dtdzf(1)
            endif
         enddo
         enddo
         do iy=iys,iye
         do ix=1,nnx
            w(ix,iy,iz)   = 0.
            r1(ix,iy,iz)  = 0.
            r2(ix,iy,iz)  = 0.
            r3(ix,iy,iz)  = 0.
            r4(ix,iy,1,iz)= 0.
            r5(ix,iy,iz)  = 0.
            p(ix,iy,iz)   = 0.
            rj(ix,iy,iz)  = 0.
c
c ---------- flux velocities simple guess
c
c           uf(ix,iy,iz)  = u(ix,iy,iz)*gm(ix,iy,iz,1)
c           vf(ix,iy,iz)  = v(ix,iy,iz)*gm(ix,iy,iz,1)
c           wf(ix,iy,iz)  = u(ix,iy,iz)*gm(ix,iy,iz,2) +
c    +                      v(ix,iy,iz)*gm(ix,iy,iz,3)
            uf(ix,iy,iz)  = u(ix,iy,iz)
            vf(ix,iy,iz)  = v(ix,iy,iz)
            wf(ix,iy,iz)  = 0.0
         enddo
         enddo
      enddo
c
c ------------- set initial random field to be
c               divergence free
c
      idum = -1 - myid
      do iz=izs,ize
c
c ----------- ampv and ampt are max amplitudes of random
c             velocity and temperature fields
c             make sure ampv is set if free convection so
c             that we have motions at first time step
c
         ampv = 0.0
         ampt = 0.10
c
c ------- simple random field scaled between -0.5 and 0.5
c
         sum_psi = 0.0
         do iy=iys,iye
         do ix=1,nnx
            psi(ix,iy) = ran1(idum)
            sum_psi = sum_psi + psi(ix,iy)
         enddo
         enddo
         sum_psi = sum_psi*fnxy
         call mpi_sum_xy(sum_psi,myid,iss,ise,1)
         do iy=iys,iye
         do ix=1,nnx
            psi(ix,iy) = psi(ix,iy) - sum_psi
            psix(ix,iy)     = psi(ix,iy)
            psiy(ix,iy,izs) = psi(ix,iy)
         enddo
         enddo
         call xderivp(psix(1,iys),trigx(1,1),xk(1),nnx,iys,iye)
         call yd_mpi(psiy(1,iys,izs),trigx(1,2),yk(1),
     +           nnx,nny,ixs,ixe,ix_s,ix_e,
     +           iys,iye,iy_s,iy_e,izs,izs,myid,ncpu_s,numprocs)
         vmaxx = 0.0
         do iy=iys,iye
         do ix=1,nnx
            vmag = sqrt(psix(ix,iy)**2 + psiy(ix,iy,izs)**2)
            if(vmag .gt. vmaxx) vmaxx = vmag
         enddo
         enddo
         facv = ampv/vmaxx
c
         if (z(iz) .le. 50.0) then
         do iy=iys,iye
         do ix=1,nnx
            u(ix,iy,iz)   = u(ix,iy,iz) - psiy(ix,iy,izs)*facv
            v(ix,iy,iz)   = v(ix,iy,iz) + psix(ix,iy)*facv
            t(ix,iy,1,iz) = t(ix,iy,1,iz) + psi(ix,iy)*ampt
         enddo
         enddo
         endif
c
         if(z(iz) .le. 250.0) then
         do iy=iys,iye
         do ix=1,nnx
            e(ix,iy,iz) = 0.4*(1.0 - z(iz)/250.0)**3
         enddo
         enddo
         endif
c
c ---------- check divergence of initial field
c
         do iy=iys,iye
         do ix=1,nnx
            uxx(ix,iy)     = uf(ix,iy,iz)
            vyy(ix,iy,izs) = vf(ix,iy,iz)
         enddo
         enddo
         call xderivp(uxx(1,iys),trigx(1,1),xk(1),nnx,iys,iye)
         call yd_mpi(vyy(1,iys,izs),trigx(1,2),yk(1),
     +           nnx,nny,ixs,ixe,ix_s,ix_e,
     +           iys,iye,iy_s,iy_e,izs,izs,myid,ncpu_s,numprocs)
         do iy=iys,iye
         do ix=1,nnx
            divz(iz) = divz(iz) + (uxx(ix,iy) + vyy(ix,iy,izs))**2
         enddo
         enddo
         divz(iz) = divz(iz)*fnxy
c
c -------- end z loop
c
      enddo
c
      call mpi_sum_z(divz(1),i_root,myid,nnz,1)
c
      if(l_debug) write(nprt,6000)
 6000 format(' check of divergence for initial state',/,
     +         ' iz ',5x,' divergence')
      if(l_debug) write(nprt,6100) (iz,divz(iz),iz=izs,ize)
 6100 format(i5,e15.6)
c
c ------------ fix for baroclinic and subsidence effects !!
c
c     do iz=izs,ize
c        ug(iz)=ugcont
c        vg(iz)=vgcont
c        if (.not.(ibrcl.eq.1)) go to 19988
c        if (.not.(iz.le.izi)) go to 19987
c        ug(iz)=0.
c        vg(iz)=0.
c 19987    continue
c 19988    continue
c        zz2=zz(iz)
c        wls(iz)=-divgls*zz2
c        if (.not.(iz.eq.1)) go to 19986
c        do ix=1,nnx
c        uls(ix)=divgls*(dx*float(ix-1)-xl*.5)
c        enddo
c     enddo
c     write(nprt,9)(uls(ix),ix=1,nnx)
c  9  format(1x,8e12.3)
c 19986 continue
c
      return
      end

      subroutine initialize_humidity
      use pars, only: nnx,nnz,izs,ize,iqv,domain_z,
     +                initial_boundary_layer_height,
     +                initial_specific_humidity,
     +                free_atmosphere_humidity_gradient
      use fields, only: t,r4
      use con_stats, only: zz
      implicit none
      integer :: k
      real :: height

      do k=izs-2,ize+2
         height = min(domain_z,zz(min(nnz,max(1,k))))
         t(1:nnx,:,iqv,k) = initial_specific_humidity +
     +      free_atmosphere_humidity_gradient *
     +      max(0.0,height - initial_boundary_layer_height)
      enddo
      r4(:,:,iqv,:) = 0.0
      end

      subroutine random_wt
c
c ----------- random conditions for a wind tunnel flow
c             made dimensionless by u_* and wavelength
c
      use pars
      use fields
      use fftwk
      use con_data
      use con_stats
      real psi(nnx,iys:iye), psix(nnx,iys:iye),
     +     psiy(nnx,iys:iye,izs:izs), uxx(nnx,iys:iye),
     +     vyy(nnx,iys:iye,izs:izs)
c
c ------------ note set nmatch in sr. iso so that
c              it is compatible with conditions here
c
      do iz=1,nnz
c        ug(iz)   = ugcont*(zz(iz)/zl)
         ug(iz)   = ugcont
         vg(iz)   = vgcont
         divz(iz) = 0.0
      enddo
c
CHECK
c
c     izi = (50*nnz)/100
c
      izi = min(100,nnz)
      zi  = z(izi)
c
      ustar_vk = surface_layer_ustar/vk
      do iz=izs,ize
         do iy=iys,iye
         do ix=1,nnx
            u(ix,iy,iz) = ustar_vk*
     +                    alog(zgrid_u(ix,iy,iz)/zo + 1.0)
            v(ix,iy,iz) = 0.0
            w(ix,iy,iz) = 0.0
            e(ix,iy,iz) = 0.0
         enddo
         enddo
         do iy=iys,iye
         do ix=1,nnx
            t(ix,iy,1,iz) = tsfcc(1)
         enddo
         enddo
         do iy=iys,iye
         do ix=1,nnx
            w(ix,iy,iz)   = 0.
            r1(ix,iy,iz)  = 0.
            r2(ix,iy,iz)  = 0.
            r3(ix,iy,iz)  = 0.
            r4(ix,iy,1,iz)= 0.
            r5(ix,iy,iz)  = 0.
            p(ix,iy,iz)   = 0.
            rj(ix,iy,iz)  = 0.
c
c ---------- flux velocities simple guess
c
c           uf(ix,iy,iz)  = u(ix,iy,iz)*gm(ix,iy,iz,1)
c           vf(ix,iy,iz)  = v(ix,iy,iz)*gm(ix,iy,iz,1)
c           wf(ix,iy,iz)  = u(ix,iy,iz)*gm(ix,iy,iz,2) +
c    +                      v(ix,iy,iz)*gm(ix,iy,iz,3)
            uf(ix,iy,iz)  = u(ix,iy,iz)
            vf(ix,iy,iz)  = v(ix,iy,iz)
            wf(ix,iy,iz)  = 0.0
         enddo
         enddo
      enddo
c
c ------------- set initial random field to be
c               divergence free
c
      idum = -1 - myid
      do iz=izs,ize
c
c ----------- ampv and ampt are max amplitudes of random
c             velocity and temperature fields
c             make sure ampv is set if free convection so
c             that we have motions at first time step
c             made dimensionless by ustar
c
         ampv = 3.000
         ampt = 0.90
c
c ------- simple random field scaled between -0.5 and 0.5
c
         sum_psi = 0.0
         do iy=iys,iye
         do ix=1,nnx
            psi(ix,iy) = ran1(idum)
            sum_psi = sum_psi + psi(ix,iy)
         enddo
         enddo
         sum_psi = sum_psi*fnxy
         call mpi_sum_xy(sum_psi,myid,iss,ise,1)
         do iy=iys,iye
         do ix=1,nnx
            psi(ix,iy) = psi(ix,iy) - sum_psi
            psix(ix,iy)     = psi(ix,iy)
            psiy(ix,iy,izs) = psi(ix,iy)
         enddo
         enddo
         call xderivp(psix(1,iys),trigx(1,1),xk(1),nnx,iys,iye)
         call yd_mpi(psiy(1,iys,izs),trigx(1,2),yk(1),
     +           nnx,nny,ixs,ixe,ix_s,ix_e,
     +           iys,iye,iy_s,iy_e,izs,izs,myid,ncpu_s,numprocs)
         vmaxx = 0.0
         do iy=iys,iye
         do ix=1,nnx
            vmag = sqrt(psix(ix,iy)**2 + psiy(ix,iy,izs)**2)
            if(vmag .gt. vmaxx) vmaxx = vmag
         enddo
         enddo
         facv = ampv/vmaxx
c
         if (z(iz) .le. 0.5*zl) then
         do iy=iys,iye
         do ix=1,nnx
            u(ix,iy,iz)   = u(ix,iy,iz) - psiy(ix,iy,izs)*facv
            v(ix,iy,iz)   = v(ix,iy,iz) + psix(ix,iy)*facv
            t(ix,iy,1,iz) = t(ix,iy,1,iz) + psi(ix,iy)*ampt
            uf(ix,iy,iz)  = u(ix,iy,iz)
            vf(ix,iy,iz)  = v(ix,iy,iz)
         enddo
         enddo
         endif
c
         if(z(iz) .le. 0.2*zl) then
         do iy=iys,iye
         do ix=1,nnx
c           e(ix,iy,iz) = 0.4*(1.0 - z(iz)/zl)**3
            e(ix,iy,iz) = 0.05*(1.0 - z(iz)/zl)**3
         enddo
         enddo
         endif
c
c ---------- check divergence of initial field
c
         do iy=iys,iye
         do ix=1,nnx
            uxx(ix,iy)     = uf(ix,iy,iz)
            vyy(ix,iy,izs) = vf(ix,iy,iz)
         enddo
         enddo
         call xderivp(uxx(1,iys),trigx(1,1),xk(1),nnx,iys,iye)
         call yd_mpi(vyy(1,iys,izs),trigx(1,2),yk(1),
     +           nnx,nny,ixs,ixe,ix_s,ix_e,
     +           iys,iye,iy_s,iy_e,izs,izs,myid,ncpu_s,numprocs)
         do iy=iys,iye
         do ix=1,nnx
            divz(iz) = divz(iz) + (uxx(ix,iy) + vyy(ix,iy,izs))**2
         enddo
         enddo
         divz(iz) = divz(iz)*fnxy
c
c -------- end z loop
c
      enddo
c
      call mpi_sum_z(divz(1),i_root,myid,nnz,1)
c
      if(l_debug) write(nprt,6000)
 6000 format(' check of divergence for initial state',/,
     +         ' iz ',5x,' divergence')
      if(l_debug) write(nprt,6100) (iz,divz(iz),iz=izs,ize)
 6100 format(i5,e15.6)
c
      return
      end

      subroutine random_f
c
c ---------- example of using given (sparse) initial
c            sounding profiles (FIX for ncpu_s).
c
      use pars
      use fields
      use fftwk
      use con_data
      use con_stats
      real psi(nnx,iys:iye), psix(nnx,iys:iye),
     +     psiy(nnx,iys:iye,izs:izs), uxx(nnx,iys:iye),
     +     vyy(nnx,iys:iye,izs:izs)
c
      parameter (nt=12, nz=11)
      real zg(nz), u_i(nz,nt), v_i(nz,nt), theta_i(nz,nt)
      real ui_temp(nz), vi_temp(nz), ti_temp(nz)
      real time_g(nt)
c
      data time_g /
     +  0.0000E+00,  0.3600E+04,  0.7200E+04,  0.1080E+05,  0.1440E+05,
     +  0.1800E+05,  0.2160E+05,  0.2520E+05,  0.2880E+05,  0.3240E+05,
     +  0.3600E+05,  0.3960E+05
     +/
      data zg /
     +  0.1000E+02,  0.3000E+02,  0.5500E+02,  0.9000E+02,  0.1400E+03,
     +  0.2150E+03,  0.3300E+03,  0.5000E+03,  0.7500E+03,  0.1100E+04,
     +  0.1600E+04
     +/
      data u_i /
     + -0.1510E+01, -0.1560E+01, -0.1580E+01, -0.1580E+01, -0.1560E+01,
     + -0.1530E+01, -0.1510E+01, -0.9000E+00, -0.1390E+01, -0.1220E+01,
     + -0.5100E+00,
     + -0.1090E+01, -0.1110E+01, -0.1120E+01, -0.1120E+01, -0.1030E+01,
     + -0.9900E+00, -0.9500E+00, -0.6200E+00, -0.1230E+01, -0.9400E+00,
     +  0.2800E+00,
     + -0.9100E+00, -0.9200E+00, -0.9100E+00, -0.9000E+00, -0.8800E+00,
     + -0.8400E+00, -0.8000E+00, -0.6500E+00, -0.1510E+01, -0.1070E+01,
     +  0.2400E+00,
     + -0.8900E+00, -0.8900E+00, -0.8900E+00, -0.8800E+00, -0.8700E+00,
     + -0.8500E+00, -0.8100E+00, -0.7000E+00, -0.1830E+01, -0.8400E+00,
     +  0.3500E+00,
     + -0.1250E+01, -0.1260E+01, -0.1260E+01, -0.1250E+01, -0.1240E+01,
     + -0.1220E+01, -0.1160E+01, -0.8800E+00, -0.1980E+01, -0.1900E+00,
     +  0.7500E+00,
     + -0.1800E+01, -0.1810E+01, -0.1820E+01, -0.1820E+01, -0.1800E+01,
     + -0.1780E+01, -0.1710E+01, -0.1150E+01, -0.1960E+01,  0.3900E+00,
     +  0.9200E+00,
     + -0.2110E+01, -0.2130E+01, -0.2140E+01, -0.2140E+01, -0.2130E+01,
     + -0.2110E+01, -0.2050E+01, -0.9300E+00, -0.1400E+01,  0.8800E+00,
     +  0.9600E+00,
     + -0.2250E+01, -0.2280E+01, -0.2290E+01, -0.2300E+01, -0.2290E+01,
     + -0.2260E+01, -0.2070E+01, -0.4000E-01, -0.1600E+00,  0.1440E+01,
     +  0.1190E+01,
     + -0.2160E+01, -0.2200E+01, -0.2220E+01, -0.2220E+01, -0.2220E+01,
     + -0.2190E+01, -0.1610E+01,  0.1470E+01,  0.1420E+01,  0.2050E+01,
     +  0.1610E+01,
     + -0.2230E+01, -0.2270E+01, -0.2290E+01, -0.2300E+01, -0.2300E+01,
     + -0.2260E+01, -0.1350E+01,  0.2480E+01,  0.2380E+01,  0.2320E+01,
     +  0.1740E+01,
     + -0.1890E+01, -0.1930E+01, -0.1950E+01, -0.1950E+01, -0.1940E+01,
     + -0.1890E+01, -0.1120E+01,  0.3010E+01,  0.3030E+01,  0.2800E+01,
     +  0.2000E+01,
     + -0.1210E+01, -0.1230E+01, -0.1240E+01, -0.1230E+01, -0.1210E+01,
     + -0.1140E+01, -0.4600E+00,  0.3320E+01,  0.3510E+01,  0.3420E+01,
     +  0.2340E+01
     +/
      data v_i /
     +  0.4800E+00,  0.5100E+00,  0.5300E+00,  0.5700E+00,  0.6900E+00,
     +  0.7300E+00,  0.7600E+00,  0.1410E+01, -0.4200E+00, -0.3060E+01,
     + -0.3500E+01,
     +  0.7800E+00,  0.8100E+00,  0.8400E+00,  0.8900E+00,  0.1060E+01,
     +  0.1110E+01,  0.1130E+01,  0.1190E+01, -0.1040E+01, -0.2900E+01,
     + -0.3440E+01,
     +  0.3000E+00,  0.3200E+00,  0.3400E+00,  0.3800E+00,  0.4800E+00,
     +  0.5300E+00,  0.5800E+00,  0.5300E+00, -0.1330E+01, -0.2040E+01,
     + -0.2830E+01,
     + -0.2700E+00, -0.2600E+00, -0.2400E+00, -0.2200E+00, -0.1800E+00,
     + -0.1300E+00, -0.5000E-01,  0.1000E+00, -0.1170E+01, -0.1100E+01,
     + -0.2370E+01,
     + -0.5500E+00, -0.5400E+00, -0.5300E+00, -0.5100E+00, -0.4800E+00,
     + -0.4100E+00, -0.2600E+00,  0.1700E+00, -0.4200E+00, -0.2200E+00,
     + -0.2080E+01,
     + -0.2700E+00, -0.2600E+00, -0.2500E+00, -0.2400E+00, -0.2100E+00,
     + -0.1600E+00, -0.1000E-01,  0.8500E+00,  0.9700E+00,  0.3500E+00,
     + -0.2250E+01,
     +  0.5300E+00,  0.5400E+00,  0.5600E+00,  0.5700E+00,  0.6000E+00,
     +  0.6500E+00,  0.7600E+00,  0.1960E+01,  0.2280E+01,  0.3600E+00,
     + -0.2590E+01,
     +  0.1590E+01,  0.1630E+01,  0.1650E+01,  0.1680E+01,  0.1720E+01,
     +  0.1780E+01,  0.2010E+01,  0.3260E+01,  0.3110E+01,  0.1600E+00,
     + -0.2580E+01,
     +  0.2560E+01,  0.2620E+01,  0.2660E+01,  0.2690E+01,  0.2740E+01,
     +  0.2830E+01,  0.3400E+01,  0.4030E+01,  0.3030E+01, -0.7000E-01,
     + -0.2320E+01,
     +  0.3500E+01,  0.3600E+01,  0.3650E+01,  0.3700E+01,  0.3750E+01,
     +  0.3860E+01,  0.4580E+01,  0.4100E+01,  0.2450E+01,  0.6000E-01,
     + -0.1770E+01,
     +  0.4500E+01,  0.4640E+01,  0.4700E+01,  0.4760E+01,  0.4830E+01,
     +  0.4930E+01,  0.5420E+01,  0.3960E+01,  0.2000E+01,  0.5000E+00,
     + -0.1150E+01,
     +  0.5290E+01,  0.5470E+01,  0.5550E+01,  0.5620E+01,  0.5690E+01,
     +  0.5790E+01,  0.6070E+01,  0.4000E+01,  0.1910E+01,  0.9700E+00,
     + -0.5600E+00
     +/
      data theta_i /
     +  0.2936E+03,  0.2936E+03,  0.2937E+03,  0.2937E+03,  0.2938E+03,
     +  0.2942E+03,  0.2948E+03,  0.2980E+03,  0.3027E+03,  0.3092E+03,
     +  0.3186E+03,
     +  0.2937E+03,  0.2937E+03,  0.2937E+03,  0.2938E+03,  0.2939E+03,
     +  0.2942E+03,  0.2946E+03,  0.2978E+03,  0.3024E+03,  0.3090E+03,
     +  0.3184E+03,
     +  0.2939E+03,  0.2939E+03,  0.2939E+03,  0.2939E+03,  0.2939E+03,
     +  0.2941E+03,  0.2944E+03,  0.2976E+03,  0.3023E+03,  0.3089E+03,
     +  0.3182E+03,
     +  0.2940E+03,  0.2939E+03,  0.2939E+03,  0.2939E+03,  0.2939E+03,
     +  0.2941E+03,  0.2943E+03,  0.2975E+03,  0.3022E+03,  0.3087E+03,
     +  0.3181E+03,
     +  0.2940E+03,  0.2940E+03,  0.2939E+03,  0.2939E+03,  0.2939E+03,
     +  0.2940E+03,  0.2942E+03,  0.2974E+03,  0.3021E+03,  0.3086E+03,
     +  0.3180E+03,
     +  0.2941E+03,  0.2940E+03,  0.2940E+03,  0.2940E+03,  0.2941E+03,
     +  0.2941E+03,  0.2941E+03,  0.2973E+03,  0.3019E+03,  0.3085E+03,
     +  0.3179E+03,
     +  0.2942E+03,  0.2942E+03,  0.2942E+03,  0.2942E+03,  0.2941E+03,
     +  0.2941E+03,  0.2941E+03,  0.2973E+03,  0.3020E+03,  0.3086E+03,
     +  0.3179E+03,
     +  0.2943E+03,  0.2943E+03,  0.2943E+03,  0.2943E+03,  0.2943E+03,
     +  0.2943E+03,  0.2943E+03,  0.2975E+03,  0.3022E+03,  0.3087E+03,
     +  0.3181E+03,
     +  0.2945E+03,  0.2945E+03,  0.2945E+03,  0.2945E+03,  0.2945E+03,
     +  0.2944E+03,  0.2946E+03,  0.2978E+03,  0.3025E+03,  0.3090E+03,
     +  0.3184E+03,
     +  0.2947E+03,  0.2947E+03,  0.2947E+03,  0.2947E+03,  0.2946E+03,
     +  0.2946E+03,  0.2949E+03,  0.2980E+03,  0.3027E+03,  0.3093E+03,
     +  0.3187E+03,
     +  0.2949E+03,  0.2949E+03,  0.2949E+03,  0.2948E+03,  0.2948E+03,
     +  0.2948E+03,  0.2950E+03,  0.2982E+03,  0.3028E+03,  0.3094E+03,
     +  0.3188E+03,
     +  0.2950E+03,  0.2950E+03,  0.2950E+03,  0.2950E+03,  0.2950E+03,
     +  0.2950E+03,  0.2950E+03,  0.2982E+03,  0.3029E+03,  0.3095E+03,
     +  0.3188E+03
     +/
c
      save time_g, zg, u_i, v_i, theta_i
c
c --------- find time location of initial profiles
c
      call lterp(nt,time_g,t_factor,jt,jtp1,t_weit)
c
      do iz=1,nz
         ui_temp(iz) = u_i(iz,jt)*(1.0 - t_weit) +
     +                 u_i(iz,jtp1)*t_weit
         vi_temp(iz) = v_i(iz,jt)*(1.0 - t_weit) +
     +                 v_i(iz,jtp1)*t_weit
         ti_temp(iz) = theta_i(iz,jt)*(1.0 - t_weit) +
     +                 theta_i(iz,jtp1)*t_weit
      enddo
c
c ----------- interpolate vertically
c
      do iz=izs,ize
         call lterp(nz,zg,zz(iz),kk,kkp1,v_weit)
         u_temp = ui_temp(kk)*(1.0 - v_weit) +
     +            ui_temp(kkp1)*v_weit
         v_temp = vi_temp(kk)*(1.0 - v_weit) +
     +            vi_temp(kkp1)*v_weit
         theta_temp = ti_temp(kk)*(1.0 - v_weit) +
     +            ti_temp(kkp1)*v_weit
c
         do iy=iys,iye
         do ix=1,nnx
            u(ix,iy,iz)   = u_temp
            v(ix,iy,iz)   = v_temp
            t(ix,iy,1,iz) = theta_temp
            w(ix,iy,iz)   = 0.
            r1(ix,iy,iz)  = 0.
            r2(ix,iy,iz)  = 0.
            r3(ix,iy,iz)  = 0.
            r4(ix,iy,1,iz)= 0.
            r5(ix,iy,iz)  = 0.
         enddo
         enddo
      enddo
c
c ------------- set initial random field to be
c               divergence free
c
      idum = -1
      do iz=izs,ize
         if (iz.le.8) then
c
c ----------- ampv and ampt are max amplitudes of random
c             velocity and temperature fields
c
         ampv = 0.5
         ampt = 0.1
c
c ------- simple random field scaled between 0 and 1
c
         do iy=iys,iye
         do ix=1,nnx
            psi(ix,iy) = ran1(idum)
         enddo
         enddo
c
         do iy=iys,iye
         do ix=1,nnx
            psix(ix,iy) = psi(ix,iy)
            psiy(ix,iy,izs) = psi(ix,iy)
         enddo
         enddo
         call xderivp(psix(1,iys),trigx(1,1),xk(1),nnx,iys,iye)
         call yd_mpi(psiy(1,iys,izs),trigx(1,2),yk(1),
     +           nnx,nny,ixs,ixe,ix_s,ix_e,
     +           iys,iye,iy_s,iy_e,izs,izs,myid,ncpu_s,numprocs)
c
         vmaxx = 0.0
         do iy=iys,iye
         do ix=1,nnx
            vmag = sqrt(psix(ix,iy)**2 + psiy(ix,iy,izs)**2)
            if(vmag .gt. vmaxx) vmaxx = vmag
         enddo
         enddo
         facv = ampv/vmaxx
         do iy=iys,iye
         do ix=1,nnx
            u(ix,iy,iz)   = u(ix,iy,iz) - psiy(ix,iy,izs)*facv
            v(ix,iy,iz)   = v(ix,iy,iz) + psix(ix,iy)*facv
            t(ix,iy,1,iz) = t(ix,iy,1,iz) + psi(ix,iy)*ampt
            e(ix,iy,iz)   = 1.0
         enddo
         enddo
         endif
c
c ---------- check divergence of initial field
c
         do iy=iys,iye
         do ix=1,nnx
            uxx(ix,iy)     = u(ix,iy,iz)
            vyy(ix,iy,izs) = v(ix,iy,iz)
         enddo
         enddo
         call xderivp(uxx(1,iys),trigx(1,1),xk(1),nnx,iys,iye)
         call yd_mpi(vyy(1,iys,izs),trigx(1,2),yk(1),
     +           nnx,nny,ixs,ixe,ix_s,ix_e,
     +           iys,iye,iy_s,iy_e,izs,izs,myid,ncpu_s,numprocs)
         do iy=iys,iye
         do ix=1,nnx
            divz(iz) = divz(iz) + (uxx(ix,iy) + vyy(ix,iy,izs))**2
         enddo
         enddo
         divz(iz) = divz(iz)*fnxy
c
c -------- end z loop
c
      enddo
c
      call mpi_sum_z(divz(1),i_root,myid,nnz,1)
c
      if(l_debug) write(nprt,6000)
 6000 format(' check of divergence for initial state',/,
     +         ' iz ',5x,' divergence')
      if(l_debug) write(nprt,6100) (iz,divz(iz),iz=izs,ize)
 6100 format(i5,e15.6)
c
c ------------ fix for baroclinic and subsidence effects !!
c
c     do iz=izs,ize
c        ug(iz)=ugcont
c        vg(iz)=vgcont
c        if (.not.(ibrcl.eq.1)) go to 19988
c        if (.not.(iz.le.izi)) go to 19987
c        ug(iz)=0.
c        vg(iz)=0.
c 19987    continue
c 19988    continue
c        zz2=zz(iz)
c        wls(iz)=-divgls*zz2
c        if (.not.(iz.eq.1)) go to 19986
c        do ix=1,nnx
c        uls(ix)=divgls*(dx*float(ix-1)-xl*.5)
c        enddo
c     enddo
c     write(nprt,9)(uls(ix),ix=1,nnx)
c  9  format(1x,8e12.3)
c 19986 continue
c
      return
      end

      subroutine randoc
c
c -------- random initial conditions for an
c          ocean simulation
c
      use pars
      use fields
      use fftwk
      use con_data
      use con_stats
      real psi(nnx,iys:iye), psix(nnx,iys:iye),
     +     psiy(nnx,iys:iye,izs:izs), uxx(nnx,iys:iye),
     +     vyy(nnx,iys:iye,izs:izs)
c
      izi=(5*nnz)/20
      zi=z(izi)
      tmixed = 283.0
      do iz=izs,ize
         if (iz.le.izi) then
            do iy=iys,iye
            do ix=1,nnx
               u(ix,iy,iz)   = ugcont-ugal
               v(ix,iy,iz)   = vgcont
               w(ix,iy,iz)   = 0.0
               t(ix,iy,1,iz) = tmixed
               e(ix,iy,iz)   = 0.0
            enddo
            enddo
         endif
         if (iz.gt.izi) then
            do iy=iys,iye
            do ix=1,nnx
               u(ix,iy,iz)   = ugcont-ugal
               v(ix,iy,iz)   = vgcont
               w(ix,iy,iz)   = 0.0
               t(ix,iy,1,iz) = tmixed + dtdzf(1)*(zz(iz)-zi)
               e(ix,iy,iz)   = 0.0
            enddo
            enddo
         endif
         do iy=iys,iye
         do ix=1,nnx
            w(ix,iy,iz)    = 0.0
            r1(ix,iy,iz)   = 0.0
            r2(ix,iy,iz)   = 0.0
            r3(ix,iy,iz)   = 0.0
            r4(ix,iy,1,iz) = 0.0
            r5(ix,iy,iz)   = 0.0
         enddo
         enddo
      enddo
c
c ------------- set initial random field to be
c               divergence free
c
      idum = -1
      do iz=izs,ize
      if (iz.le.4) then
c
c ----------- ampv and ampt are max amplitudes of random
c             velocity and temperature fields
c
         ampv = 0.01
c        ampt = 0.00
         ampt = 0.0001
c
c ------- simple random field scaled between 0 and 1
c
         do iy=iys,iye
         do ix=1,nnx
            psi(ix,iy) = ran1(idum)
         enddo
         enddo
c
         do iy=iys,iye
         do ix=1,nnx
            psix(ix,iy) = psi(ix,iy)
            psiy(ix,iy,izs) = psi(ix,iy)
         enddo
         enddo
         call xderivp(psix(1,iys),trigx(1,1),xk(1),nnx,iys,iye)
         call yd_mpi(psiy(1,iys,izs),trigx(1,2),yk(1),
     +           nnx,nny,ixs,ixe,ix_s,ix_e,
     +           iys,iye,iy_s,iy_e,izs,izs,myid,ncpu_s,numprocs)
c
         vmaxx = 0.0
         do iy=iys,iye
         do ix=1,nnx
            vmag = sqrt(psix(ix,iy)**2 + psiy(ix,iy,izs)**2)
            if(vmag .gt. vmaxx) vmaxx = vmag
         enddo
         enddo
         facv = ampv/vmaxx
         do iy=iys,iye
         do ix=1,nnx
            u(ix,iy,iz) = u(ix,iy,iz) - psiy(ix,iy,izs)*facv
            v(ix,iy,iz) = v(ix,iy,iz) + psix(ix,iy)*facv
            t(ix,iy,1,iz) = t(ix,iy,1,iz) + psi(ix,iy)*ampt
            e(ix,iy,iz) = 0.0001
         enddo
         enddo
      endif
c
c ---------- check divergence of initial field
c
         do iy=iys,iye
         do ix=1,nnx
            uxx(ix,iy) = u(ix,iy,iz)
            vyy(ix,iy,izs) = v(ix,iy,iz)
         enddo
         enddo
         call xderivp(uxx(1,iys),trigx(1,1),xk(1),nnx,iys,iye)
         call yd_mpi(vyy(1,iys,izs),trigx(1,2),yk(1),
     +           nnx,nny,ixs,ixe,ix_s,ix_e,
     +           iys,iye,iy_s,iy_e,izs,izs,myid,ncpu_s,numprocs)
         do iy=iys,iye
         do ix=1,nnx
            divz(iz) = divz(iz) + (uxx(ix,iy) + vyy(ix,iy,izs))**2
         enddo
         enddo
         divz(iz) = divz(iz)*fnxy
c
c -------- end z loop
c
      enddo
c
      call mpi_sum_z(divz(1),i_root,myid,nnz,1)
c
      if(l_debug) write(nprt,6000)
 6000 format(' check of divergence for initial state',/,
     +         ' iz ',5x,' divergence')
      if(l_debug) write(nprt,6100) (iz,divz(iz),iz=izs,ize)
 6100 format(i5,e15.6)
c
      do iz=izs,ize
         ug(iz)=ugcont
         vg(iz)=vgcont
      enddo
c
      return
      end

      subroutine pbltop(itop)
c
c ---------- get estimate of pbl top
c
c            method = 0, min of wt flux
c                        (good for buoyancy cases)
c            method = 1, uw flux less than critical value
c                        (good for ekman cases)
c            method = 2, running t average exceeds criterion
c                        (good for neutral cases with capping
c                         inversions)
c            method = 3, maximum gradient in temperature field
c                        (good for finding local zi see jas paper)
c                        with minimum search height (sr. setup)
c
c ------------ if method uses average statistics then only root
c              process need find zi
c
      use pars
      use fields
      use con_data
      use con_stats
      real trun(maxnz)
      include 'mpif.h'
      real gradloc(2,nnx,nny), gradmax(2,nnx,nny)
      external get_zi
c
      if(method .le. 2 .and. l_root) then
c
      sgn = 1.0
      if(iocean .eq. 1) sgn = 1.0
      if (method .le. 0 .or. method .gt. 2) then
         itop=1
         wttot=wtle(1,1)+wtsb(1,1)
         wtmin=wttot*sgn
         do iz=2,nnz
            wttot=(wtle(iz,1)+wtsb(iz,1))*sgn
            if (wttot.le.wtmin) then
               itop=iz
               wtmin=wttot
            endif
         enddo
         zi=z(itop)
      else if (method .eq. 1) then
         itop = 1
         crit = 0.05
         uwsf = utau*utau
         do iz=1,nnzm1
               uwtot = (uwle(iz) + uwsb(iz))**2 +
     $                 (vwle(iz) + vwsb(iz))**2
               uwtot = sqrt(uwtot)
               if(uwtot/uwsf .gt. crit) then
                  itop=iz
               endif
         enddo
         zi=z(itop)
      else if (method .eq. 2) then
         trun(1) = txym(1,1)
         do iz=2,nnz
             weight = z(iz-1)/z(iz)
             trun(iz) = trun(iz-1)*weight + (1.0-weight)*txym(iz,1)
         enddo
         itop = 1
         tcrit = 0.25
         if(iocean .eq. 1) tcrit = 0.1
         do iz=2,nnz
                if(txym(iz,1) .gt. (trun(iz) + tcrit)) then
                  itop = iz
                  go to 320
                endif
         enddo
  320    continue
         zi=z(itop)
      endif
      do iy=1,nny
      do ix=1,nnx
         gradmax(2,ix,iy) = zi
      enddo
      enddo
c
c ----------- use gradient method, every process computes
c
      elseif(method .eq. 3) then
c
c ---------------- get local zi from gradient in temperaure field
c
c     dz_i = dzu_i(izs+1)
c     do iy=1,nny
c     do ix=1,nnx
c        gradloc(1,ix,iy) = (t(ix,iy,1,izs+1) - t(ix,iy,1,izs))*dz_i
c        gradloc(2,ix,iy) = z(izs)
c     enddo
c     enddo
c
c ------- similar to zeroing the stat array in sr. mean_stat
c
      do iy=1,nny
      do ix=1,nnx
         gradloc(1,ix,iy) = 0.0
         gradloc(2,ix,iy) = z(iz_min)
      enddo
      enddo
c
c ------------- now all z in this process
c
      if(iz_min .le. ize) then
      do iz=max(izs,iz_min),ize
         izp1 = iz + 1
         do iy=iys,iye
         do ix=1,nnx
            grad = (t(ix,iy,1,izp1) - t(ix,iy,1,iz))*dzu_i(izp1)
            if(grad .gt. gradloc(1,ix,iy)) then
               gradloc(1,ix,iy) = grad
               gradloc(2,ix,iy) = z(iz)
            endif
         enddo
         enddo
      enddo
      endif
c
c     call mpi_reduce(gradloc,gradmax,2*nnx*nny,mpi_real8,ziloc,
c    +                i_root,mpi_comm_world,ierror)
c
c ----------- alternate version using already defined function in mpi
c             passes 2 real8 variables
c
      call mpi_reduce(gradloc,gradmax,nnx*nny,mpi_2double_precision,
     +                mpi_maxloc,i_root,mpi_comm_world,ierror)
c
c ------------ get average on root process
c
      if(l_root) then
         zi_avg = 0.0
         do iy=1,nny
         do ix=1,nnx
            zi_avg = zi_avg + gradmax(2,ix,iy)
         enddo
         enddo
         zi = zi_avg*fnxy
         itop = 1
         do k=1,nnz-1
            if(zi .gt. z(k) .and. zi .le. z(k+1)) then
              itop = k
            endif
         enddo
      endif
c
      endif
c
c -------- send average zi everywhere
c
      call mpi_bcast(zi,1,mpi_real8,
     +              i_root,mpi_comm_world,ierr)
c
      if(iocean .ne. 1) then
         do iz=1,nnz
            if(zi .ge. z(iz) .and.
     +         zi .lt. z(iz+1)) itop = iz
         enddo
      else
         do iz=1,nnz
            if(zi .le. z(iz) .and.
     +         zi .gt. z(iz+1)) itop = iz
         enddo
      endif
c
c ---------- get zi/L
c
      hol = zi/amonin
c
c     if(l_root) write(6,7001) myid,zi,itop
 7001 format(' 7001 in pbltop myid = ',i4,' zi = ',e15.6,
     +       ' itop = ',i3)
c
      return
      end

      subroutine get_zi(gradmax,gradout,len,itype)
c
      use pars
      real gradmax(*), gradout(*)
c
c     write(nprt,2001) myid, len
c2001 format(' 2001 in get_zi myid = ',i4,' len = ',i8)
c     write(nprt,2002) (i,gradmax(i),gradmax(i+1),i=1,len,2)
c2002 format(' i ',5x,' grad ',5x,' location ',/,
c    +      (i5,2e15.6))
c
      do i=1,len,2
         if(gradmax(i) .gt. gradout(i)) then
              gradout(i)   = gradmax(i)
              gradout(i+1) = gradmax(i+1)
         endif
      enddo
c
      return
      end

      subroutine sponge
c
c -------- get sponge layer coefficient for all equations
c          with quadratic variation in z
c
c     inputs: sigma_z height where sponge starts
c             Brunt-Vassala inputs
c             fac = factor multiplying inverse Brunt-Vassala time scale
c             fac > 1 time scale is shorter than 2pi/N
c             fac < 1 time scale is longer than  2pi/N
c             sigma_max max value of sponge
c
      use pars
      use fields
      use con_data
      use con_stats
c
c     allocate(sigma_w(nnz), sigma_u(nnz))
c
      fac       = 0.22
c     fac       = 0.5
c
c -------- atmospheric value
c
      fac       = 1.1
c
      bv        = sqrt(batag*dtdzf(1))
      sigma_max = fac*bv/(8.0*atan(1.0))
      sigma_z   = 0.8*zl
      sgn       = 1.0
c
      if(i_sponge == 0) then
         sigma_max = 0.0
      endif
c
      if(iocean == 1) sgn = -1.0
      do k=1,nnz
         if(sgn*z(k) >= sgn*sigma_z) then
           ell   = (z(k) - sigma_z)/(zl - sigma_z)
           sigma_w(k) = ell*ell*sigma_max
         else
           sigma_w(k) = 0.0
         endif
      enddo
      do k=2,nnz
         sigma_u(k) = 0.5*(sigma_w(k) + sigma_w(k-1))
      enddo
      sigma_u(1) = 0.0
c
      if(l_root) then
         write(6,5900) fac, dtdzf(1), bv, sigma_max, sigma_z
 5900    format('5900: Sr. Sponge',/,
     +          '      Fac          = ',e15.6,/,
     +          '      dth/dz       = ',e15.6,/,
     +          '      BV frequency = ',e15.6,/,
     +          '      Sigma max    = ',e15.6,/,
     +          '      Sigma z      = ',e15.6)
         write(6,6000) (k,z(k),sigma_w(k),sigma_u(k),k=1,nnz)
 6000    format(' k ',5x,' zw ',5x,' Sigma w ',5x,' Sigma u',/,
     +         (i5,3e15.6))
      endif
c
      return
      end

      subroutine xy_stats
c
c ------------ get statistics.
c              fluxes that appear in transformed equations
c              are based on (UF,VF,WF-Z_t) located at cell centers
c              and upper cell face.
c
c              f_avg = [\int \int f * fac dx dy]/area
c              fac   = [sqrt(zeta_x^2 + zeta_y^2 + zeta_z^2]/J
c
      use pars
      use fields
      use con_data
      use con_stats
      use moisture, only: rh,humidity_reference_state,
     +                    virtual_temperature_increment
      include 'mpif.h'
      integer istatus(mpi_status_size)
c
c ------- indices for indexing array stat(.,.)
c         js = number of non-scalar stats
c         ns = number of scalar stats
c
      parameter(js = 21, ns = 6, nstat = js + ns*nscl)
      real stat(1:nnz,nstat), buf(4)
      real :: level_pressure, exner_factor
c
c -------- stat(.,1) = u*u = ups
c          stat(.,2) = v*v = vps
c          stat(.,3) = w*w = wps
c          stat(.,4) = w**3 = wcube
c          stat(.,5) = w**4 = wfour
c          stat(.,6) = resolved tke at zu = englez
c          stat(.,7) = sgs e at zu = engsbz
c          stat(.,8) = sgs e at zu = eavg
c          stat(.,9) = resolved uw_f at zw = uwle
c          stat(.,10) = resolved vw_f at zw = vwle
c          stat(.,11) = resolved uw at zu = uwcle
c          stat(.,12) = resolved vw at zu = vwcle
c          stat(.,13) = form drag in x direction at zu
c          stat(.,14) = form drag in y direction at zu
c          stat(.,15) = x form drag at zw correlated with surface [p(z)*z_xi(1)]
c          stat(.,16) = y form drag at zw correlated with surface [p(z)*z_eta(1)]
c          stat(.,17) = resolved w*w_f flux at zw = wwle
c          stat(.,18) = relative humidity at zu
c          stat(.,19) = flux of virtual-temperature increment
c          stat(.,20) = face velocity, for removing mean transport
c          stat(.,21) = virtual-temperature increment at the face
c          stat(.,m1) = resolved scalar flux w_ft at zw = wtle
c          stat(.,m2) = resolved scalar flux u_ft at zu = utle
c          stat(.,m3) = resolved scalar flux v_ft at zu = vtle
c          stat(.,m4) = scalar t*t at zu = tps
c          stat(.,m5) = scalar t*t*t at zu = tcube
c          stat(.,m6) = resolved scalar flux wct at zu = wctle
c
c ------- add ize+1 data to each myid
c
      call fix_wf_flux
c
c --------- use a trick with mpi reduce over all z to get averages
c           by setting stat array = 0 for all z on each process
c
      do i=1,nstat
      do k=1,nnz
         stat(k,i) = 0.0
      enddo
      enddo
c
c -------- indices for scalars
c
      m1 = js
      m2 = js + nscl
      m3 = js + 2*nscl
      m4 = js + 3*nscl
      m5 = js + 4*nscl
      m6 = js + 5*nscl
c
      sgn = 1.0
      if(iocean .eq. 1 .and. iupwnd .eq. 1) sgn = -1.0
c
      do k=izs,ize
c
      kp2 = k + 2
      kp1 = k + 1
      km1 = k - 1
c
c ------- simple average along coordinate lines
c
      do j=iys,iye
      do i=1,nnx
         stat(k,1) = stat(k,1) + (u(i,j,k) - uxym(k))**2
         stat(k,2) = stat(k,2) + (v(i,j,k) - vxym(k))**2
         stat(k,3) = stat(k,3) + (w(i,j,k) - wxym(k))**2
         stat(k,4) = stat(k,4) + (w(i,j,k) - wxym(k))**3
         stat(k,5) = stat(k,5) + (w(i,j,k) - wxym(k))**4
         stat(k,6) = stat(k,6) +
     +                ((w(i,j,k)- wxym(k))**2 +
     +                 (u(i,j,k)- uxym(k))**2 +
     +                 (v(i,j,k)- vxym(k))**2)*0.5
c
         stat(k,7) = stat(k,7) + e(i,j,k)
         stat(k,8) = stat(k,8) + e(i,j,k)
c        stat(k,9) = stat(k,9) + 0.5*wf(i,j,k)*
c    +               (u(i,j,k)-uxym(k) + u(i,j,kp1) - uxym(kp1))
c        stat(k,10) = stat(k,10) + 0.5*wf(i,j,k)*
c    +               (v(i,j,k)-vxym(k) + v(i,j,kp1) - vxym(kp1))
c
         u_avg_u = (u(i,j,k)-uxym(k))*weitm(k) +
     +             (u(i,j,kp1)-uxym(kp1))*weit(k)
         stat(k,9) = stat(k,9) + wf(i,j,k)*u_avg_u
c
         v_avg_u = (v(i,j,k)-vxym(k))*weitm(k) +
     +             (v(i,j,kp1)-vxym(kp1))*weit(k)
         stat(k,10) = stat(k,10) + wf(i,j,k)*v_avg_u
c
         stat(k,11) = stat(k,11) + (w(i,j,k)-wxym(k))*
     +                           (u(i,j,k)-uxym(k))
         stat(k,12) = stat(k,12) + (w(i,j,k)-wxym(k))*
     +                             (v(i,j,k)-vxym(k))
c
c --------- get drag [p(z)*z_xi(z), p(z)*z_eta(z)]
c
         stat(k,13) = stat(k,13) + p(i,j,k)*gm(i,j,k,1)*gm(i,j,k,2)
         stat(k,14) = stat(k,14) + p(i,j,k)*gm(i,j,k,1)*gm(i,j,k,3)
c
c --------- get drag [p(z)*z_xi(1), p(z)*z_eta(1)] at zw points
c
c        stat(k,15) = stat(k,15) + p(i,j,k)*gms(i,j,1)*gms(i,j,2)
c
         stat(k,15) = stat(k,15) +
     +                weit(k)*p(i,j,kp1)*gm(i,j,kp1,1)*gm(i,j,kp1,2)
     +              + weitm(k)*p(i,j,k)*gm(i,j,k,1)*gm(i,j,k,2)
c
c        stat(k,16) = stat(k,16) + p(i,j,k)*gms(i,j,1)*gms(i,j,3)
c
         stat(k,16) = stat(k,16) +
     +                weit(k)*p(i,j,kp1)*gm(i,j,kp1,1)*gm(i,j,kp1,3)
     +              + weitm(k)*p(i,j,k)*gm(i,j,k,1)*gm(i,j,k,3)
c
         stat(k,17) = stat(k,17) + 0.5*wf(i,j,k)*
     +               (w(i,j,k)-wxym(k) + w(i,j,kp1) - wxym(kp1))
      enddo
      enddo
c
c ----- RH from local q and temperature at reference-level pressure.
      if(mhis) then
         call humidity_reference_state(zz(k),surface_pressure,grav,t00,
     +                                level_pressure,exner_factor)
         do j=iys,iye
         do i=1,nnx
            stat(k,18) = stat(k,18) + rh(t(i,j,iqv,k),
     +                       t(i,j,1,k)*exner_factor,level_pressure)
         enddo
         enddo
      endif
c
c ----- Resolved vapor buoyancy flux at the same faces as wtle.
      if(ibuoy_moist .eq. 1 .and. ibuoy .ne. 0) then
         do j=iys,iye
         do i=1,nnx
            qtheta_c = virtual_temperature_increment(
     +                                  t(i,j,1,k),t(i,j,iqv,k))
            qtheta_u = virtual_temperature_increment(
     +                                  t(i,j,1,kp1),t(i,j,iqv,kp1))
            wflx = wf(i,j,k)
            if(iupwnd .ne. 1 .or. k .eq. nnz) then
               qtheta_face = 0.5*(qtheta_c + qtheta_u)
            elseif(sgn*wflx .ge. 0.0) then
               qtheta_l = virtual_temperature_increment(
     +                                  t(i,j,1,km1),t(i,j,iqv,km1))
               qtheta_face = qtheta_c +
     +                       rlim(qtheta_u,qtheta_c,qtheta_l)
            else
               qtheta_uu = virtual_temperature_increment(
     +                                  t(i,j,1,kp2),t(i,j,iqv,kp2))
               qtheta_face = qtheta_u +
     +                       rlim(qtheta_c,qtheta_u,qtheta_uu)
            endif
            stat(k,19) = stat(k,19) + wflx*qtheta_face
            stat(k,20) = stat(k,20) + wflx
            stat(k,21) = stat(k,21) + qtheta_face
         enddo
         enddo
      endif
c
c ------------ get scalar resolved fluxes and variances
c
      do l=1,nscl
         if(iupwnd .ne. 1 .or. k .eq. nnz) then
            do j=iys,iye
            do i=1,nnx
               stat(k,m1+l)=stat(k,m1+l) +
     +               0.5*wf(i,j,k)*
     +          (t(i,j,l,k)-txym(k,l) + t(i,j,l,kp1) - txym(kp1,l))
            enddo
            enddo
         else
c
c ------------------- monotone fluxes
c
           do j=iys,iye
           do i=1,nnx
              wflx = wf(i,j,k)
              stat(k,m1+l) = stat(k,m1+l) +
     +    amax1(sgn*wflx,0.)*(t(i,j,l,k) +
     + rlim(t(i,j,l,kp1),t(i,j,l,k),t(i,j,l,km1))) +
     +    amin1(sgn*wflx,0.)*(t(i,j,l,kp1) +
     + rlim(t(i,j,l,k),t(i,j,l,kp1),t(i,j,l,kp2)))
           enddo
           enddo
         endif
         stat(k,m1+l)= sgn*stat(k,m1+l)
c
           do j=iys,iye
           do i=1,nnx
              stat(k,m6+l) = stat(k,m6+l) +
     +                       (w(i,j,k) - wxym(k))*
     +                       (t(i,j,l,k)-txym(k,l))
           enddo
           enddo
c
c ------------ get horizontal scalar resolved fluxes
c
         do j=iys,iye
         do i=1,nnx
            stat(k,m2+l) = stat(k,m2+l)+
     +               uf(i,j,k)*(t(i,j,l,k)-txym(k,l))
            stat(k,m3+l) = stat(k,m3+l)+
     +               vf(i,j,k)*(t(i,j,l,k)-txym(k,l))
         enddo
         enddo
c
c ------------------- scalar variances & higher moments
c
         do j=iys,iye
         do i=1,nnx
            stat(k,m4+l) = stat(k,m4+l) +
     +                (t(i,j,l,k) - txym(k,l))**2
            stat(k,m5+l) = stat(k,m5+l) +
     +                (t(i,j,l,k) - txym(k,l))**3
         enddo
         enddo
c
c ------ end scalar loop
c
      enddo
c
c ------ end z loop
c
      enddo
c
c -------- add partial sums and send it to all
c
      call mpi_sum_z(stat(1,1),i_root,myid,nnz*nstat,1)
c
c ------ fill arrays for printout and constant file
c
      do k=1,nnz
c
      ups(k)      =   stat(k,1)*fnxy
      vps(k)      =   stat(k,2)*fnxy
      wps(k)      =   stat(k,3)*fnxy
      wcube(k)    =   stat(k,4)*fnxy
      wfour(k)    =   stat(k,5)*fnxy
      englez(k)   =   stat(k,6)*fnxy
      engsbz(k)   =   stat(k,7)*fnxy
      eavg(k)     =   stat(k,8)*fnxy
      uwle(k)     =   stat(k,9)*fnxy
      vwle(k)     =   stat(k,10)*fnxy
      uwcle(k)    =   stat(k,11)*fnxy
      vwcle(k)    =   stat(k,12)*fnxy
      uw_tot(k)   =   uwle(k) + uwsb(k)
      vw_tot(k)   =   vwle(k) + vwsb(k)
      drg_z_x(k)  =   stat(k,13)*fnxy
      drg_z_y(k)  =   stat(k,14)*fnxy
      drg_zs_x(k) =  stat(k,15)*fnxy
      drg_zs_y(k) =  stat(k,16)*fnxy
      wwle(k)     =  stat(k,17)*fnxy
      if(mhis) rhxym(k) = stat(k,18)*fnxy
c
c ------------ get scalar resolved fluxes and variances
c
      do l=1,nscl
         wtle(k,l)   = stat(k,m1+l)*fnxy
         utle(k,l)   = stat(k,m2+l)*fnxy
         vtle(k,l)   = stat(k,m3+l)*fnxy
         tps(k,l)    = stat(k,m4+l)*fnxy
         tcube(k,l)  = stat(k,m5+l)*fnxy
         wctle(k,l)  = stat(k,m6+l)*fnxy
         wt_tot(k,l) = wtle(k,l) + wtsb(k,l)
      enddo
      t_buoy(k) = batag*(wtle(k,1) +
     +            fnxy*(stat(k,19) - fnxy*stat(k,20)*stat(k,21)))
      enddo
c
c ---------- drag at first zu grid point
c
      drg_x = drg_z_x(1)
      drg_y = drg_z_y(1)
c
      return
      end

      subroutine tke_budget
c
c -------- get terms in resolved scale tke budget
c          as in gabls writeup at w-points
c          at istage = 1.
c          t_diss and tr_tau are in comp1, pxym is in get_means
c
      use pars
      use fields
      use con_data
      use con_stats
c
      real stat(1:nnz,2)
c
c -------- stat(.,1) = tke transport  = wq
c          stat(.,2) = pressure transport  = wp
c
      do k=1,nnz
         stat(k,1) = 0.0
         stat(k,2) = 0.0
      enddo
c
c --------------- get transport terms as vertical arrays
c
      do k=izs,ize
c
         km1 = k - 1
         do j=iys,iye
         do i=1,nnx
c
c --------- get estimate of turbulent transport term
c
            ufluc   = u(i,j,k) - uxym(k)
            vfluc   = v(i,j,k) - vxym(k)
            wfluc   = w(i,j,k) - wxym(k)
            stat(k,1)  = stat(k,1) + 0.5*wfluc*
     +             (ufluc**2 + vfluc**2 + wfluc**2)
c
c --------- get estimate of pressure transport term
c
            pfluc     = pm(k) + p(i,j,k) - c23*e(i,j,k)
            stat(k,2) = stat(k,2) + pfluc*wfluc
         enddo
         enddo
         stat(k,1) = stat(k,1)*fnxy
         stat(k,2) = stat(k,2)*fnxy
      enddo
      call mpi_sum_z(stat(1,1),i_root,myid,nnz*2,1)
c
c ------ we have all terms on all processors for all z, add them up
c        treat tr_tau at bottom special, tr_tau = 0
c
      tr_tau(0) = 0.0
      do k=1,nnz
c
         kp1 = k + 1
         km1 = k - 1
         if(k .eq. nnz) then
            t_tau(k) = 0.0
            t_wp(k)  = 0.0
            t_wq(k)  = 0.0
         else
            t_tau_u   = 0.5*(tr_tau(kp1) + tr_tau(k))
            t_tau_l   = 0.5*(tr_tau(km1) + tr_tau(k))
            t_tau(k) = -(t_tau_u - t_tau_l)*dzu_i(kp1)
            t_wq(k)  = -(stat(kp1,1) - stat(k,1))*dzu_i(kp1)
            t_wp(k)  = -(stat(kp1,2) - stat(k,2))*dzu_i(kp1)
         endif
         dudz = (uxym(kp1) - uxym(k))*dzu_i(kp1)
         dvdz = (vxym(kp1) - vxym(k))*dzu_i(kp1)
c
c ------------- gather all the budget terms
c
         t_tran(k)  = t_wq(k) + t_wp(k) + t_tau(k)
         t_rprod(k) = -(dudz*uwle(k) + dvdz*vwle(k))
         t_sprod(k) =  (dudz*uwsb(k) + dvdz*vwsb(k))
c
      enddo
c
      return
      end

      subroutine dealias_grid_speed
c
c --------- wave cutoff filter using 2d fft
c           for boundary condition values
c
      use pars
      use fields
      use fftwk
      use con_data
      use con_stats
      real wve(nny,jxs:jxe), gm_work(nnx+2,iys:iye)
c
c --------- sharp spectral cutoff, specific to current 2dfft
c
      ix_cut   = 2*int(float(nnx)/3.) + 3
      iy_cut_l = int(float(nny)/3.) + 2
      iy_cut_u = nnyp2 - iy_cut_l
c
      if(iss == 0) then
c
      do j=iys,iye
      do i=1,nnx
         gm_work(i,j) = gm(i,j,izs-1,5)
c        gm_work(i,j) = gm2(i,j,izs-1,5)
      enddo
      enddo
      call fft2d_mpi(gm_work(1,iys),wve(1,jxs),
     +           trigx(1,1),trigc,
     +           nnx,nny,jxs,jxe,jx_s,jx_e,iys,iye,iy_s,iy_e,
     +           1,1,myid,ncpu_s,numprocs,-2)
      call sharp_bndy(wve,ix_cut,iy_cut_l,iy_cut_u)
      call fft2d_mpi(gm_work(1,iys),wve(1,jxs),
     +           trigx(1,1),trigc,
     +           nnx,nny,jxs,jxe,jx_s,jx_e,iys,iye,iy_s,iy_e,
     +           1,1,myid,ncpu_s,numprocs,2)
      do j=iys,iye
      do i=1,nnx
c        gm(i,j,izs-1,5)  = gm_work(i,j)
         gm(i,j,izs-1,5) = gm_work(i,j)
      enddo
      enddo
c
      endif
c
      if(ise == numprocs-1) then
c
      do j=iys,iye
      do i=1,nnx
c        gm_work(i,j) = gm(i,j,ize,5)
         gm_work(i,j) = gm(i,j,ize,5)
      enddo
      enddo
      call fft2d_mpi(gm_work(1,iys),wve(1,jxs),
     +           trigx(1,1),trigc,
     +           nnx,nny,jxs,jxe,jx_s,jx_e,iys,iye,iy_s,iy_e,
     +           1,1,myid,ncpu_s,numprocs,-2)
      call sharp_bndy(wve,ix_cut,iy_cut_l,iy_cut_u)
      call fft2d_mpi(gm_work(1,iys),wve(1,jxs),
     +           trigx(1,1),trigc,
     +           nnx,nny,jxs,jxe,jx_s,jx_e,iys,iye,iy_s,iy_e,
     +           1,1,myid,ncpu_s,numprocs,2)
      do j=iys,iye
      do i=1,nnx
c        gm(i,j,ize,5)  = gm_work(i,j)
         gm(i,j,ize,5) = gm_work(i,j)
      enddo
      enddo
c
      endif
c
      return
      end

      subroutine dealias
c
c --------- wave cutoff filter using 2d fft
c
      use pars
      use fields
      use fftwk
      use con_data
      use con_stats
      include 'mpif.h'
      integer istatus(mpi_status_size)
      real wve(nny,jxs:jxe,izs:ize)
      real wves(nnxp2,iys:iye,izs:ize)
c
c --------- sharp spectral cutoff, specific to current 2dfft
c
      ix_cut   = 2*int(float(nnx)/3.) + 3
c     ix_cut   = 2*int(float(nnx)/3.) + 5
      iy_cut_l = int(float(nny)/3.) + 2
c
c     ix_cut   = 2*int(float(nnx_c)/3.) + 3
c     iy_cut_l = int(float(nny_c)/3.) + 2
c
      iy_cut_u = nnyp2 - iy_cut_l
c
c ---------- u-equation
c
      call fft2d_mpi(u(1,iys,izs),wve(1,jxs,izs),trigx(1,1),trigc,
     +           nnx,nny,jxs,jxe,jx_s,jx_e,iys,iye,iy_s,iy_e,
     +           izs,ize,myid,ncpu_s,numprocs,-2)
      call sharp(wve,ix_cut,iy_cut_l,iy_cut_u)
      call fft2d_mpi(u(1,iys,izs),wve(1,jxs,izs),trigx(1,1),trigc,
     +           nnx,nny,jxs,jxe,jx_s,jx_e,iys,iye,iy_s,iy_e,
     +           izs,ize,myid,ncpu_s,numprocs,2)
c
c ---------- v-equation
c
      call fft2d_mpi(v(1,iys,izs),wve(1,jxs,izs),trigx(1,1),trigc,
     +           nnx,nny,jxs,jxe,jx_s,jx_e,iys,iye,iy_s,iy_e,
     +           izs,ize,myid,ncpu_s,numprocs,-2)
      call sharp(wve,ix_cut,iy_cut_l,iy_cut_u)
      call fft2d_mpi(v(1,iys,izs),wve(1,jxs,izs),trigx(1,1),trigc,
     +           nnx,nny,jxs,jxe,jx_s,jx_e,iys,iye,iy_s,iy_e,
     +           izs,ize,myid,ncpu_s,numprocs,2)
c
c ---------- w-equation
c
      call fft2d_mpi(w(1,iys,izs),wve(1,jxs,izs),trigx(1,1),trigc,
     +           nnx,nny,jxs,jxe,jx_s,jx_e,iys,iye,iy_s,iy_e,
     +           izs,ize,myid,ncpu_s,numprocs,-2)
      call sharp(wve,ix_cut,iy_cut_l,iy_cut_u)
      call fft2d_mpi(w(1,iys,izs),wve(1,jxs,izs),trigx(1,1),trigc,
     +           nnx,nny,jxs,jxe,jx_s,jx_e,iys,iye,iy_s,iy_e,
     +           izs,ize,myid,ncpu_s,numprocs,2)
c
c ---------- e-equation
c
      call fft2d_mpi(e(1,iys,izs),wve(1,jxs,izs),trigx(1,1),trigc,
     +           nnx,nny,jxs,jxe,jx_s,jx_e,iys,iye,iy_s,iy_e,
     +           izs,ize,myid,ncpu_s,numprocs,-2)
      call sharp(wve,ix_cut,iy_cut_l,iy_cut_u)
      call fft2d_mpi(e(1,iys,izs),wve(1,jxs,izs),trigx(1,1),trigc,
     +           nnx,nny,jxs,jxe,jx_s,jx_e,iys,iye,iy_s,iy_e,
     +           izs,ize,myid,ncpu_s,numprocs,2)
c
c ---------- uf-equation
c
      call fft2d_mpi(uf(1,iys,izs),wve(1,jxs,izs),trigx(1,1),trigc,
     +           nnx,nny,jxs,jxe,jx_s,jx_e,iys,iye,iy_s,iy_e,
     +           izs,ize,myid,ncpu_s,numprocs,-2)
      call sharp(wve,ix_cut,iy_cut_l,iy_cut_u)
      call fft2d_mpi(uf(1,iys,izs),wve(1,jxs,izs),trigx(1,1),trigc,
     +           nnx,nny,jxs,jxe,jx_s,jx_e,iys,iye,iy_s,iy_e,
     +           izs,ize,myid,ncpu_s,numprocs,2)
c
c ---------- vf-equation
c
      call fft2d_mpi(vf(1,iys,izs),wve(1,jxs,izs),trigx(1,1),trigc,
     +           nnx,nny,jxs,jxe,jx_s,jx_e,iys,iye,iy_s,iy_e,
     +           izs,ize,myid,ncpu_s,numprocs,-2)
      call sharp(wve,ix_cut,iy_cut_l,iy_cut_u)
      call fft2d_mpi(vf(1,iys,izs),wve(1,jxs,izs),trigx(1,1),trigc,
     +           nnx,nny,jxs,jxe,jx_s,jx_e,iys,iye,iy_s,iy_e,
     +           izs,ize,myid,ncpu_s,numprocs,2)
c
c ---------- wf-equation
c
      call fft2d_mpi(wf(1,iys,izs),wve(1,jxs,izs),trigx(1,1),trigc,
     +           nnx,nny,jxs,jxe,jx_s,jx_e,iys,iye,iy_s,iy_e,
     +           izs,ize,myid,ncpu_s,numprocs,-2)
      call sharp(wve,ix_cut,iy_cut_l,iy_cut_u)
      call fft2d_mpi(wf(1,iys,izs),wve(1,jxs,izs),trigx(1,1),trigc,
     +           nnx,nny,jxs,jxe,jx_s,jx_e,iys,iye,iy_s,iy_e,
     +           izs,ize,myid,ncpu_s,numprocs,2)
c
c ------------- scalars, not stored in correct order
c
      do iscl=1,nscl
         do iz=izs,ize
         do iy=iys,iye
         do ix=1,nnx
            wves(ix,iy,iz) = t(ix,iy,iscl,iz)
         enddo
         enddo
         enddo
         call fft2d_mpi(wves(1,iys,izs),wve(1,jxs,izs),trigx(1,1),
     +           trigc,nnx,nny,jxs,jxe,jx_s,jx_e,iys,iye,iy_s,iy_e,
     +           izs,ize,myid,ncpu_s,numprocs,-2)
         call sharp(wve,ix_cut,iy_cut_l,iy_cut_u)
         call fft2d_mpi(wves(1,iys,izs),wve(1,jxs,izs),trigx(1,1),
     +           trigc,nnx,nny,jxs,jxe,jx_s,jx_e,iys,iye,iy_s,iy_e,
     +           izs,ize,myid,ncpu_s,numprocs,2)
         do iz=izs,ize
         do iy=iys,iye
         do ix=1,nnx
            t(ix,iy,iscl,iz) = wves(ix,iy,iz)
         enddo
         enddo
         enddo
      enddo
c
      return
      end

      subroutine dealias_p
c
c --------- wave cutoff filter using 2d fft
c
      use pars
      use fields
      use fftwk
      use con_data
      use con_stats
      real wve(nny,jxs:jxe,izs:ize)
      real wves(nnxp2,iys:iye,izs:ize)
c
c --------- sharp spectral cutoff, specific to current 2dfft
c
      ix_cut   = 2*int(float(nnx)/3.) + 3
      iy_cut_l = int(float(nny)/3.) + 2
c
c     ix_cut   = 2*int(float(nnx_c)/3.) + 3
c     iy_cut_l = int(float(nny_c)/3.) + 2
c
      iy_cut_u = nnyp2 - iy_cut_l
c
c ---------- p-equation
c
      call fft2d_mpi(p(1,iys,izs),wve(1,jxs,izs),trigx(1,1),trigc,
     +           nnx,nny,jxs,jxe,jx_s,jx_e,iys,iye,iy_s,iy_e,
     +           izs,ize,myid,ncpu_s,numprocs,-2)
      call sharp(wve,ix_cut,iy_cut_l,iy_cut_u)
      call fft2d_mpi(p(1,iys,izs),wve(1,jxs,izs),trigx(1,1),trigc,
     +           nnx,nny,jxs,jxe,jx_s,jx_e,iys,iye,iy_s,iy_e,
     +           izs,ize,myid,ncpu_s,numprocs,2)
c
      return
      end

      subroutine sharp(wve,ix_cut,iy_cut_l,iy_cut_u)
c
c --------- sharp cutoff filter for field wve stored
c           in 2d-fft order
c
      use pars
      real wve(nny,jxs:jxe,izs:ize)
c
      do iz=izs,ize
         do ix=jxs,jxe
         do iy=iy_cut_l,iy_cut_u
            wve(iy,ix,iz) = 0.0
         enddo
         enddo
      enddo
c
      if(jxe .lt. ix_cut) go to 999
c
         do iz=izs,ize
            do ix=max(jxs,ix_cut),jxe
            do iy=1,nny
               wve(iy,ix,iz) = 0.0
            enddo
            enddo
         enddo
c
  999 continue
c
      return
      end

      subroutine sharp_bndy(wve,ix_cut,iy_cut_l,iy_cut_u)
c
c --------- sharp cutoff filter for boundary array
c           in 2d-fft order
c
      use pars
      real wve(nny,jxs:jxe)
c
      do ix=jxs,jxe
      do iy=iy_cut_l,iy_cut_u
         wve(iy,ix) = 0.0
      enddo
      enddo
c
      if(jxe .lt. ix_cut) go to 999
c
         do ix=max(jxs,ix_cut),jxe
         do iy=1,nny
            wve(iy,ix) = 0.0
         enddo
         enddo
c
  999 continue
c
      return
      end

      subroutine gridd
c
c ----------- allocate space and pass arrays using modules
c
      use pars
      use fields
      use fftwk
      use con_data
      use con_stats
c
c ------------- establish association between pointers
c               and data structures
c
      call fill_cc
      call fill_cs
c
c ---------------- debug for arrays
c
      big = -99.0e+300
c
c ---------------- setup grid
c
      nnx = nxg1
      nny = nyg1
      nnz = nzg1
c     izs = 1
c     ize = nnz
c
c
c ----------- make sure problem and cpu's match
c
      maxp   = numprocs-1
      ncpu_z = numprocs/ncpu_s
      if(mod(numprocs,ncpu_s) .ne. 0 .or.
     +   ncpu_z .gt. nnz) then
         go to 999
      endif
      if(l_root) write(6, 1100) ncpu_s, ncpu_z, numprocs,
     +                          maxp
      if(l_debug) write(nprt,1100) ncpu_s, ncpu_z, numprocs, maxp
 1100 format(' Number of x-y slab cpus = ',i5,/,
     +       ' Number of z-level cpus  = ',i5,/,
     +       ' Total number of cpus    = ',i5,/,
     +       ' Max-p for index arrays  = ',i5)
c
c ---------------- allocate arrays for (i,j,k)-indexing on
c                  each processor (see set_range)
c
      allocate(ix_s(0:maxp), ix_e(0:maxp),
     +         jx_s(0:maxp), jx_e(0:maxp),
     +         kx_s(0:maxp), kx_e(0:maxp),
     +         mx_s(0:maxp), mx_e(0:maxp),
     +         iy_s(0:maxp), iy_e(0:maxp),
     +         jy_s(0:maxp), jy_e(0:maxp),
     +         is_s(0:maxp), is_e(0:maxp),
     +         iz_s(0:maxp), iz_e(0:maxp),
     +         i2x_s(0:maxp), i2x_e(0:maxp))
c
c ---------------- setup array sizes and variable dimensions
c
      nxy   = nnx*nny
      ncx   = nnx/2 + 1
      ncy   = nny/2 + 1
      nnxp1 = nnx + 1
      nnyp1 = nny + 1
      nnxp2 = nnx + 2
      nnyp2 = nny + 2
      nnzp1 = nnz + 1
      nnzm1 = nnz - 1
      ivis = ivis0
      fnxy  = 1.0/float(nnx*nny)
c
      if(l_debug) write(nprt,7001) nnx,nny,nnz
 7001 format(' 7001 gridd nnx = ',i4,' nny = ',i4,' nnz = ',i4)
c
      call set_range
c
      num_y = iye + 1 - iys
c
c ------------- allocate solution arrays
c               account for nnxp2 for fields but not in rhs
c               and possible monotone for scalars
c
      allocate(u(nnxp2,iys:iye,izs-1:ize+1),
     +         v(nnxp2,iys:iye,izs-1:ize+1),
     +         w(nnxp2,iys:iye,izs-1:ize+1),
     +         t(nnxp2,iys:iye,nscl,izs-2:ize+2),
     +         e(nnxp2,iys:iye,izs-1:ize+1),
     +         r1(nnx,iys:iye,izs-1:ize+1),
     +         r2(nnx,iys:iye,izs-1:ize+1),
     +         r3(nnx,iys:iye,izs-1:ize+1),
     +         r4(nnx,iys:iye,nscl,izs-1:ize+1),
     +         r5(nnx,iys:iye,izs-1:ize+1),
     +         rj(nnx,iys:iye,izs-1:ize+1),
     +         uf(nnxp2,iys:iye,izs-1:ize+1),
     +         vf(nnxp2,iys:iye,izs-1:ize+1),
     +         wf(nnxp2,iys:iye,izs-1:ize+1),
     +         ufi(nnxp2,iys:iye,izs-1:ize+1),
     +         vfi(nnxp2,iys:iye,izs-1:ize+1),
     +         wfi(nnxp2,iys:iye,izs-1:ize+1))
c
c ------------- allocate space for grid and metrics
c
      allocate(xgrid(nnx),
     +         ygrid(nny),
     +         zgrid_w(nnx,iys:iye,izs-1:ize+1,3),
     +         zgrid_u(nnx,iys:iye,izs-1:ize+1),
     +         gm(nnx,iys:iye,izs-1:ize+1,5),
     +         gm2(nnx,iys:iye,izs-1:ize+1,5),
     +         gms(nnx,iys:iye,3),
     +         bndy(nnxp2,iys:iye),
     +         hdot(nnxp2,iys:iye),
     +         u_orbit(nnxp2,iys:iye),
     +         v_orbit(nnxp2,iys:iye),
     +         w_orbit(nnxp2,iys:iye),
     +         bndy_t(nnx,iys:iye,3),
     +         hdot_t(nnx,iys:iye,3),
     +         z1b(nnx,iys:iye),
     +         z1b_2(nnx,iys:iye))
c
c ------------- allocate space for boundary condition arrays
c               on top and bottom of domain
c
      allocate(ubc(nnx,iys:iye,2),
     +         vbc(nnx,iys:iye,2),
     +         wbc(nnx,iys:iye,2),
     +         tbc(nnx,iys:iye,nscl,2),
     +         ebc(nnx,iys:iye,2),
     +         pbc(nnx,iys:iye,2),
     +         pbc2(nnx,iys:iye,2),
     +         ufbc(nnx,iys:iye,2),
     +         vfbc(nnx,iys:iye,2),
     +         wfbc(nnx,iys:iye,4))
c
c ------------ allocate space for wind and surface arrays
c
      allocate(wind(nnx,iys:iye),
     +         tau13m(nnx,iys:iye),
     +         tau23m(nnx,iys:iye),
     +         taut3m(nnx,iys:iye,nscl),
     +         t_grnd(nnx,iys:iye,nscl))
c
c ------------------- allocate space for derivative arrays
c
      allocate(ux(nnx,iys:iye,izs-1:ize+1),
     +         uy(nnx,iys:iye,izs-1:ize+1),
     +         vx(nnx,iys:iye,izs-1:ize+1),
     +         vy(nnx,iys:iye,izs-1:ize+1),
     +         wx(nnx,iys:iye,izs-1:ize+1),
     +         wy(nnx,iys:iye,izs-1:ize+1))
c
c ------------- allocate space for pressure, pressure bcs
c
      allocate(p(nnxp2,iys:iye,izs-1:ize+1),
     +         p_old(nnxp2,iys:iye,izs-1:ize+1),
     +         ptop(nnxp2,iys:iye,2))
c
c ------------- allocate space for viscosity and diffusivity
c
      allocate(vis_m(nnx,iys:iye,izs-1:ize+1),
     +         vis_s(nnx,iys:iye,izs-1:ize+1))
c
c ------------- allocate space for tau bc
c
      allocate(t11bc(nnx,iys:iye),
     +         t12bc(nnx,iys:iye),
     +         t13bc(nnx,iys:iye),
     +         t22bc(nnx,iys:iye),
     +         t23bc(nnx,iys:iye),
     +         t33bc(nnx,iys:iye),
     +         ustar(nnx,iys:iye),
     +         amol(nnx,iys:iye),
     +         t1tbc(nnx,iys:iye,nscl),
     +         t2tbc(nnx,iys:iye,nscl),
     +         t3tbc(nnx,iys:iye,nscl))
c
c ------------- allocate space for fft trig factors
c
      nq_trig = max(nnx,nny)
      allocate(trigx(2*nq_trig+15,2),
     +         trigc(4*nq_trig+15), trigcx(4*nq_trig+15))
c
c ------------- allocate sponge arrays
c
      allocate(sigma_w(nnz), sigma_u(nnz))
c
      return
  999 continue
c
      if(l_root) write(6,1000) numprocs, ncpu_s, nnz
      if(l_debug) write(nprt,1000) numprocs, ncpu_s, nnz
 1000 format(' Gridd Trouble number of processors and grid',
     +          ' partitioning do not match!',/,
     +          ' Total num of cpus   = ',i5,
     +          ' Num cpu on x-y slab = ',i5,/,
     +          ' Num of z-levels     = ',i5)
      call mpi_finalize(ierr)
      end

      subroutine range(n1,n2,nprocs,irank,ista,iend)
c
c ---------- the ibm range finder to balance load
c
      iwork1 = (n2 - n1 + 1)/nprocs
      iwork2 = mod(n2 - n1 +1, nprocs)
      ista = irank*iwork1 + n1 + min(irank,iwork2)
      iend = ista + iwork1 - 1
      if(iwork2 .gt. irank) iend = iend + 1
c
      return
      end

      subroutine set_range
c
c ---- build special x,y,z-ranges. dimensioned for 0:numprocs-1
c      indexed with myid
c
c      [ix_s:ix_e] x-range for computing y-derivatives nx-pts/ncpu_s
c                  in xtoy and ytox tranposes
c
c      [i2x_s:2ix_e] x-range for computing complx y-derivatives 2*nx-pts/ncpu_s
c                  in xtoy and ytox tranposes. special for moving surfaces
c
c      [jx_s:jx_e] x-range for computing 2d fft (nx+2)-pts/ncpu_s
c                  must be even in each x-interval for complex fft in y
c
c      [kx_s:kx_e] x-range for pressure solver transpose (nx+2)-pts/ncpu_z
c                  nx+2 fourier coefficients for xtoz and ztox transposes
c
c      [mx_s:mx_e] x-range split across z cpus as nx-pts/ncpu_z
c                  for use in surface layer routines
c
c      [is_s:is_e] starting and ending processor id's for a
c                  particular z-level
c
c      [iy_s:iy_e] y-range for computing y-derivatives ny-pts/ncpu_s
c                  in xtoy and ytox tranposes
c
c      [jy_s:jy_e] y-range for use in xtoz and ztox transposes
c                  in pressure solution
c
c      [iz_s:iz_e] z-range for a particular vertical slab
c
c
      use pars
c
      ii = -1
      do nn=0,ncpu_z-1
         call range(1,nnx+2,ncpu_z,nn,lx_s,lx_e)
         call range(1,nnx,ncpu_z,nn,nx_s,nx_e)
         call range(1,nny,ncpu_z,nn,ly_s,ly_e)
         call range(1,nnz,ncpu_z,nn,mz_s,mz_e)
         do mm=0,ncpu_s-1
            call range(1,nny,ncpu_s,mm,ny_s,ny_e)
            call range(1,nnx,ncpu_s,mm,nxy_s,nxy_e)
            call range(1,ncx,ncpu_s,mm,l2x_s,l2x_e)
            ii       = ii + 1
c
            ix_s(ii)  = nxy_s
            ix_e(ii)  = nxy_e
            i2x_s(ii) = (nxy_s - 1)*2 + 1
            i2x_e(ii) = nxy_e*2
            jx_s(ii)  = (l2x_s - 1)*2 + 1
            jx_e(ii)  = l2x_e*2
            kx_s(ii)  = lx_s
            kx_e(ii)  = lx_e
            mx_s(ii)  = nx_s
            mx_e(ii)  = nx_e
c
            iy_s(ii)  = ny_s
            iy_e(ii)  = ny_e
            jy_s(ii)  = ly_s
            jy_e(ii)  = ly_e
c
            iz_s(ii)  = mz_s
            iz_e(ii)  = mz_e
c
            is_s(ii)  = (ii/ncpu_s)*ncpu_s
            is_e(ii)  = is_s(ii) + ncpu_s - 1
         enddo
      enddo
c
      iys  =  iy_s(myid)
      iye  =  iy_e(myid)
      jys  =  jy_s(myid)
      jye  =  jy_e(myid)
      ixs  =  ix_s(myid)
      ixe  =  ix_e(myid)
      jxs  =  jx_s(myid)
      jxe  =  jx_e(myid)
      kxs  =  kx_s(myid)
      kxe  =  kx_e(myid)
      mxs  =  mx_s(myid)
      mxe  =  mx_e(myid)
      izs  =  iz_s(myid)
      ize  =  iz_e(myid)
      i2xs =  i2x_s(myid)
      i2xe =  i2x_e(myid)
c
c ----------- get starting and  ending processor id's on each
c             vertical slab
c
      iss = is_s(myid)
      ise = is_e(myid)
c
c ------------ debug ranges
c
      if(l_debug) then
         write(nprt,1200) myid, (nn, ix_s(nn), ix_e(nn), jx_s(nn),
     +                     jx_e(nn), kx_s(nn), kx_e(nn),
     +                     i2x_s(nn), i2x_e(nn),
     +                     nn = 0,numprocs-1)
 1200    format(' myid =  ',i4,/,
     +       ' nn',5x,' ixs ',5x,' ixe ',5x,' jxs ',5x,' jxe '
     +       ,5x,' kxs ',5x,' kxe',5x,' i2xs ',5x,' i2xe',/,(9i6))
c
         write(nprt,1213) myid, (nn, iy_s(nn), iy_e(nn),
     +                   jy_s(nn), jy_e(nn),
     +                   iz_s(nn), iz_e(nn), is_s(nn), is_e(nn),
     +                   nn=0,numprocs-1)
 1213    format(' myid = ',i3,/,
     +       ' nn ',3x,' iys ',5x,' iye ',5x,
     +       ' jys ',5x,' jye ',5x,
     +       ' izs ',5x,' ize',5x,' iss ',5x,' ise ',/,
     +       (9i6))
      endif
c
      return
      end

      subroutine mpi_sum_xy(f,myid,iss,ise,nsend)
c
c --------- get horizontal x-y sum over a set of proccessors [iss:ise]
c           for vector f(i). f(i) is overwritten. skip if single processor
c
      include 'mpif.h'
      integer istatus(mpi_status_size)
      real work(nsend,iss:ise), f(nsend)
c
      if(iss .eq. ise) go to 999
c
      do j=1,nsend
         work(j,myid) = f(j)
         f(j)         = 0.0
      enddo
      do i=iss,ise
         if(i .ne. myid) then
            call mpi_sendrecv(work(1,myid),nsend,mpi_real8,i,1,
     +               work(1,i),nsend,mpi_real8,i,1,
     +           mpi_comm_world,istatus,ierr)
         endif
      enddo
      do i=iss,ise
      do j=1,nsend
         f(j) = f(j) + work(j,i)
      enddo
      enddo
c
  999 continue
c
      return
      end

      subroutine mpi_sum_z(f,i_root,myid,nsend,iall)
c
c --------- get sums on root or all processors
c           for all z for vector f(i)
c
      include 'mpif.h'
      integer istatus(mpi_status_size)
      real recv_b(nsend), f(nsend)
c
c -------- just root gets the result
c
      if(iall .ne. 1) then
         call mpi_reduce(f(1),recv_b(1),nsend,mpi_real8,mpi_sum,i_root,
     +                  mpi_comm_world,ierr)
         if(myid .eq. i_root) then
            do i=1,nsend
               f(i) = recv_b(i)
            enddo
         endif
      else
c
c -------- everyone gets the result
c
         call mpi_allreduce(f(1),recv_b(1),nsend,mpi_real8,mpi_sum,
     +                  mpi_comm_world,ierr)
         do i=1,nsend
            f(i) = recv_b(i)
         enddo
      endif
c
      return
      end

      subroutine mpi_sum_z_s(f,i_root,myid,nsend,nscl,iall)
c
c --------- get sums on root or all processors
c           for all z for vector f(i,nscl)
c
      include 'mpif.h'
      integer istatus(mpi_status_size)
      real recv_b(nsend,nscl), f(nsend,nscl)
c
      if(iall .ne. 1) then
         call mpi_reduce(f(1,1),recv_b(1,1),nsend*nscl,mpi_real8,
     +        mpi_sum,i_root,mpi_comm_world,ierr)
         if(myid .eq. i_root) then
            do iscl=1,nscl
            do i=1,nsend
               f(i,iscl) = recv_b(i,iscl)
            enddo
            enddo
         endif
      else
         call mpi_allreduce(f(1,1),recv_b(1,1),nsend*nscl,mpi_real8,
     +        mpi_sum, mpi_comm_world,ierr)
         do iscl=1,nscl
         do i=1,nsend
            f(i,iscl) = recv_b(i,iscl)
         enddo
         enddo
      endif
c
      return
      end

      subroutine mpi_gath_root(fs,fr,iz_s,iz_e,izs,ize,nz,myid,np,ns)
c
c ---------- gather results on root processors
c
      include 'mpif.h'
      integer istatus(mpi_status_size)
      integer iz_s(0:np-1), iz_e(0:np-1)
      real fs(izs:ize), fr(1:nz)
c
      if(np .eq. 1) go to 999
c
      irow_r = mod(myid,ns)
      if(myid .gt. ns) then
        call mpi_send(fs(izs),ize+1-izs,mpi_real8,irow_r,1,
     +       mpi_comm_world,ierr)
      else
        do l=irow_r+ns,np-1,ns
           ind = iz_s(l) + 1
           num = iz_e(l) + 1 - iz_s(l)
           call mpi_recv(fr(ind),num,mpi_real8,l,1,
     +       mpi_comm_world,istatus,ierr)
        enddo
      endif
c
  999 continue
c
      return
      end

      subroutine mpi_send_root(fs,num,myid,np,ns)
c
c ---------- send root results to other processors above it
c
      include 'mpif.h'
      integer istatus(mpi_status_size)
      real fs(num)
c
      if(np .eq. 1) go to 999
c
      irow_r = mod(myid,ns)
      if(myid .ge. ns) then
        call mpi_recv(fs(1),num,mpi_real8,irow_r,1,
     +       mpi_comm_world,istatus,ierr)
      else
        do l=irow_r+ns,np-1,ns
           call mpi_send(fs(1),num,mpi_real8,l,1,
     +          mpi_comm_world,ierr)
        enddo
      endif
c
  999 continue
c
      return
      end

      subroutine xtoy_trans(f,g,nx,ny,ixs,ixe,ix_s,ix_e,
     +           iys,iye,iy_s,iy_e,iz1,iz2,
     +           myid,ncpu_s,np)
c
c ------- transpose array  f(nx,iys:iye,iz1:iz2)
c                     ---> g(ny,ixs:ixe,iz1:iz2)
c         load balanced version, march 2017
c
c     use pars, only : newcomm
      include 'mpif.h'
      integer istatus(mpi_status_size)
c
      real f(nx,iys:iye,iz1:iz2),
     +     g(ny,ixs:ixe,iz1:iz2)
      real ft(nx*(iye+1-iys)*(iz2 - iz1 + 1)),
     +     gt(ny*(ixe+1-ixs)*(iz2 - iz1 + 1))
      integer ix_s(0:np-1), ix_e(0:np-1),
     +        iy_s(0:np-1), iy_e(0:np-1)
c
      jk = (iye - iys + 1)*(iz2 - iz1 + 1)
      ik = (ixe - ixs + 1)*(iz2 - iz1 + 1)
c
c ----------- loop over cpus on a slab for given myid
c
      iss = (myid/ncpu_s)*ncpu_s
c
      do i=1,ncpu_s
         is    = mod(myid - iss + i,ncpu_s) + iss
         ir    = mod(myid - iss + (ncpu_s - i),ncpu_s) + iss
         nsend = (ix_e(is) - ix_s(is) + 1)*jk
         nrecv = (iy_e(ir) - iy_s(ir) + 1)*ik
         if(is == myid) then
            call send_xtoy(f,gt(1),nx,ix_s(is),ix_e(is),
     +                  iy_s(myid),iy_e(myid),iz1,iz2)
         else
            call send_xtoy(f,ft(1),nx,ix_s(is),ix_e(is),
     +                  iy_s(myid),iy_e(myid),iz1,iz2)
c           call mpi_sendrecv(
c    +          ft(1),nsend,mpi_real8,is,1,
c    +          gt(1),nrecv,mpi_real8,ir,1,
c    +          mpi_comm_world,istatus,ierr)
c
            call mpi_isend(ft(1),nsend,mpi_real8,is,1,
     +                     mpi_comm_world,ireqs,ierr)
            call mpi_irecv(gt(1),nrecv,mpi_real8,ir,1,
     +                     mpi_comm_world,ireqr,ierr)
            call mpi_wait(ireqs,istatus,ierr)
            call mpi_wait(ireqr,istatus,ierr)
c
         endif
         call recv_xtoy(g,gt(1),ny,ix_s(myid),ix_e(myid),
     +                  iy_s(ir),iy_e(ir),iz1,iz2)
c        call mpi_wait(ireqs,istatus,ierr)
      enddo
c
      return
      end

      subroutine ytox_trans(g,f,nx,ny,ixs,ixe,ix_s,ix_e,
     +           iys,iye,iy_s,iy_e,iz1,iz2,
     +           myid,ncpu_s,np)
c
c ------- transpose array g(ny,ixs:ixe,iz1:iz2)
c                    ---> f(nx,iys:iye,iz1:iz2)
c         load balanced version, march 2017
c
c     use pars, only : newcomm
      include 'mpif.h'
      integer istatus(mpi_status_size)
c
      real f(nx,iys:iye,iz1:iz2),
     +     g(ny,ixs:ixe,iz1:iz2)
      real ft(nx*(iye+1-iys)*(iz2 - iz1 + 1)),
     +     gt(ny*(ixe+1-ixs)*(iz2 - iz1 + 1))
c
      integer ix_s(0:np-1), ix_e(0:np-1),
     +        iy_s(0:np-1), iy_e(0:np-1)
c
      jk = (iye - iys + 1)*(iz2 - iz1 + 1)
      ik = (ixe - ixs + 1)*(iz2 - iz1 + 1)
c
c ----------- loop thru cpus on a slab
c
      iss   = (myid/ncpu_s)*ncpu_s
      do i=1,ncpu_s
         is    = mod(myid - iss + i,ncpu_s) + iss
         ir    = mod(myid - iss + (ncpu_s - i),ncpu_s) + iss
         nsend = (iy_e(is) - iy_s(is) + 1)*ik
         nrecv = (ix_e(ir) - ix_s(ir) + 1)*jk
         if(is == myid) then
            call send_ytox(g,ft(1),ny,ix_s(myid),ix_e(myid),
     +                  iy_s(is),iy_e(is),iz1,iz2)
         else
            call send_ytox(g,gt(1),ny,ix_s(myid),ix_e(myid),
     +                  iy_s(is),iy_e(is),iz1,iz2)
c           call mpi_sendrecv(
c    +          gt(1),nsend,mpi_real8,is,1,
c    +          ft(1),nrecv,mpi_real8,ir,1,
c    +          mpi_comm_world,istatus,ierr)
c
            call mpi_isend(gt(1),nsend,mpi_real8,is,1,
     +                     mpi_comm_world,ireqs,ierr)
            call mpi_irecv(ft(1),nrecv,mpi_real8,ir,1,
     +                     mpi_comm_world,ireqr,ierr)
            call mpi_wait(ireqs,istatus,ierr)
            call mpi_wait(ireqr,istatus,ierr)
c
         endif
         call recv_ytox(f,ft(1),nx,ix_s(ir),ix_e(ir),
     +                  iy_s(myid),iy_e(myid),iz1,iz2)
c        call mpi_wait(ireqs,istatus,ierr)
      enddo
c
      return
      end

      subroutine xtoz_trans(f,g,nx,nz,ixs,ixe,ix_s,ix_e,
     +           iys,iye,izs,ize,iz_s,iz_e,
     +           myid,ncpu_s,numprocs)
c
c ------- transpose array  f(nx,iys:iye,izs-1:ize+1)
c                     ---> g(0:nz+1,iys:iye,ixs:ixe)
c         load balanced version, march 2017
c
c     use pars, only : newcomm
      include 'mpif.h'
      integer istatus(mpi_status_size)
c
      real f(nx,iys:iye,izs-1:ize+1), g(0:nz+1,iys:iye,ixs:ixe)
      real ft(nx*(iye+1-iys)*(ize-izs+1)),
     +     gt(nz*(ixe+1-ixs)*(iye-iys+1))
      integer ix_s(0:numprocs-1), ix_e(0:numprocs-1),
     +        iz_s(0:numprocs-1), iz_e(0:numprocs-1)
c
      jk = (ize - izs + 1)*(iye - iys + 1)
      ij = (ixe - ixs + 1)*(iye - iys + 1)
c
c ----------- find number of vertical slabs
c             build send and recv ids
c
      nz_c = numprocs/ncpu_s
c
      do i=1,nz_c
         is    = mod(myid + i*ncpu_s,numprocs)
         ir    = mod(myid + (nz_c - i)*ncpu_s,numprocs)
         nsend = (ix_e(is) - ix_s(is) + 1)*jk
         nrecv = (iz_e(ir) - iz_s(ir) + 1)*ij
         if(is == myid) then
            call send_xtoz(f,gt(1),nx,ix_s(is),ix_e(is),
     +                  iys,iye,iz_s(myid),iz_e(myid))
         else
            call send_xtoz(f,ft(1),nx,ix_s(is),ix_e(is),
     +                  iys,iye,iz_s(myid),iz_e(myid))
c           call mpi_sendrecv(
c    +          ft(1),nsend,mpi_real8,is,1,
c    +          gt(1),nrecv,mpi_real8,ir,1,
c    +          mpi_comm_world,istatus,ierr)
c
            call mpi_isend(ft(1),nsend,mpi_real8,is,1,
     +                     mpi_comm_world,ireqs,ierr)
            call mpi_irecv(gt(1),nrecv,mpi_real8,ir,1,
     +                     mpi_comm_world,ireqr,ierr)
            call mpi_wait(ireqs,istatus,ierr)
            call mpi_wait(ireqr,istatus,ierr)
c
         endif
         call recv_xtoz(g,gt(1),nz,ix_s(myid),ix_e(myid),
     +                  iys,iye,iz_s(ir),iz_e(ir))
c        call mpi_wait(ireqs,istatus,ierr)
      enddo
c
      return
      end

      subroutine ztox_trans(g,f,nx,nz,ixs,ixe,ix_s,ix_e,
     +           iys,iye,izs,ize,iz_s,iz_e,
     +           myid,ncpu_s,numprocs)
c
c ------- transpose array g(0:nz+1,iys:iye,ixs:ixe)
c                    ---> f(nx,iys:iye,izs-1:ize+1)
c
c     use pars, only : newcomm
      include 'mpif.h'
      integer istatus(mpi_status_size)
c
      real f(nx,iys:iye,izs-1:ize+1), g(0:nz+1,iys:iye,ixs:ixe)
      real ft(nx*(iye+1-iys)*(ize-izs+3)),
     +     gt((nz+3)*(iye+1-iys)*(ixe-ixs+1))
c
      integer ix_s(0:numprocs-1), ix_e(0:numprocs-1),
     +        iz_s(0:numprocs-1), iz_e(0:numprocs-1)
c
      jk = (ize - izs + 3)*(iye - iys + 1)
      ij = (ixe - ixs + 1)*(iye - iys + 1)
c
c ------------- get number of vertical slabs
c               and build send and recv ids
c
      nz_c = numprocs/ncpu_s
c
      do i=1,nz_c
         is    = mod(myid + i*ncpu_s,numprocs)
         ir    = mod(myid + (nz_c - i)*ncpu_s,numprocs)
         nsend = (iz_e(is) - iz_s(is) + 3)*ij
         nrecv = (ix_e(ir) - ix_s(ir) + 1)*jk
         if(is == myid) then
            call send_ztox(g,ft(1),nz,ix_s(myid),ix_e(myid),
     +                  iys,iye,iz_s(is),iz_e(is))
         else
            call send_ztox(g,gt(1),nz,ix_s(myid),ix_e(myid),
     +                  iys,iye,iz_s(is),iz_e(is))
c           call mpi_sendrecv(
c    +          gt(1),nsend,mpi_real8,is,1,
c    +          ft(1),nrecv,mpi_real8,ir,1,
c    +          mpi_comm_world,istatus,ierr)
c
            call mpi_isend(gt(1),nsend,mpi_real8,is,1,
     +                     mpi_comm_world,ireqs,ierr)
            call mpi_irecv(ft(1),nrecv,mpi_real8,ir,1,
     +                     mpi_comm_world,ireqr,ierr)
            call mpi_wait(ireqs,istatus,ierr)
            call mpi_wait(ireqr,istatus,ierr)
c
         endif
         call recv_ztox(f,ft(1),nx,ix_s(ir),ix_e(ir),
     +                  iys,iye,iz_s(myid),iz_e(myid))
c        call mpi_wait(ireqs,istatus,ierr)
c
      enddo
c
      return
      end

      subroutine xtoy_trans_old(f,g,nx,ny,ixs,ixe,ix_s,ix_e,
     +           iys,iye,iy_s,iy_e,iz1,iz2,
     +           myid,ncpu_s,np)
c
c ------- transpose array  f(nx,iys:iye,iz1:iz2) ---> g(ny,ixs:ixe,iz1:iz2)
c
      include 'mpif.h'
      integer istatus(mpi_status_size)
c
      real f(nx,iys:iye,iz1:iz2),
     +     g(ny,ixs:ixe,iz1:iz2)
      real ft(nx*(iye+1-iys)*(iz2 - iz1 + 1)),
     +     gt(ny*(ixe+1-ixs)*(iz2 - iz1 + 1))
      integer ix_s(0:np-1), ix_e(0:np-1),
     +        iy_s(0:np-1), iy_e(0:np-1)
c
      jk = (iye - iys + 1)*(iz2 - iz1 + 1)
      ik = (ixe - ixs + 1)*(iz2 - iz1 + 1)
c
c ----------- get cpus on slab for myid
c
      islab = myid/ncpu_s
      iss   = islab*ncpu_s
      ise   = iss + ncpu_s - 1
c
      do i=iss,ise
         nsend = (ix_e(i) - ix_s(i) + 1)*jk
         nrecv = (iy_e(i) - iy_s(i) + 1)*ik
         if(i .eq. myid) then
            call send_xtoy(f,gt(1),nx,ix_s(i),ix_e(i),
     +                  iy_s(myid),iy_e(myid),iz1,iz2)
         else
            call send_xtoy(f,ft(1),nx,ix_s(i),ix_e(i),
     +                  iy_s(myid),iy_e(myid),iz1,iz2)
            call mpi_sendrecv(
     +          ft(1),nsend,mpi_real8,i,1,
     +          gt(1),nrecv,mpi_real8,i,1,
     +          mpi_comm_world,istatus,ierr)
         endif
         call recv_xtoy(g,gt(1),ny,ix_s(myid),ix_e(myid),
     +                  iy_s(i),iy_e(i),iz1,iz2)
      enddo
c
      return
      end

      subroutine send_xtoy(f,ft,nx,ixs,ixe,iys,iye,izs,ize)
c
c ------------- grab correct chunk of array to be sent
c
      real f(nx,iys:iye,izs:ize), ft(ixs:ixe,iys:iye,izs:ize)
c
      do k=izs,ize
      do j=iys,iye
      do i=ixs,ixe
         ft(i,j,k) = f(i,j,k)
      enddo
      enddo
      enddo
c
      return
      end

      subroutine recv_xtoy(g,gt,ny,ixs,ixe,iys,iye,izs,ize)
      real g(ny,ixs:ixe,izs:ize), gt(ixs:ixe,iys:iye,izs:ize)
c
      do k=izs,ize
      do j=iys,iye
      do i=ixs,ixe
         g(j,i,k) = gt(i,j,k)
      enddo
      enddo
      enddo
c
      return
      end

      subroutine ytox_trans_old(g,f,nx,ny,ixs,ixe,ix_s,ix_e,
     +           iys,iye,iy_s,iy_e,iz1,iz2,
     +           myid,ncpu_s,np)
c
c ------- transpose array g(ny,ixs:ixe,iz1:iz2) ---> f(nx,iys:iye,iz1:iz2)
c
      include 'mpif.h'
      integer istatus(mpi_status_size)
c
      real f(nx,iys:iye,iz1:iz2),
     +     g(ny,ixs:ixe,iz1:iz2)
      real ft(nx*(iye+1-iys)*(iz2 - iz1 + 1)),
     +     gt(ny*(ixe+1-ixs)*(iz2 - iz1 + 1))
c
      integer ix_s(0:np-1), ix_e(0:np-1),
     +        iy_s(0:np-1), iy_e(0:np-1)
c
      jk = (iye - iys + 1)*(iz2 - iz1 + 1)
      ik = (ixe - ixs + 1)*(iz2 - iz1 + 1)
c
c ----------- get cpus on slab for myid
c
      islab = myid/ncpu_s
      iss   = islab*ncpu_s
      ise   = iss + ncpu_s - 1
      do i=iss,ise
         nsend = (iy_e(i) - iy_s(i) + 1)*ik
         nrecv = (ix_e(i) - ix_s(i) + 1)*jk
         if(i .eq. myid) then
            call send_ytox(g,ft(1),ny,ix_s(myid),ix_e(myid),
     +                  iy_s(i),iy_e(i),iz1,iz2)
         else
            call send_ytox(g,gt(1),ny,ix_s(myid),ix_e(myid),
     +                  iy_s(i),iy_e(i),iz1,iz2)
            call mpi_sendrecv(
     +          gt(1),nsend,mpi_real8,i,1,
     +          ft(1),nrecv,mpi_real8,i,1,
     +          mpi_comm_world,istatus,ierr)
         endif
         call recv_ytox(f,ft(1),nx,ix_s(i),ix_e(i),
     +                  iy_s(myid),iy_e(myid),iz1,iz2)
      enddo
c
      return
      end

      subroutine send_ytox(g,gt,ny,ixs,ixe,iys,iye,izs,ize)
c
c ------------- grab correct chunk of array to be sent
c
      real g(ny,ixs:ixe,izs:ize), gt(iys:iye,ixs:ixe,izs:ize)
c
      do k=izs,ize
      do i=ixs,ixe
      do j=iys,iye
         gt(j,i,k) = g(j,i,k)
      enddo
      enddo
      enddo
c
      return
      end

      subroutine recv_ytox(f,ft,nx,ixs,ixe,iys,iye,izs,ize)
      real f(nx,iys:iye,izs:ize), ft(iys:iye,ixs:ixe,izs:ize)
c
      do k=izs,ize
      do i=ixs,ixe
      do j=iys,iye
         f(i,j,k) = ft(j,i,k)
      enddo
      enddo
      enddo
c
      return
      end

      subroutine xtoz_trans_old(f,g,nx,nz,ixs,ixe,ix_s,ix_e,
     +           iys,iye,izs,ize,iz_s,iz_e,
     +           myid,ncpu_s,numprocs)
c
c ------- transpose array  f(nx,iys:iye,izs-1:ize+1)
c                     ---> g(0:nz+1,iys:iye,ixs:ixe)
c
      include 'mpif.h'
      integer istatus(mpi_status_size)
c
      real f(nx,iys:iye,izs-1:ize+1), g(0:nz+1,iys:iye,ixs:ixe)
      real ft(nx*(iye+1-iys)*(ize-izs+1)),
     +     gt(nz*(ixe+1-ixs)*(iye-iys+1))
      integer ix_s(0:numprocs-1), ix_e(0:numprocs-1),
     +        iz_s(0:numprocs-1), iz_e(0:numprocs-1)
c
      jk = (ize - izs + 1)*(iye - iys + 1)
      ij = (ixe - ixs + 1)*(iye - iys + 1)
c
c ----------- get starting location
c
      iss = myid - (myid/ncpu_s)*ncpu_s
c
      do i=iss,numprocs-1,ncpu_s
         nsend = (ix_e(i) - ix_s(i) + 1)*jk
         nrecv = (iz_e(i) - iz_s(i) + 1)*ij
         if(i .eq. myid) then
            call send_xtoz(f,gt(1),nx,ix_s(i),ix_e(i),
     +                  iys,iye,iz_s(myid),iz_e(myid))
         else
            call send_xtoz(f,ft(1),nx,ix_s(i),ix_e(i),
     +                  iys,iye,iz_s(myid),iz_e(myid))
            call mpi_sendrecv(
     +          ft(1),nsend,mpi_real8,i,1,
     +          gt(1),nrecv,mpi_real8,i,1,
     +          mpi_comm_world,istatus,ierr)
         endif
         call recv_xtoz(g,gt(1),nz,ix_s(myid),ix_e(myid),
     +                  iys,iye,iz_s(i),iz_e(i))
      enddo
c
      return
      end

      subroutine send_xtoz(f,ft,nx,ixs,ixe,iys,iye,izs,ize)
c
c ------- grab correct chunk of array to be sent and skip ghost points
c
      real f(nx,iys:iye,izs-1:ize+1), ft(ixs:ixe,iys:iye,izs:ize)
c
      do k=izs,ize
      do j=iys,iye
      do i=ixs,ixe
         ft(i,j,k) = f(i,j,k)
      enddo
      enddo
      enddo
c
      return
      end

      subroutine recv_xtoz(g,gt,nz,ixs,ixe,iys,iye,izs,ize)
      real g(0:nz+1,iys:iye,ixs:ixe), gt(ixs:ixe,iys:iye,izs:ize)
c
      do k=izs,ize
      do j=iys,iye
      do i=ixs,ixe
         g(k,j,i) = gt(i,j,k)
      enddo
      enddo
      enddo
c
      return
      end

      subroutine ztox_trans_old(g,f,nx,nz,ixs,ixe,ix_s,ix_e,
     +           iys,iye,izs,ize,iz_s,iz_e,
     +           myid,ncpu_s,numprocs)
c
c ------- transpose array g(0:nz+1,iys:iye,ixs:ixe)
c                    ---> f(nx,iys:iye,izs-1:ize+1)
c
      include 'mpif.h'
      integer istatus(mpi_status_size)
c
      real f(nx,iys:iye,izs-1:ize+1), g(0:nz+1,iys:iye,ixs:ixe)
      real ft(nx*(iye+1-iys)*(ize-izs+3)),
     +     gt((nz+3)*(iye+1-iys)*(ixe-ixs+1))
c
      integer ix_s(0:numprocs-1), ix_e(0:numprocs-1),
     +        iz_s(0:numprocs-1), iz_e(0:numprocs-1)
c
      jk = (ize - izs + 3)*(iye - iys + 1)
      ij = (ixe - ixs + 1)*(iye - iys + 1)
c
c ------------- get starting location
c
      iss = myid - (myid/ncpu_s)*ncpu_s
c
      do i=iss,numprocs-1,ncpu_s
         nsend = (iz_e(i) - iz_s(i) + 3)*ij
         nrecv = (ix_e(i) - ix_s(i) + 1)*jk
         if(i .eq. myid) then
            call send_ztox(g,ft(1),nz,ix_s(myid),ix_e(myid),
     +                  iys,iye,iz_s(i),iz_e(i))
         else
            call send_ztox(g,gt(1),nz,ix_s(myid),ix_e(myid),
     +                  iys,iye,iz_s(i),iz_e(i))
            call mpi_sendrecv(
     +          gt(1),nsend,mpi_real8,i,1,
     +          ft(1),nrecv,mpi_real8,i,1,
     +          mpi_comm_world,istatus,ierr)
         endif
         call recv_ztox(f,ft(1),nx,ix_s(i),ix_e(i),
     +                  iys,iye,iz_s(myid),iz_e(myid))
      enddo
c
      return
      end

      subroutine send_ztox(g,gt,nz,ixs,ixe,iys,iye,izs,ize)
c
c ------------- grab correct chunk of array to be sent,
c               account for ghost points
c
      real g(0:nz+1,iys:iye,ixs:ixe), gt(izs-1:ize+1,iys:iye,ixs:ixe)
c
      do j=iys,iye
      do i=ixs,ixe
      do k=izs-1,ize+1
         gt(k,j,i) = g(k,j,i)
      enddo
      enddo
      enddo
c
      return
      end

      subroutine recv_ztox(f,ft,nx,ixs,ixe,iys,iye,izs,ize)
      real f(nx,iys:iye,izs-1:ize+1), ft(izs-1:ize+1,iys:iye,ixs:ixe)
c
      do i=ixs,ixe
      do j=iys,iye
      do k=izs-1,ize+1
         f(i,j,k) = ft(k,j,i)
      enddo
      enddo
      enddo
c
      return
      end

      subroutine exchange
c
c ------------- exchange ghost points with mpi,
c               nb and nt are the destination and
c               source nodes. Allows for 1z per cpu
c
      use pars
      use fields
c     use fftwk
      include 'mpif.h'
c
      real fs(nnx,iys:iye,(5+nscl)),fr(nnx,iys:iye,(5+nscl))
      integer istatus(mpi_status_size)
c
      nb = myid - ncpu_s
      nt = myid + ncpu_s
c
c ------------ account for endpoints
c
      if(iss .eq. 0) then
         nb = mpi_proc_null
      endif
      if(ise .eq. numprocs-1) then
         nt = mpi_proc_null
      endif
      nsend = nnx*(iye + 1 - iys)*(5+nscl)
      nrecv = nsend
c
c --------- send top of myid, receive bottom from myid - ncpu_s
c
      do iy=iys,iye
      do ix=1,nnx
         fs(ix,iy,1) = u(ix,iy,ize)
         fs(ix,iy,2) = v(ix,iy,ize)
         fs(ix,iy,3) = w(ix,iy,ize)
         fs(ix,iy,4) = e(ix,iy,ize)
         fs(ix,iy,5) = wf(ix,iy,ize)
      enddo
      enddo
      do iscl=1,nscl
         jloc = 5 + iscl
         do iy=iys,iye
         do ix=1,nnx
            fs(ix,iy,jloc) = t(ix,iy,iscl,ize)
         enddo
         enddo
      enddo
c
      call mpi_sendrecv(
     +     fs(1,iys,1),nsend,mpi_real8,nt,0,
     +     fr(1,iys,1),nrecv,mpi_real8,nb,0,
     +     mpi_comm_world,istatus,ierr)
c
      if(iss .ne. 0) then
         izm1 = izs-1
         do iy=iys,iye
         do ix=1,nnx
            u(ix,iy,izm1) = fr(ix,iy,1)
            v(ix,iy,izm1) = fr(ix,iy,2)
            w(ix,iy,izm1) = fr(ix,iy,3)
            e(ix,iy,izm1) = fr(ix,iy,4)
            wf(ix,iy,izm1) = fr(ix,iy,5)
         enddo
         enddo
         do iscl=1,nscl
            jloc = 5 + iscl
            do iy=iys,iye
            do ix=1,nnx
               t(ix,iy,iscl,izm1) = fr(ix,iy,jloc)
            enddo
            enddo
         enddo
      endif
c
c -------- send bottom of myid, receive bottom from myid + ncpu_s
c
      do iy=iys,iye
      do ix=1,nnx
         fs(ix,iy,1) = u(ix,iy,izs)
         fs(ix,iy,2) = v(ix,iy,izs)
         fs(ix,iy,3) = w(ix,iy,izs)
         fs(ix,iy,4) = e(ix,iy,izs)
      enddo
      enddo
      do iscl=1,nscl
         jloc = 4 + iscl
         do iy=iys,iye
         do ix=1,nnx
            fs(ix,iy,jloc) = t(ix,iy,iscl,izs)
         enddo
         enddo
      enddo
      nsend = nnx*(iye + 1 - iys)*(4+nscl)
      nrecv = nsend
c
      call mpi_sendrecv(
     +     fs(1,iys,1),nsend,mpi_real8,nb,1,
     +     fr(1,iys,1),nrecv,mpi_real8,nt,1,
     +     mpi_comm_world,istatus,ierr)
c
      if(ise .ne. numprocs-1) then
         izp1 = ize+1
         do iy=iys,iye
         do ix=1,nnx
            u(ix,iy,izp1) = fr(ix,iy,1)
            v(ix,iy,izp1) = fr(ix,iy,2)
            w(ix,iy,izp1) = fr(ix,iy,3)
            e(ix,iy,izp1) = fr(ix,iy,4)
         enddo
         enddo
         do iscl=1,nscl
            jloc = 4 + iscl
            do iy=iys,iye
            do ix=1,nnx
               t(ix,iy,iscl,izp1) = fr(ix,iy,jloc)
            enddo
            enddo
         enddo
      endif
c
c --------------- send extra scalar points
c
      nsend = nnx*(iye + 1 - iys)*nscl
      nrecv = nsend
c
c -------------- send top of myid, receive bottom from myid - ncpu_s
c
      izm1 = ize-1
      do iscl=1,nscl
         do iy=iys,iye
         do ix=1,nnx
            fs(ix,iy,iscl) = t(ix,iy,iscl,izm1)
         enddo
         enddo
      enddo
c
      call mpi_sendrecv(
     +     fs(1,iys,1),nsend,mpi_real8,nt,0,
     +     fr(1,iys,1),nrecv,mpi_real8,nb,0,
     +     mpi_comm_world,istatus,ierr)
c
      if(iss .ne. 0) then
         izm2 = izs-2
         do iscl=1,nscl
            do iy=iys,iye
            do ix=1,nnx
               t(ix,iy,iscl,izm2) = fr(ix,iy,iscl)
            enddo
            enddo
         enddo
      endif
c
c -------------- send bottom of myid, receive bottom from myid + ncpu_s
c
      izp1 = izs+1
      do iscl=1,nscl
         do iy=iys,iye
         do ix=1,nnx
            fs(ix,iy,iscl) = t(ix,iy,iscl,izp1)
         enddo
         enddo
      enddo
c
      call mpi_sendrecv(
     +     fs(1,iys,1),nsend,mpi_real8,nb,1,
     +     fr(1,iys,1),nrecv,mpi_real8,nt,1,
     +     mpi_comm_world,istatus,ierr)
c
      if(ise .ne. numprocs-1) then
         izp2 = ize+2
         do iscl=1,nscl
            do iy=iys,iye
            do ix=1,nnx
               t(ix,iy,iscl,izp2) = fr(ix,iy,iscl)
            enddo
            enddo
         enddo
      endif
c
      return
      end
