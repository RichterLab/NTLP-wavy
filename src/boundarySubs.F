      subroutine set_lower_bc
c
c -------- for curvy lower boundary set
c          distribution of heat flux or other
c          scalar sources and sinks
c
      use pars
      use fields
      use fftwk
      use con_data
      use con_stats
      use moisture, only: saturation_specific_humidity
c
      if(isfc .eq. 1) tsfcc(1) = surface_temperature
      if(iti .eq. 0) tsfcc(iqv) =
     +     saturation_specific_humidity(tsfcc(1),surface_pressure)
      t3tbc(:,:,1) = qstar(1)
      t3tbc(:,:,iqv) = wtsfc(iqv)
      t_grnd(:,:,1) = tsfcc(1)
      t_grnd(:,:,iqv) = tsfcc(iqv)
c
      return
      end

      subroutine lower(it)
c
c ------ setup lower boundary condition for entire plane at (k = 1)
c        using either businger or large formulas with wind.
c        index f(.,.,2)  indicates lower.
c
      use pars
      use fields
      use fftwk
      use con_data
      use con_stats
      real sfc_flx(2+nscl)
c
      k    = 1
      km1  = k - 1
      dz_i = dzu_i(k)
c
      do j=iys,iye
      do i=1,nnx
         ebc(i,j,2)  = amax1(e(i,j,k),sml_eg)
         wbc(i,j,2)  = 0.0
         pbc(i,j,2)  = 0.0
         pbc2(i,j,2) = 0.0
         wfbc(i,j,2) = 0.0
         ufbc(i,j,2) = 0.0
         vfbc(i,j,2) = 0.0
      enddo
      enddo
c
      if(iocean .eq. 1) then ! water surface layer
         call sufto(it)
         do j=iys,iye
         do i=1,nnx
            tau13m(i,j) = -au13m
            tau23m(i,j) = -au23m
         enddo
         enddo
         do iscl=1,nscl
           do j=iys,iye
           do i=1,nnx
              taut3m(i,j,iscl) = aut3m(iscl)
           enddo
           enddo
         enddo
c
      else  !   land surface layer
c
         call suft(it)
         fac = -utau**2/(windm*sqrt(u1xy**2 + v1xy**2))
         do j=iys,iye
         do i=1,nnx
            tau13m(i,j) = fac*(windm*(u(i,j,k)+ugal-u1xy)+
     +                     wind(i,j)*u1xy)
            tau23m(i,j) = fac*(windm*(v(i,j,k)-v1xy)+
     +                     wind(i,j)*v1xy)
         enddo
         enddo
         do iscl=1,nscl
            dnom3=t10xy(iscl)*windm
            if(dnom3 .ne. 0.) then
               dnom_i = 1.0/dnom3
               do j=iys,iye
               do i=1,nnx
                  taut3m(i,j,iscl) = aut3m(iscl)*
     +                 (windm*(t(i,j,iscl,k) - t1xy(iscl))+
     +                  wind(i,j)*(t1xy(iscl) - tsfcc(iscl)))*dnom_i
               enddo
               enddo
            else
               do j=iys,iye
               do i=1,nnx
                  taut3m(i,j,iscl) = aut3m(iscl)
               enddo
               enddo
            endif
         enddo
c
      endif ! end of surface layer type
c
      do j=iys,iye
      do i=1,nnx
         t11bc(i,j) = 0.0
         t12bc(i,j) = 0.0
         t13bc(i,j) = tau13m(i,j)
         t22bc(i,j) = 0.0
         t23bc(i,j) = tau23m(i,j)
         t33bc(i,j) = 0.0
      enddo
      enddo
c
c -------- partial sums of surface fluxes and mean scalar
c
      sfc_flx(1) = 0.0
      sfc_flx(2) = 0.0
      do j=iys,iye
      do i=1,nnx
         sfc_flx(1) = sfc_flx(1) + tau13m(i,j)
         sfc_flx(2) = sfc_flx(2) + tau23m(i,j)
      enddo
      enddo
      do iscl=1,nscl
         sfc_flx(2+iscl) = 0.0
         do j=iys,iye
         do i=1,nnx
            sfc_flx(2+iscl) = sfc_flx(2+iscl) + taut3m(i,j,iscl)
         enddo
         enddo
      enddo
c
      call mpi_sum_xy(sfc_flx,myid,iss,ise,(2+nscl))
      uwsfc = sfc_flx(1)*fnxy
      vwsfc = sfc_flx(2)*fnxy
      uusfc = 0.0
      uvsfc = 0.0
      vvsfc = 0.0
      wwsfc = 0.0
      do iscl=1,nscl
         wtsfc(iscl) = sfc_flx(2+iscl)*fnxy
      enddo
c     write(nprt,2345) uwsfc, vwsfc, wtsfc(nscl), tsfcc(nscl)
 2345 format(' in lower 2345 uwsfc = ',e15.6,' vwsfc = ',e15.6,
     +       ' wtsfc = ',e15.6,' tsfcc = ',e15.6)
c
      do j=iys,iye
      do i=1,nnx
         dudz       = 2.*(u(i,j,k) + ugal)*dz_i
         dvdz       = 2.*v(i,j,k)*dz_i
         ubc(i,j,2) = u(i,j,k) - dudz*dzu(k)
         vbc(i,j,2) = v(i,j,k) - dvdz*dzu(k)
      enddo
      enddo
      do iscl=1,nscl
         do j=iys,iye
         do i=1,nnx
            dtdz     = 2.*(t(i,j,iscl,k)-tsfcc(iscl))*dz_i
            tbc(i,j,iscl,2) = t(i,j,iscl,k) - dtdz*dzu(k)
         enddo
         enddo
      enddo
c
c ------------ initialize u, v, w, t derivatives are
c              computed in get_derv at km1
c              no need to call derivatives here since
c              wbc = 0, change for more general lower bc
c
      do j=iys,iye
      do i=1,nnx
         u(i,j,km1)  = ubc(i,j,2)
         v(i,j,km1)  = vbc(i,j,2)
         w(i,j,km1)  = wbc(i,j,2)
         r3(i,j,km1) =  0.0
         e(i,j,km1)  = ebc(i,j,2)
         wf(i,j,km1) = wfbc(i,j,2)
         uf(i,j,km1) = ufbc(i,j,2)
         vf(i,j,km1) = vfbc(i,j,2)
      enddo
      enddo
c
      do iscl=1,nscl
         do j=iys,iye
         do i=1,nnx
            t1tbc(i,j,iscl) = 0.0
            t2tbc(i,j,iscl) = 0.0
            t3tbc(i,j,iscl) = taut3m(i,j,iscl)
            t(i,j,iscl,km1) = tbc(i,j,iscl,2)
         enddo
         enddo
      enddo
c
      return
      end

      subroutine lower_free(it)
c
c --------------- setup lower boundary condition for free
c                 convection where each processor applies
c                 log-law at several (ix,iy) for k = 1.
c                 index f(.,.,2)  indicates lower
c
      use pars
      use fields
      use fftwk
      use con_data
      use con_stats
      include 'mpif.h'
c
      real u_level1(nnx,iys:iye,2+nscl), buf(2+2*nscl)
      real sbuf(2+2*nscl,mxs:mxe,iys:iye)
      real rbuf((2+2*nscl)*nnx*(iye+1-iys))
      integer istatus(mpi_status_size)
c
c -------------- broadcast level 1 data everywhere
c
      if(iss .eq. 0) then
         do iy=iys,iye
         do ix=1,nnx
            u_level1(ix,iy,1) = u(ix,iy,1)
            u_level1(ix,iy,2) = v(ix,iy,1)
         enddo
         enddo
         do iscl=1,nscl
         do iy=iys,iye
         do ix=1,nnx
            u_level1(ix,iy,2+iscl) = t(ix,iy,iscl,1)
         enddo
         enddo
         enddo
      endif
      num = nnx*(iye + 1 - iys)*(2+nscl)
c
c ------ send all of root data to other processors
c
      call mpi_send_root(u_level1(1,iys,1),
     +             num,myid,numprocs,ncpu_s)
c
c --------- every task gets their own fluxes and surface scalars
c
      call suft2(u_level1,it)
c
c --------- send surface scalars and momentum fluxes
c           back to root(s)
c
      if(numprocs .eq. 1) go to 999
c
      do iy=iys,iye
      do ix=mxs,mxe
         sbuf(1,ix,iy)  = tau13m(ix,iy)
         sbuf(2,ix,iy)  = tau23m(ix,iy)
      enddo
      enddo
      do iscl=1,nscl
      do iy=iys,iye
      do ix=mxs,mxe
         sbuf(2+iscl,ix,iy)      = taut3m(ix,iy,iscl)
         sbuf(2+nscl+iscl,ix,iy) = t_grnd(ix,iy,iscl)
      enddo
      enddo
      enddo
c
      irow_r = mod(myid,ncpu_s)
      if(myid .ge. ncpu_s) then
        num = (2+2*nscl)*(mxe+1-mxs)*(iye+1-iys)
        call mpi_send(sbuf(1,mxs,iys),num,mpi_real8,irow_r,1,
     +       mpi_comm_world,ierr)
      else
        do l=irow_r+ncpu_s,numprocs-1,ncpu_s
           num = (2+2*nscl)*(mx_e(l)+1-mx_s(l))*(iye+1-iys)
           call mpi_recv(rbuf(1),num,mpi_real8,l,1,
     +          mpi_comm_world,istatus,ierr)
c          call f_suft2(rbuf,maxnx,maxny,mx_s(l),mx_e(l),iys,iye,nscl,
           call f_suft2(rbuf,nnx,mx_s(l),mx_e(l),iys,iye,nscl,
     +                  tau13m,tau23m,taut3m,t_grnd)
        enddo
      endif
c
  999 continue
c
c ------------ only for root row = 0
c              get sums of surface conditions
c              and set surface boundary conditions
c
      if(iss .eq. 0) then
c
         buf(1) = 0.0
         buf(2) = 0.0
         do iy=iys,iye
         do ix=1,nnx
            buf(1) = buf(1) + tau13m(ix,iy)
            buf(2) = buf(2) + tau23m(ix,iy)
         enddo
         enddo
         do iscl=1,nscl
            buf(2+iscl)      = 0.
            buf(2+nscl+iscl) = 0.
            do iy=iys,iye
            do ix=1,nnx
               buf(2+iscl)      = buf(2+iscl) + taut3m(ix,iy,iscl)
               buf(2+nscl+iscl) = buf(2+nscl+iscl) + t_grnd(ix,iy,iscl)
            enddo
            enddo
         enddo
c
         call mpi_sum_xy(buf,myid,iss,ise,2+2*nscl)
         uwsfc = buf(1)*fnxy
         vwsfc = buf(2)*fnxy
         do iscl=1,nscl
            wtsfc(iscl) = buf(2+iscl)*fnxy
            tsfcc(iscl) = buf(2+nscl+iscl)*fnxy
         enddo
c
         do j=iys,iye
         do i=1,nnx
            t11bc(i,j) = 0.0
            t12bc(i,j) = 0.0
            t13bc(i,j) = tau13m(i,j)
            t22bc(i,j) = 0.0
            t23bc(i,j) = tau23m(i,j)
            t33bc(i,j) = 0.0
            t1tbc(i,j,:) = 0.0
            t2tbc(i,j,:) = 0.0
            t3tbc(i,j,:) = taut3m(i,j,:)
         enddo
         enddo
c
         iz   = 1
         izm1 = iz - 1
         dz_i = dzu_i(iz)
c
         do iy=iys,iye
         do ix=1,nnx
            ebc(ix,iy,2)=amax1(e(ix,iy,iz),sml_eg)
            wbc(ix,iy,2)= 0.0
            pbc(ix,iy,2) = 0.0
            pbc2(ix,iy,2) = 0.0
c
            wfbc(ix,iy,2) = 0.0
            ufbc(ix,iy,2) = 0.0
            vfbc(ix,iy,2) = 0.0
         enddo
         enddo
c
         do iy=iys,iye
         do ix=1,nnx
            dudz     = 2.*u(ix,iy,iz)*dz_i
            dvdz     = 2.*v(ix,iy,iz)*dz_i
            ubc(ix,iy,2) = u(ix,iy,iz) - dudz*dzu(iz)
            vbc(ix,iy,2) = v(ix,iy,iz) - dvdz*dzu(iz)
         enddo
         enddo
         do iscl=1,nscl
            do iy=iys,iye
            do ix=1,nnx
               dtdz     = 2.*(t(ix,iy,iscl,iz)-tsfcc(iscl))*dz_i
               tbc(ix,iy,iscl,2) = t(ix,iy,iscl,iz) - dtdz*dzu(iz)
            enddo
            enddo
         enddo
c
c ------------ initialize u, v, w, t and derivatives at izm1
c
         do iy=iys,iye
         do ix=1,nnx
            u(ix,iy,izm1)  = ubc(ix,iy,2)
            v(ix,iy,izm1)  = vbc(ix,iy,2)
            w(ix,iy,izm1)  = wbc(ix,iy,2)
            r3(ix,iy,izm1) =  0.0
            e(ix,iy,izm1)  = ebc(ix,iy,2)
            ux(ix,iy,izm1) = 0.0
            uy(ix,iy,izm1) = 0.0
            vx(ix,iy,izm1) = 0.0
            vy(ix,iy,izm1) = 0.0
            wx(ix,iy,izm1) = wbc(ix,iy,2)
            wy(ix,iy,izm1) = wbc(ix,iy,2)
         enddo
         enddo
c
         do iscl=1,nscl
            do iy=iys,iye
            do ix=1,nnx
               t(ix,iy,iscl,izm1) = tbc(ix,iy,iscl,2)
            enddo
            enddo
         enddo
c
c ----- end of if block for root row
c
      endif
c
 7999 continue
c
      return
      end

      subroutine f_suft2(rbuf,nnx,mxs,mxe,iys,iye,nscl,
     +                  tau13m,tau23m,taut3m,t_grnd)
c
c ------ fill surface arrays on root processors
c
      real rbuf(2+2*nscl,mxs:mxe,iys:iye)
      real tau13m(nnx,iys:iye), tau23m(nnx,iys:iye),
     +     taut3m(nnx,iys:iye,nscl), t_grnd(nnx,iys:iye,nscl)
c
      do iy=iys,iye
      do ix=mxs,mxe
         tau13m(ix,iy) = rbuf(1,ix,iy)
         tau23m(ix,iy) = rbuf(2,ix,iy)
      enddo
      enddo
      do iscl=1,nscl
         do iy=iys,iye
         do ix=mxs,mxe
            taut3m(ix,iy,iscl) = rbuf(2+iscl,ix,iy)
            t_grnd(ix,iy,iscl) = rbuf(2+nscl+iscl,ix,iy)
         enddo
         enddo
      enddo
c
      return
      end

      subroutine lower_curvy(it,istage)
c
c --------- setup lower boundary condition for case
c           with curvy lower boundary. each processor
c           applies log-law at several (i,j) for k = 1
c
      use pars
      use fields
      use fftwk
      use con_data
      use con_stats
      include 'mpif.h'
c
c ------- set the number of variables to pass and
c         get back
c
      parameter (mvar= 9+3*nscl, jvar = 8+2*nscl)
      real u_level1(nnx,iys:iye,mvar), buf(jvar)
      real sbuf(jvar,mxs:mxe,iys:iye)
      real rbuf(jvar*nnx*(iye+1-iys))
      integer istatus(mpi_status_size)
c
c     t_bndy = t_stage - t_zero
c
c        write(nprt, 1010) t_bndy, t_stage, t_zero
c1010    format(' 1010: lower curvy',/,
c    +          ' t_bndy = ',e15.6,
c    +          ' t_stage = ',e15.6,' t_zero = ',e15.6)
c
c     if(i3d_surf .eq. 0) then
c        call l_bndy(t_bndy)
c     elseif(i3d_surf .eq. 1) then
c        call get_surf(t_bndy)
c     elseif(i3d_surf .eq. 2) then
c        call get_surf_gabls(t_bndy)
c     elseif(i3d_surf .eq. 3) then
c        call get_surf_tank(t_bndy)
c     endif
c
c ----- broadcast level 1 data to processors above root
c
      k   = 1
      km1 = k - 1
c
      if(iss .eq. 0) then
         do j=iys,iye
         do i=1,nnx
c
c -------- subtract off surface movement when applying the drag law
c          plus the orbital velocity of the wave.
c          w at the boundary is close to grid speed.
c          Note for iz_space = 4 grid speed is constant across
c          the first grid cell and thus z_t at w point = z_t at
c          the boundary. Can improve the surface estimate FIX
c          and couple it to the underlying water using the
c          fuller definition
c
c           u_level1(i,j,1) = u(i,j,k)
c           u_level1(i,j,2) = v(i,j,k)
c           u_level1(i,j,3) = w(i,j,k)
c
            u_level1(i,j,1) = u(i,j,k) - u_orbit(i,j)
            u_level1(i,j,2) = v(i,j,k) - v_orbit(i,j)
            u_level1(i,j,3) = w(i,j,k) - w_orbit(i,j)
            u_level1(i,j,4) = gm(i,j,k,1)
            u_level1(i,j,5) = gm(i,j,k,2)
            u_level1(i,j,6) = gm(i,j,k,3)
            u_level1(i,j,7) = u_orbit(i,j)
            u_level1(i,j,8) = v_orbit(i,j)
            u_level1(i,j,9) = gm(i,j,km1,5)
         enddo
         enddo
c           j = iys
c           write(nprt,3002) t_bndy, dt, istage
c3002       format(' 3002 debug: ',5x,/,
c    +             ' t bndy = ',e20.10,' dt = ',e15.6,' istage = ',i5)
c           write(nprt,3001) (i,bndy(i,j),gm(i,j,k,1),gm(i,j,km1,5),
c    +                        gm(i,j,k,5), w(i,j,k),u(i,j,k),
c    +                        u_orbit(i,j),u_level1(i,j,1),
c    +                        u_level1(i,j,3),i=1,nnx)
c3001  format(' i ',10x,' h ',10x,' 1/J',10x,' gm5 ',10x,' gm5',10x,
c    +        ' w ',10x,' u ',10x,' u orb ',10x,' du ',5x,' dw ',/,
c    +        (i5,9e15.6))
c
c          write(nprt,3003) (i,gm(i,j,km1,5),wf(i,j,km1), w(i,j,km1),
c    +                          gm(i,j,k,5), wf(i,j,k), w(i,j,k),
c    +                          gm(i,j,k+1,5), wf(i,j,k+1),w(i,j,k+1),
c    +                          i=1,nnx)
c3003  format(' 3003 debug:',/,
c    +        ' i ',10x,' gm 5 0',10x,' wf 0 ',10x,' w 0',8x,
c    +                  ' gm5 1',10x,' wf 1 ',8x,' w 1 ',8x,
c    +        ' gm 5 2',10x,' wf 2 ',10x,' w 2',/,
c    +        (i5,9e15.6))
         do iscl=1,nscl
         do j=iys,iye
         do i=1,nnx
            u_level1(i,j,9+iscl)        = t3tbc(i,j,iscl)
            u_level1(i,j,9+nscl+iscl)   = t(i,j,iscl,k)
            u_level1(i,j,9+2*nscl+iscl) = t_grnd(i,j,iscl)
         enddo
         enddo
         enddo
      endif
c
      num = nnx*(iye + 1 - iys)*mvar
c
c ------ send all of root data to other processors
c
      call mpi_send_root(u_level1(1,iys,1),
     +             num,myid,numprocs,ncpu_s)
c
c --------- every task gets their own fluxes and surface scalars
c
      do j=iys,iye
      do i=1,nnx
         ustar(i,j)    = -999999.99
c        t_grnd(i,j,1) = -999999.99
      enddo
      enddo
c
      call drglaw_l(u_level1,mvar,it)
c
c     j = iys
c     write(nprt,8201) (i,t11bc(i,j),t12bc(i,j),t13bc(i,j),
c    +                  t22bc(i,j),t23bc(i,j),t33bc(i,j),
c    +                  ustar(i,j),i=1,nnx)
c8201 format(' 8201 debug tau',/,
c    +       ' i ',5x,' t11 ',5x,' t12 ',5x,' t13 ',5x,' t22',5x,
c    +       ' t23 ',5x,' t33',5x,' ustar ',/,(i5,7e15.6))
c
c --------- send surface scalars and momentum fluxes
c           back to root(s)
c
      if(numprocs .eq. 1) go to 999
c
      do j=iys,iye
      do i=mxs,mxe
         sbuf(1,i,j)  = t11bc(i,j)
         sbuf(2,i,j)  = t12bc(i,j)
         sbuf(3,i,j)  = t13bc(i,j)
         sbuf(4,i,j)  = t22bc(i,j)
         sbuf(5,i,j)  = t23bc(i,j)
         sbuf(6,i,j)  = t33bc(i,j)
         sbuf(7,i,j)  = ustar(i,j)
         sbuf(8,i,j)  = amol(i,j)
      enddo
      enddo
      do iscl=1,nscl
      do j=iys,iye
      do i=mxs,mxe
         sbuf(8+iscl,i,j)      = t3tbc(i,j,iscl)
         sbuf(8+nscl+iscl,i,j) = t_grnd(i,j,iscl)
      enddo
      enddo
      enddo
c
      irow_r = mod(myid,ncpu_s)
      if(myid .ge. ncpu_s) then
        num = jvar*(mxe+1-mxs)*(iye+1-iys)
        call mpi_send(sbuf(1,mxs,iys),num,mpi_real8,irow_r,1,
     +       mpi_comm_world,ierr)
      else
        do l=irow_r+ncpu_s,numprocs-1,ncpu_s
           num = jvar*(mx_e(l)+1-mx_s(l))*(iye+1-iys)
           call mpi_recv(rbuf(1),num,mpi_real8,l,1,
     +          mpi_comm_world,istatus,ierr)
           call f_suft_curvy(rbuf,nnx,mx_s(l),mx_e(l),
     +          iys,iye,nscl,jvar,t11bc,t12bc,t13bc,t22bc,
     +          t23bc,t33bc,ustar,t3tbc,t_grnd,amol)
        enddo
      endif
c
  999 continue
c
      if(iss .eq. 0) then
c
c     j = iys
c     write(nprt,7201) (i,t11bc(i,j),t12bc(i,j),t13bc(i,j),
c    +                  t22bc(i,j),t23bc(i,j),t33bc(i,j),
c    +                  ustar(i,j),i=1,nnx)
c7201 format(' 7201 debug tau',/,
c    +   ' i ',5x,' t11 ',5x,' t12 ',5x,' t13 ',5x,' t22',5x,
c    +   ' t23 ',5x,' t33',5x,' ustar ',/,(i5,7e15.6))
c     write(nprt,8202) (i, -gm(i,j,k,2)*gm(i,j,k,1),
c    +                  u(i,j,k), u_orbit(i,j),
c    +                  w(i,j,k), w_orbit(i,j),
c    +                  (u(i,j,k) - u_orbit(i,j)),
c    +                  (w(i,j,k) - w_orbit(i,j)),
c    +                  t13bc(i,j), ustar(i,j)**2,z1b(i,j),
c    +                  i=1,nnx)
c8202 format(' 8202 debug surf',/,
c    +       ' i ',5x,' gm(2)',5x, 'u ',5x,' uorbit',
c    +       ' w ',5x,' worbit',5x,' du ',5x,' dw',5x,
c    +       ' t13bc ',5x,' u**2 ',5x,' z1b',/,
c    +       (i5,10e15.6))
c
c ------------ only for root row = 0
c              get sums of surface conditions
c              and set surface boundary conditions
c
c
         do i=1,jvar
            buf(i) = 0.0
         enddo
c
c ------- add SGS pieces that appear on rhs of [u,v,w] equations
c
         do j=iys,iye
         do i=1,nnx
            fac1   = gm(i,j,k,1)*gm(i,j,k,2)
            fac2   = gm(i,j,k,1)*gm(i,j,k,3)
            buf(1) = buf(1) + t11bc(i,j)
            buf(2) = buf(2) + t12bc(i,j)
            buf(3) = buf(3) + t13bc(i,j) +
     +               fac1*t11bc(i,j) + fac2*t12bc(i,j)
            buf(4) = buf(4) + t22bc(i,j)
            buf(5) = buf(5) + t23bc(i,j) +
     +               fac1*t12bc(i,j) + fac2*t22bc(i,j)
            buf(6) = buf(6) + t33bc(i,j) +
     +               fac1*t13bc(i,j) + fac2*t23bc(i,j)
            buf(7) = buf(7) + ustar(i,j)**2
            buf(8) = buf(8) + amol(i,j)
         enddo
         enddo
         do iscl=1,nscl
            do j=iys,iye
            do i=1,nnx
               buf(8+iscl)      = buf(8+iscl) + t3tbc(i,j,iscl)
               buf(8+nscl+iscl) = buf(8+nscl+iscl) +
     +                            t_grnd(i,j,iscl)
            enddo
            enddo
         enddo
c
         call mpi_sum_xy(buf,myid,iss,ise,jvar)
         uusfc   =  buf(1)*fnxy
         uvsfc   =  buf(2)*fnxy
         uwsfc   =  buf(3)*fnxy
         vvsfc   =  buf(4)*fnxy
         vwsfc   =  buf(5)*fnxy
         wwsfc   =  buf(6)*fnxy
         utau    =  sqrt(buf(7)*fnxy)
         amonin  =  buf(8)*fnxy
         utausv  = utau
         do iscl=1,nscl
            wtsfc(iscl) = buf(8+iscl)*fnxy
            tsfcc(iscl) = buf(8+nscl+iscl)*fnxy
         enddo
         if(ibuoy == 0 .or. wtsfc(1) == 0.) then
            zol = 0.0
         else
            zol = zz(1)/amonin
         endif
c
         dz_i = dzu_i(k)
c
         do j=iys,iye
         do i=1,nnx
            ebc(i,j,2)  = amax1(e(i,j,k),sml_eg)
            pbc(i,j,2)  = 0.0
            pbc2(i,j,2) = 0.0
c
            ubc(i,j,2)  = 2.0*u_orbit(i,j) - u(i,j,k)
            vbc(i,j,2)  = 2.0*v_orbit(i,j) - v(i,j,k)
c
Cnew ------ bc for vertical velocity
c
            wbc(i,j,2)  = 2.0*gm(i,j,km1,5) - w(i,j,k)
c           wbc(i,j,2)  = -w(i,j,k)
c
            ufbc(i,j,2)  = -uf(i,j,k)
            vfbc(i,j,2)  = -vf(i,j,k)
c
c ------- no flow through the surface at t = t_stage
c
            wfbc(i,j,2)  = 0.0
         enddo
         enddo
c
         do iscl=1,nscl
            do j=iys,iye
            do i=1,nnx
               tbc(i,j,iscl,2) = 2.0*t_grnd(i,j,iscl) - t(i,j,iscl,k)
            enddo
            enddo
         enddo
c
c ------------ initialize u, v, w, t and derivatives at km1
c
         do j=iys,iye
         do i=1,nnx
            u(i,j,km1)  = ubc(i,j,2)
            v(i,j,km1)  = vbc(i,j,2)
            w(i,j,km1)  = wbc(i,j,2)
            r3(i,j,km1) =  0.0
            e(i,j,km1)  = ebc(i,j,2)
            ux(i,j,km1) = 0.0
            uy(i,j,km1) = 0.0
            vx(i,j,km1) = 0.0
            vy(i,j,km1) = 0.0
            wx(i,j,km1) = wbc(i,j,2)
            wy(i,j,km1) = wbc(i,j,2)
c
            wf(i,j,km1) = wfbc(i,j,2)
c
            uf(i,j,km1) = ufbc(i,j,2)
            vf(i,j,km1) = vfbc(i,j,2)
         enddo
         enddo

c
         do iscl=1,nscl
            do j=iys,iye
            do i=1,nnx
               t(i,j,iscl,km1) = tbc(i,j,iscl,2)
            enddo
            enddo
         enddo
c
      endif ! end of if block for root row
c

c
      return
      end

      subroutine f_suft_curvy(rbuf,nnx,mxs,mxe,iys,iye,nscl,jvar,
     +     t11bc,t12bc,t13bc,t22bc,t23bc,t33bc,ustar,t3tbc,t_grnd,
     +     amol)
c
c ------ fill surface arrays on root processors
c
      real rbuf(jvar,mxs:mxe,iys:iye)
      real t11bc(nnx,iys:iye), t12bc(nnx,iys:iye),
     +     t13bc(nnx,iys:iye), t22bc(nnx,iys:iye),
     +     t23bc(nnx,iys:iye), t33bc(nnx,iys:iye),
     +     ustar(nnx,iys:iye), amol(nnx,iys:iye),
     +     t3tbc(nnx,iys:iye,nscl), t_grnd(nnx,iys:iye,nscl)
c
      do j=iys,iye
      do i=mxs,mxe
         t11bc(i,j)  =  rbuf(1,i,j)
         t12bc(i,j)  =  rbuf(2,i,j)
         t13bc(i,j)  =  rbuf(3,i,j)
         t22bc(i,j)  =  rbuf(4,i,j)
         t23bc(i,j)  =  rbuf(5,i,j)
         t33bc(i,j)  =  rbuf(6,i,j)
         ustar(i,j)  =  rbuf(7,i,j)
         amol(i,j)   = rbuf(8,i,j)
      enddo
      enddo
      do iscl=1,nscl
         do j=iys,iye
         do i=mxs,mxe
            t3tbc(i,j,iscl)  = rbuf(8+iscl,i,j)
            t_grnd(i,j,iscl) = rbuf(8+nscl+iscl,i,j)
         enddo
         enddo
      enddo
c
      return
      end

      subroutine drglaw_l(u_level1,mvar,it)
c
c --------- apply drag law across a set of gridpoints
c           with curvy lower boundary. each processor
c           applies log-law at several (i,j) for k = 1
c
c     u_level1(.,.,1)            =  u
c     u_level1(.,.,2)            =  v
c     u_level1(.,.,3)            =  w
c     u_level1(.,.,4)            =  gm(.,.,1,1)
c     u_level1(.,.,5)            =  gm(.,.,1,2)
c     u_level1(.,.,6)            =  gm(.,.,1,3)
c     u_level1(.,.,7)            =  u_orbit
c     u_level1(.,.,8)            =  v_orbit
c     u_level1(.,.,9)            =  surface grid speed
c     u_level1(.,.,9+iscl)       =  t3tbc(.,.,iscl)
c     u_level1(.,.,9+nscl+iscl)  =  t(.,.,iscl,1)
c     u_level1(.,.,9+2nscl+iscl) =  t_grnd(.,.,iscl)
c
      use pars
      use fields
      use fftwk
      use con_data
      use con_stats
c
      real u_level1(nnx,iys:iye,mvar)
      real aij(3,3), us(3), usn(3)
      real tlv1(nscl), qflux(nscl), tsurf(nscl)
c
c ------- get matrix of direction cosines for surface coordinate system
c         and compute surface fluxes for a set of gridpoints [mxs:mxe,iys:iye]
c
      do j=iys,iye
      do i=mxs,mxe
c
c -------- vector aligned with \xi (t1)
c
         e1   = 1.0
         e3   = -u_level1(i,j,4)*u_level1(i,j,5)
         emag = sqrt(e1*e1 + e3*e3)
         e1   = e1/emag
         e3   = e3/emag
c
c -------- vector aligned with \eta (t2)
c
         f2   = 1.0
         f3   = -u_level1(i,j,4)*u_level1(i,j,6)
         fmag = sqrt(f2*f2 + f3*f3)
         f2   = f2/fmag
         f3   = f3/fmag
c
c -------- surface normal n
c
         g1   = -e3*f2
         g2   = -e1*f3
         g3   = e1*f2
         gmag = sqrt(g1*g1 + g2*g2 + g3*g3)
         g1   = g1/gmag
         g2   = g2/gmag
         g3   = g3/gmag
c
c -------- surface wind (2 vectors, us_1 and us_2)
c
         us1a      = u_level1(i,j,1)*e1 + u_level1(i,j,3)*e3
         us2a      = u_level1(i,j,2)*f2 + u_level1(i,j,3)*f3
         us(1)     = us1a*e1
         us(2)     = us2a*f2
         us(3)     = us1a*e3 + us2a*f3
         wind(i,j) = sqrt(us(1)**2 + us(2)**2 + us(3)**2)
         usn(1)    = us(1)/wind(i,j)
         usn(2)    = us(2)/wind(i,j)
         usn(3)    = us(3)/wind(i,j)
c        d_wind    = sqrt((us(1) - u_level1(i,j,7))**2 +
c    +                    (us(2) - u_level1(i,j,8))**2 +
c    +                    (us(3) - u_level1(i,j,9))**2)
c
c -------- third dimension r = n cross us
c
         rb1   = g2*usn(3) - g3*usn(2)
         rb2   = g3*usn(1) - g1*usn(3)
         rb3   = g1*usn(2) - g2*usn(1)
         rbmag = sqrt(rb1**2 + rb2**2 + rb3**2)
         rb1   = rb1/rbmag
         rb2   = rb2/rbmag
         rb3   = rb3/rbmag
c
c -------- matrix of direction cosines
c
         aij(1,1) = usn(1)
         aij(1,2) = usn(2)
         aij(1,3) = usn(3)
         aij(2,1) = rb1
         aij(2,2) = rb2
         aij(2,3) = rb3
         aij(3,1) = g1
         aij(3,2) = g2
         aij(3,3) = g3
c
c --------- set simple scalar arrays
c           fix here if specified surface value
c
         do l=1,nscl
            qflux(l) = u_level1(i,j,9+l)
            tlv1(l)  = u_level1(i,j,9+nscl+l)
            tsurf(l) = u_level1(i,j,9+2*nscl+l)
         enddo
c
         zody = alog(z1b(i,j)/zo + 1.0)
         zosdy = alog(z1b(i,j)/zos + 1.0)
         call mo(ibuoy,isfc,ismlt,vk,batag,zody,zosdy,z1b(i,j),
     +           wind(i,j), ustar(i,j), nscl,
     +           tlv1, tsurf, qflux,
     +           zol, cd, ch, amol(i,j))
c
c ------------ build the momentum fluxes
c
         utau2      = -ustar(i,j)**2
         t11bc(i,j) = utau2*2.0*aij(1,1)*aij(3,1)
         t12bc(i,j) = utau2*(aij(1,1)*aij(3,2) +
     +                        aij(3,1)*aij(1,2))
         t13bc(i,j) = utau2*(aij(1,1)*aij(3,3) +
     +                        aij(1,3)*aij(3,1))
         t22bc(i,j) = utau2*2.0*aij(1,2)*aij(3,2)
         t23bc(i,j) = utau2*(aij(1,2)*aij(3,3) +
     +                        aij(1,3)*aij(3,2))
         t33bc(i,j) = utau2*2.0*aij(1,3)*aij(3,3)
c
         do iscl=1,nscl
            t1tbc(i,j,iscl)  = 0.0
            t2tbc(i,j,iscl)  = 0.0
            t3tbc(i,j,iscl)  = qflux(iscl)
            t_grnd(i,j,iscl) = tsurf(iscl)
         enddo
      enddo
      enddo
c
      return
      end

      subroutine mo(ibuoy,isfc,ismlt,vk,batag,zody,zosdy,z1,
     +              wind,utau,nscl,t1xy,tsfcc,qstar,
     +              zeta,cd,ch,amonin)
      use pars, only: iqv,surface_pressure
      use moisture, only: saturation_specific_humidity
c
c ---------- routine to find surface fluxes and values
c            using MO theory. Iterate for z/L
c
c            Gridpoints [mxs:mxe,iys:iye].
c
c    [assume:  z1 is constant, zody is constant, minimum wind ]
c
c            isfc = 1, then compute tstar and qstar given tsfcc
c                 = 0,   "     "    tsfcc given qstar
c
c    can add more scalars using definition below
c
      parameter (iter_mo = 30, zeta_min = -6.0, zeta_max = 3.0)
      parameter (wind_min = 0.00001)
      real t1xy(nscl), tsfcc(nscl), qstar(nscl)
c
      if(ismlt .eq. 1) then
          vk74in = 0.74/vk
      else
          vk74in = 1.0/vk
      endif
      batagk = batag*vk
c
      windm = amax1(wind_min,wind)
c
c ---------- limits for zeta
c
      zeta_mn = zeta_min
      zeta_mx = zeta_max
      if(isfc .eq. 0) then
         f_con = z1*batagk*qstar(1)/((windm*vk)**3)
      else
c        d_theta = vk74in*(tsfcc(1) - t1xy(1))
c
         d_theta = (tsfcc(1) - t1xy(1))/vk74in
         f_con   = z1*batagk*d_theta/((windm*vk)**2)
      endif
c
c --------- iteration for zeta
c
      do iter=1,iter_mo
         zeta_a = 0.5*(zeta_mn + zeta_mx)
         if(ismlt .eq. 1) then
             call busngr(zeta_a,phim,phis,psim,psis)
         else
             call fzol(zeta_a,phim,phis,psim,psis)
         endif
         u_fac = (zody - psim)
         if(isfc .eq. 0) then
            f_new =  zeta_a + f_con*u_fac**3
         else
            t_fac = 1.0/amax1((zosdy - psis),0.01)
            f_new =  zeta_a + f_con*u_fac*u_fac*t_fac
         endif
         if(f_new .lt. 0.0) then
            zeta_mn = zeta_a
         else
            zeta_mx = zeta_a
         endif
      enddo
c
c --------- check if neutral surface layer
c
      amonin = 1000.0
      zeta = 0.0
      if(ibuoy .eq. 0 .or. f_con .eq. 0.0) then
          utau     = windm*vk/zody
          dnom     = zosdy*vk74in
      else
         dnom      = amax1((zosdy-psis),0.01)*vk74in
         utau      = windm*vk/(zody-psim)
      endif
      if(isfc .eq. 0) then
         tsfcc(1) = t1xy(1) + qstar(1)*dnom/utau
      else
         qstar(1) = utau*(tsfcc(1)-t1xy(1))/dnom
      endif
      if(ibuoy .ne. 0 .and. batagk*qstar(1) .ne. 0.0) then
         amonin = -utau**3/(batagk*qstar(1))
         zeta   = z1/amonin
      endif
      cd = utau**2/windm**2
      ch = 0.0
      dnom_ch = windm*(tsfcc(1) - t1xy(1))
      if(dnom_ch .ne. 0.) then
        ch = qstar(1)/dnom_ch
      endif
c
c Saturation follows the wall temperature set or diagnosed above.
      tsfcc(iqv) = saturation_specific_humidity(tsfcc(1),
     +                                          surface_pressure)
      qstar(iqv) = utau*(tsfcc(iqv)-t1xy(iqv))/dnom
c
      return
      end

      subroutine upper
c
c ---- set boundary condition on upper boundary iz=nnz
c      option for special radiation boundary condition
c                 index f(.,.,1)  indicates upper.
c
      use pars
      use fields
      use fftwk
      use con_data
      use con_stats
      include 'mpif.h'
      integer istatus(mpi_status_size)
c
      iz   = nnz
      izm1 = iz - 1
      izm2 = iz - 2
      izp1 = iz + 1
      izp2 = iz + 2
c
c     call dealias_grid_speed
c
      if(ibcu .eq. -1) then ! channel flow type simulation
c
c --------- boundary conditions are gradient conditions
c
c            dudzbc = 0.0
c            dvdzbc = 0.0
c            dtdzbc = 0.0
c            wbc    = 0.0
c            dedzbc = 0.0
c
        do iy=iys,iye
        do ix=1,nnx
c
Cnew ------ bc for vertical velocity
c
           wbc(ix,iy,1) = 2.0*gm(ix,iy,iz,5) - w(ix,iy,iz)
c          wbc(ix,iy,1) = w(ix,iy,iz)
c          ebc(ix,iy,1) = 0.0
           ebc(ix,iy,1) = e(ix,iy,iz)
           ubc(ix,iy,1) = u(ix,iy,iz)
           vbc(ix,iy,1) = v(ix,iy,iz)
           pbc(ix,iy,1) = 0.0
           pbc2(ix,iy,1)= 0.0
           ufbc(ix,iy,1) = uf(ix,iy,iz)
           vfbc(ix,iy,1) = vf(ix,iy,iz)
c
c --------- upper boundary = grid speed
c
           wfbc(ix,iy,1) = gm(ix,iy,iz,5)
        enddo
        enddo
        do iscl=1,nscl
c
c ---------- average scalar gradient
c
           dtdzf(iscl) = 0.0
        enddo
c
        call mpi_sum_xy(dtdzf,myid,iss,ise,nscl)
c
        do iscl=1,nscl
           do iy=iys,iye
           do ix=1,nnx
              tbc(ix,iy,iscl,1) = t(ix,iy,iscl,iz) +
     +                            dtdzf(iscl)*dzu(nnzp1)
           enddo
           enddo
        enddo
c
      else if(ibcu .eq. 0) then
c
c --------- boundary conditions are gradient conditions
c
c            dudzbc = 0.0
c            dvdzbc = 0.0
c            dtdzbc = dtdzf
c            wbc    = 0.0
c            ebc    = 0.0
c
        do iy=iys,iye
        do ix=1,nnx
c
c          wbc(ix,iy,1) = 2.0*gm(ix,iy,iz,5) - w(ix,iy,iz)
c
           wbc(ix,iy,1) = w(ix,iy,iz)
           ebc(ix,iy,1) = 0.0
c          ebc(ix,iy,1) = e(ix,iy,iz)
           ubc(ix,iy,1) = u(ix,iy,iz)
           vbc(ix,iy,1) = v(ix,iy,iz)
           pbc(ix,iy,1) = 0.0
           pbc2(ix,iy,1)= 0.0
           ufbc(ix,iy,1) = uf(ix,iy,iz)
           vfbc(ix,iy,1) = vf(ix,iy,iz)
c
c --------- upper boundary = grid speed (wrong)
c
c          wfbc(ix,iy,1) = gm(ix,iy,iz,5)
c
           wfbc(ix,iy,1) = 0.0
        enddo
        enddo
        do iscl=1,nscl
c
c ---------- first get average scalar gradient
c
           dtdzf(iscl) = 0.0
           do iy=iys,iye
           do ix=1,nnx
              dtdzf(iscl) = dtdzf(iscl) + (t(ix,iy,iscl,nnz) -
     +                      t(ix,iy,iscl,nnz-1))*dzu_i(nnz)
           enddo
           enddo
           dtdzf(iscl) = dtdzf(iscl)*fnxy
        enddo
c
        call mpi_sum_xy(dtdzf,myid,iss,ise,nscl)
c
        do iscl=1,nscl
           do iy=iys,iye
           do ix=1,nnx
              tbc(ix,iy,iscl,1) = t(ix,iy,iscl,iz) +
     +                            dtdzf(iscl)*dzu(nnzp1)
           enddo
           enddo
        enddo
      else if(ibcu .eq. 1) then
c
c ------------- special if iradup boundary condition
c               get estimate of w from continuity and
c               linearized relation for pressure
c
      xmeanp = 0.0
      grad_ug = ug(nnz) - ug((nnz-1))
      do iy=iys,iye
      do ix=1,nnx
         wfbc(ix,iy,1) = wf(ix,iy,izm1)-
     +                  (ux(ix,iy,iz) + vy(ix,iy,iz))*dzw(iz)
         pbc(ix,iy,1) = .5*(wf(ix,iy,izm1) + wfbc(ix,iy,1))
         ebc(ix,iy,1) = 0.0
         ubc(ix,iy,1) = u(ix,iy,iz) + grad_ug
         vbc(ix,iy,1) = v(ix,iy,iz)
         pbc2(ix,iy,1)=0.5*(u(ix,iy,iz)**2 + v(ix,iy,iz)**2) +
     +              0.25*(wf(ix,iy,izm1)**2 + wfbc(ix,iy,1)**2)
         xmeanp = xmeanp + pbc2(ix,iy,1)
c
c -------- FIX upper radiation boundary conditions
c
         ufbc(ix,iy,1) = ubc(ix,iy,1)
         vfbc(ix,iy,1) = vbc(ix,iy,1)
c        wfbc(ix,iy,1) = wbc(ix,iy,1)
         wbc(ix,iy,1)  = w(ix,iy,iz)
      enddo
      enddo
      call mpi_sum_xy(xmeanp,myid,iss,ise,1)
      do iscl=1,nscl
         do iy=iys,iye
         do ix=1,nnx
            tbc(ix,iy,iscl,1) = t(ix,iy,iscl,iz) +
     +                          dtdzf(iscl)*dzu(nnzp1)
         enddo
         enddo
      enddo
      xmeanp = xmeanp*fnxy
      do iy=iys,iye
      do ix=1,nnx
         pbc2(ix,iy,1) = pbc2(ix,iy,1) - xmeanp
      enddo
      enddo
c
c ---------- end if block
c
      endif
c
      do iy=iys,iye
      do ix=1,nnx
         w(ix,iy,izp1)   = wbc(ix,iy,1)
         e(ix,iy,izp1)   = ebc(ix,iy,1)
c
         wf(ix,iy,iz)   = wfbc(ix,iy,1)
         uf(ix,iy,izp1) = ufbc(ix,iy,1)
         vf(ix,iy,izp1) = vfbc(ix,iy,1)
c
         u(ix,iy,izp1) = ubc(ix,iy,1)
         v(ix,iy,izp1) = vbc(ix,iy,1)
c
c ------------- note w and e nnz+1 values are not needed
c
c        w(ix,iy,izp1) = wbc(ix,iy,1)
c        e(ix,iy,izp1) = ebc(ix,iy,1)
         r3(ix,iy,izp1)= 0.0
         r5(ix,iy,izp1)= 0.0
c
c ---------- set derivatives at top of box (wx,wy not needed)
c            ux,uy,vx,vy are used in e production, but neglect
c            at top of box becuase of bc
c
         wx(ix,iy,izp1) = 0.0
         wy(ix,iy,izp1) = 0.0
         ux(ix,iy,izp1) = 0.0
         uy(ix,iy,izp1) = 0.0
         vx(ix,iy,izp1) = 0.0
         vy(ix,iy,izp1) = 0.0
      enddo
      enddo
      do iscl=1,nscl
         do iy=iys,iye
         do ix=1,nnx
            t(ix,iy,iscl,izp1) = tbc(ix,iy,iscl,1)
            t(ix,iy,iscl,izp2) = tbc(ix,iy,iscl,1)
         enddo
         enddo
      enddo
c
      return
      end

      subroutine busngr(zeta,phim,phis,psim,psis)
c
c ---- Businger's version of similarity theory
c
      data pih /1.57079633/
      save pih
c
      if(zeta .lt. 0.) then
         x=(1.0 - 15.0*zeta)**0.25
         phim = 1.0/x
         psim = 2.0*alog((1.0+x)/2.0) + alog((1.0+x*x)/2.0) -
     +          2.0*atan(x)+pih
         if(psim.gt.2.0)psim=2.0
         y = sqrt(1.0-9.0*zeta)
         phis = 0.74/y
         psis = alog((1.0+y)/2.0)*2.0
      else if(zeta .gt. 0) then
         phim = 1.0 + 4.7*zeta
         phis = 0.74 + 4.7*zeta
         psim = -4.7*zeta
         psis = -4.7*zeta
      else
         phim = 1.0
         phis = 0.74
         psim = 0.0
         psis = 0.0
      endif
      return
      end

      subroutine fzol(zeta,phim,phis,psim,psis)
c        estimate the stability functions for momentum, m
c                                         and scalars,  c
c        from input of the stability parameter zeta = z/L

      data c1/5./
      data a3,b3,a4,b4/1.258,8.382,-28.862,98.9545/
      data zetam,zetas/-0.2,-1.0/
      save c1, a3, b3, a4, b4, zetam, zetas
c
      psimu(Y)  = 1.571 + 2.0*(alog(0.5*(1.0 + Y)) - atan(Y)) +
     +            alog(0.5 + 0.5*Y**2)
      psisu(Y)  = 2.0*alog(0.5 + 0.5*Y)
      psicu(Y,G)= (1.0 - G)*alog(abs(Y - 1.0))
     +          + 0.5*(G + 2.0)*alog(abs(Y**2 + Y + 1.0))
     +          - (2.0*G + 1.0) / sqrt(3.0) *
     +            atan((Y + 0.5)*2.0/sqrt(3.0))
      Xm(zol)   = (1.0 - 16.0*zol)**0.25
      Xs(zol)   = sqrt(1.0 - 16.0*zol)
      Xc(zol,f) =  abs(1.0 - f*zol)**(4.0/3.0)/(1.0 - f*zol)
c
      if(zeta.ge.0.0)       then
c                                          STABLE
      if(zeta.le.1.0) then
        phim = 1.0 + c1 * zeta
        psim = - c1 * zeta
        phis = phim
        psis = psim
                      else
c                                   use limiting form
        phim = c1 + zeta
        psim = (1.0 - c1)*(1.0 + alog(zeta) ) - zeta
        phis = phim
        psis = psim
                      endif

                            else
c                                         UNSTABLE
c                                                  momentum
       if(zeta.ge.zetam) then
         phim = 1.0 / Xm(zeta)
         psim = psimu(Xm(zeta))
                         else
c                            use convective limit for momentum
         X = (1.0 - b3/a3 * zeta)**(1.0/3.0)

         fm = a3**(-1.0/3.0)
         phim = fm / Xc(zeta,b3/a3)
         psim = psimu(Xm(zetam))
     *        + psicu(Xc(zeta,b3/a3),fm)
     *        - psicu(Xc(zetam,b3/a3),fm)
                         endif

c                                         UNSTABLE scalars
       if(zeta.ge.zetas) then
         phis = 1.0/Xs(zeta)
         psis = psisu(Xs(zeta))
                         else
c                              use convective limit for scalars
         fs =   abs(a4)**(-1.0/3.0)*abs(a4)/a4
         phis = (a4 - b4*zeta)**(-1.0/3.0)
         psis = psisu(Xs(zetas))
     *        + psicu(Xc(zeta,b4/a4),fs)
     *        - psicu(Xc(zetas,b4/a4),fs)
                         endif

                            endif
       return
       end

      subroutine suft(it)
c
c ---------- iterate for zeta = z/L using bisection method
c            either businger or large functions can be specified
c
c            isfc = 0, specified surface heat flux
c                 = 1, specified surface temperature
c
      use pars
      use fields
      use con_data
      use con_stats
      use moisture, only: saturation_specific_humidity
      real buf(3+nscl)
      include 'mpif.h'
      integer istatus(mpi_status_size)
c
      parameter (iter_mo = 30, zeta_min = -6.0, zeta_max = 3.0)
c
c ---------- limiting value for wind
c
      ufree = 0.07*(abs(batag*qstar(1)*dzw(1)))**(1./3.)
c
c ---- save old utau
c
      utausv = utau
      utau2  = utau*utau
c
      iz   = 1
      izp1 = iz + 1
      izm1 = iz - 1
c
      buf(1)  = 0.0
      buf(2)  = 0.0
      buf(3)  = 0.0
      tol     = 0.01
      do iy=iys,iye
      do ix=1,nnx
         buf(1) = buf(1) + u(ix,iy,iz)
         buf(2) = buf(2) + v(ix,iy,iz)
         wind(ix,iy) = sqrt((u(ix,iy,iz)+ugal)**2
     +                    +v(ix,iy,iz)*v(ix,iy,iz))
         buf(3) = buf(3) + wind(ix,iy)
      enddo
      enddo
      do iscl=1,nscl
         buf(3+iscl) = 0.0
         do iy=iys,iye
         do ix=1,nnx
            buf(3+iscl) = buf(3+iscl) + t(ix,iy,iscl,iz)
         enddo
         enddo
      enddo
c
c -------- get x-y slab sums
c
      call mpi_sum_xy(buf,myid,iss,ise,(3+nscl))
      u1xy  = buf(1)*fnxy + ugal
      v1xy  = buf(2)*fnxy
      windm = buf(3)*fnxy
      do iscl=1,nscl
         t1xy(iscl) = buf(3+iscl)*fnxy
      enddo
      vsfc  = sqrt(u1xy*u1xy+v1xy*v1xy)
      windm = max(windm,ufree,0.00001)
      vsfc  = max(vsfc,ufree,0.00001)
      zosdy = alog(abs(z1/zos))
c
c ---------- limits for zeta
c
      zeta_mn = zeta_min
      zeta_mx = zeta_max
      if(isfc .eq. 0) then
         f_con = z1*batag*vk*qstar(1)/((windm*vk)**3)
      else
         d_theta = vk74in*(tsfcc(1) - t1xy(1))
         f_con   = z1*batag*vk*d_theta/((windm*vk)**2)
      endif
c
c --------- iteration for zeta
c
      do iter=1,iter_mo
         zeta_a = 0.5*(zeta_mn + zeta_mx)
         if(ismlt .eq. 1) then
             call busngr(zeta_a,phim,phis,psim,psis)
         else
             call fzol(zeta_a,phim,phis,psim,psis)
         endif
         u_fac = (zody - psim)
         if(isfc .eq. 0) then
            f_new =  zeta_a + f_con*u_fac**3
         else
            t_fac = 1.0/(zosdy - psis)
            f_new =  zeta_a + f_con*u_fac*u_fac*t_fac
         endif
         if(f_new .lt. 0.0) then
            zeta_mn = zeta_a
         else
            zeta_mx = zeta_a
         endif
c
c ----------- iteration details
c
c        utau      = windm*vk/(zody-psim)
c        write(nprt,1000) iter, zeta_a, utau, phim, psim
c1000    format(' 1000 iter = ',i5,' zeta = ',e15.6,' u_* = ',e15.6,
c    +          ' phim = ',e15.6,' psim = ',e15.6)
      enddo
c
c --------- check if neutral surface layer
c
      amonin = 1000.0
      zeta = 0.0
      if(ibuoy .eq. 0 .or. f_con .eq. 0.0) then
         utau = windm*vk/zody
         dnom = zosdy*vk74in
      else
         utau = windm*vk/(zody-psim)
         dnom = (zosdy-psis)*vk74in
      endif
      if(isfc .eq. 0) then
         tsfcc(1) = t1xy(1) + qstar(1)*dnom/utau
      endif
      t10xy(1) = t1xy(1) - tsfcc(1)
      thstar(1) = t10xy(1)/dnom
      if(isfc .eq. 1) qstar(1) = -utau*thstar(1)
      if(ibuoy .ne. 0 .and. batagk*qstar(1) .ne. 0.0) then
         amonin = -utau**3/(batagk*qstar(1))
         zeta   = z1/amonin
      endif
c
c ------- surface details, for debug
c
c     write(nprt,2000) windm, utau, qstar(1), tsfcc(1), amonin, zeta,
c    +              z1, batag, vk, batagk, zo
c2000 format(' 2000 suft ',/,
c    +       '    windm = ',e15.6,' utau = ',e15.6,' qstar = ',e15.6,/,
c    +       '    tsfcc = ',e15.6,' MO L = ',e15.6,' z1/L = ',e15.6,/,
c    +       '    z1 = ',e15.6,' batag = ',e15.6,' vk = ',e15.6,/,
c    +       '    batagk = ',e15.6,' zo = ',e15.6)
c
      if (utau.gt.10.0) then
         write(6,9000)
         write(6,9200) utau,windm
         go to 9999
      endif
      if (t10xy(1).gt.0. .and. qstar(1) .gt. 0.) then
         write(6,9000)
         write(6,9300) u1xy,v1xy,t1xy(1),
     +                 tsfcc(1),amonin,utau,it
         go to 9999
      endif
c
c Saturated surface humidity uses the same transfer resistance.
      tsfcc(iqv) = saturation_specific_humidity(tsfcc(1),
     +                                          surface_pressure)
      t10xy(iqv) = t1xy(iqv)-tsfcc(iqv)
      thstar(iqv) = t10xy(iqv)/dnom
      qstar(iqv) = -utau*thstar(iqv)
      aut3m(iqv) = qstar(iqv)
c
      zol = zeta
      hol = zol*zi/z1
c
c ---- note roundoff problem in angles if close to multiples of pi
c
      tep = u1xy/vsfc
      if(tep.gt.1.)  tep = 1.0
      if(tep.lt.-1.) tep = -1.0
      thta      = acos(tep)
      utau2     = utau*utau
      au13m     = -utau2*cos(thta)
      au23m     = -utau2*sin(thta)*sign(1.,v1xy)
      aut3m(1)  =  qstar(1)
c
      return
c
c -------- iteration did not converge
c
 9999 continue
 9000 format(' Trouble in SR. suft')
 9200 format(' Stop because utau = ',e15.6,' windm = ',e15.6)
 9300 format(' ** CHECK SFC U = ',e15.6,' V=',e15.6,' T,TS = ',2e15.6,
     +       ' L =',e15.6,' U_* = ',e15.6,' AT IT = ',i5)
      call mpi_abort(mpi_comm_world,icode,ierr)
      end

      subroutine sufto(it)
c
      use pars
      use fields
      use con_data
      use con_stats
      real buf(3+nscl)
c
c ------- version of similarity theory adpated for ocean flows
c      option to use businger or large version of similarity theory
c
      iz    = 1
      izm1  = iz - 1
      izp1  = iz + 1
      z1_a  = abs(z1)
      buf(1)  = 0.0
      buf(2)  = 0.0
      buf(3)  = 0.0
      tol     = 0.01
      do iy=iys,iye
      do ix=1,nnx
         buf(1) = buf(1) + u(ix,iy,iz)
         buf(2) = buf(2) + v(ix,iy,iz)
         wind(ix,iy) = sqrt((u(ix,iy,iz)+ugal)**2
     +                    +v(ix,iy,iz)*v(ix,iy,iz))
         buf(3) = buf(3) + wind(ix,iy)
      enddo
      enddo
      do iscl=1,nscl
         buf(3+iscl) = 0.0
         do iy=iys,iye
         do ix=1,nnx
            buf(3+iscl) = buf(3+iscl) + t(ix,iy,iscl,iz)
         enddo
         enddo
      enddo
c
c -------- get x-y slab sums
c
      call mpi_sum_xy(buf,myid,iss,ise,(3+nscl))
      u1xy  = buf(1)*fnxy + ugal
      v1xy  = buf(2)*fnxy
      windm = buf(3)*fnxy
      do iscl=1,nscl
         t1xy(iscl) = buf(3+iscl)*fnxy
      enddo
      vsfc  = sqrt(u1xy*u1xy+v1xy*v1xy)
      windm = amax1(windm,ufree)
      vsfc  = amax1(vsfc,ufree)
c
      t10xy(1)=-qstar(1)/utau*zody*vk74in
c
c ---- check for temperature boundary condition
c
      if(isfc .eq. 0 ) then
         tsfcc(1)=t1xy(1)-t10xy(1)
      endif
c     vsfc=sqrt(u1xy*u1xy+v1xy*v1xy)
c     if(windm.le.0.01)windm=0.01
c     if(vsfc .le.0.01)vsfc =0.01
c
c ----------- input surface wind stress (tau = 0.0184n/m*m)
c             density rho = 1000kg/m^3
c
c     utau = 4.29e-03
c     utau = 6.10e-03
      utau = 7.00e-03
c
c **** save old utau
      utausv = utau
      utau2  = utau*utau
      if (ibuoy.eq.0 .or. qstar(1) .eq. 0.) then
          amonin    = 1000.
          zeta      = 0.
          thstar(1) = 0.0
          t10xy(1)  = 0.0
      else
          amonin = -utau2*utau/(batagk*qstar(1))
          zeta   = z1_a/amonin
      endif
      if (t10xy(1).lt.0. .and. qstar(1) .lt. 0.) then
         write(6,1234)u1xy,v1xy,t1xy(1),tsfcc(1),amonin,utau,it
 1234    format(' ** check sfc u=',e12.3,' v=',e12.3,' t,ts=',2f10.3,
     +     ' l=',e12.3,' u*=',e12.3,' at it=',i5)
         go to 9999
      endif
c
c -------- for stable,neutral and unstable pbl get drift velocity
c
      if(ismlt .eq. 1) then
          call busngr(zeta,phim,phis,psim,psis)
      else
          call fzol(zeta,phim,phis,psim,psis)
      endif
      udrift = windm + stokes(1) - stokess + utau*(zody-psim)*vkin
      vdrift = 0.0
      dnom      = (zody-psis)*vk74in
      if (isfc.eq.1) then
         thstar(1) = (t1xy(1) - tsfcc(1))/dnom
         t10xy(1)  = thstar(1)*dnom
         qstar(1)  = - utau*thstar(1)
      else
         thstar(1)  = -qstar(1)/utau
         tsfcc(1)   = t1xy(1)-thstar(1)*dnom
         t10xy(1)   = thstar(1)*dnom
      endif
      zol = zeta
      hol = zol*zi/z1
c
c ---------- examples of two other scalars
c
c     c
c     c **** get flux of b scalar, specified surface value
c     c
c           dnom      = (zody-psis)*vk74in
c           thstar(2) = (t1xy(2)-tsfcc(2))/dnom
c           qstar(2)  = -thstar(2)*utau
c           t10xy(2)  = thstar(2)*dnom
c           aut3m(2)  =  qstar(2)
c     c
c     c **** get surface value of c scalar, specified surface flux
c     c
c           dnom      = (zody-psis)*vk74in
c           thstar(3) = -qstar(3)/utau
c           tsfcc(3)  = t1xy(3) - dnom*thstar(3)
c           t10xy(3)  = thstar(3)*dnom
c           aut3m(3)  = qstar(3)
c
c **** note roundoff problem in angles are close to multiples of pi
c     tep=u1xy/vsfc
c     if(tep.gt.1.)tep=1.
c     if(tep.lt.-1.)tep=-1.
c     thta=acos(tep)
      utau2 = utau*utau
c     au13m = -utau2*cos(thta)
c     au23m = -utau2*sin(thta)*sign(1.,v1xy)
      au13m = utau2
      au23m = 0.0
      aut3m(1)= qstar(1)
c
      return
c
c --------- trouble in sl routine
c
 9999 continue
c
      write(6,9000)
 9000 format(' Trouble in SR. sufto')
      call mpi_finalize(ierr)
      stop
      end

      subroutine suft2(u_level1,it)
c
      use pars
      use fields
      use con_data
      use con_stats
      use moisture, only: saturation_specific_humidity
c
      real u_level1(nnx,iys:iye,2+nscl)
      real first_level(nscl), surface_values(nscl), fluxes(nscl)
c
c     u_level1(.,.,1) = u
c     u_level1(.,.,2) = v
c     u_level1(.,.,3) = theta
c     u_level1(.,.,4) = more scalars
c
      tol = 0.01
      ufree=0.07*(abs(batag*qstar(1)*dzw(1)))**(1./3.)
      zeta_mn = -6.0
      zeta_mn_i = 1.0/zeta_mn
      iz   = 1
      zosdy = alog(abs(z1/zos))
c     izm1 = iz - 1
c     izp1 = iz + 1
c
c      write(nprt,3131) myid, utau, zody, vk74in, batagk,
c    +               u_level1(jxs,1,3), u_level1(jxe,1,3),
c    +               u_level1(jxs,1,1), u_level1(jxe,1,1),
c    +               u_level1(jxs,1,2), u_level1(jxe,1,2)
c3131  format(' in suft2 myid = ',i4,/,
c    +        ' utau = ',e15.6,' zody = ',e15.6,/,
c    +        ' vk74in = ',e15.6,' batagk = ',e15.6,/,
c    +        ' t(jxs) = ',e15.6,' t(jxe) = ',e15.6,/,
c    +        ' u(jxs) = ',e15.6,' u(jxe) = ',e15.6,/,
c    +        ' v(jxs) = ',e15.6,' v(jxe) = ',e15.6)
c
      do iy=iys,iye
      do ix=mxs,mxe
c
c Use the general wall solve for SST and neutral conditions.
      if(isfc .eq. 1 .or. batagk*qstar(1) .eq. 0.0) then
         first_level = u_level1(ix,iy,3:2+nscl)
         surface_values = t_grnd(ix,iy,:)
         fluxes = qstar
         windm = max(0.00001,sqrt(sum(u_level1(ix,iy,1:2)**2)))
         call mo(ibuoy,isfc,ismlt,vk,batag,zody,zosdy,z1,windm,utau,
     +           nscl,first_level,surface_values,fluxes,
     +           zol,cd,ch,amonin)
         t_grnd(ix,iy,:) = surface_values
         taut3m(ix,iy,:) = fluxes
         tau13m(ix,iy) = -utau**2*u_level1(ix,iy,1)/windm
         tau23m(ix,iy) = -utau**2*u_level1(ix,iy,2)/windm
         cycle
      endif
c
c ----------------- first guess for utau
c
      utau = .001
c
      t10xy(1) = -qstar(1)/utau*zosdy*vk74in
      tsfcc(1) = u_level1(ix,iy,3) - t10xy(1)
      vsfc2    = u_level1(ix,iy,1)**2 + u_level1(ix,iy,2)**2
      vsfc     = sqrt(vsfc2)
      windm    = ufree+vsfc
      utausv   = utau
      utau2    = utau*utau
      amonin   = -utau2*utau/(batagk*qstar(1))
      if(amonin.eq.0.) then
            write(6,5050) ix,iy,it,utau,amonin
 5050       format(' 5050, sr. suft2, trouble at ',/,
     +             ' ix = ',i6,'iy = ',i6,' it = ',i6,' utau = ',e15.6,
     +             ' amonin = ',e15.6)
            stop
      endif
c
c ---- for unstable, free convection pbl
c
      iter = 0
 100  continue
c
c ----------------- limit the min (-l/z) change to accmmodate stable flow
c
      zeta_i = amin1(amonin/z1,zeta_mn_i)
      zeta_a = 1.0/zeta_i
c
      if(ismlt .eq. 1) then
          call busngr(zeta_a,phim,phis,psim,psis)
      else
          call fzol(zeta_a,phim,phis,psim,psis)
      endif
      utau     = windm*vk/(zody-psim)
      thstar(1)=-qstar(1)/utau
      amonold  = amonin
      amonin   = utau*utau/(batagk*thstar(1))
      diff     = abs(amonin - amonold)
c      write(nprt,5656)iter,psim,utau,zeta,amonin,dmonin,diff
c 5656 format(' iter=',i4,' phm=',e10.3,' utau=',e10.3,
c     1      ' zeta=',e10.3,' l=',e10.3,' diff = ',e12.4)
      iter = iter+1
      if(iter.gt.10)go to 1000
      if(diff.gt.abs(tol*amonin)) go to 100
 1000 continue
c
 2000 continue
c
      if (utau.gt.10.) then
         write(6,232)utau,windm
  232    format(' stop because utau=',e15.6,' windm=',e15.6)
         stop 9999
      endif
      dnom = (zosdy-psis)*vk74in
      t10xy(1) = -qstar(1)/utau*dnom
      t_grnd(ix,iy,1) = u_level1(ix,iy,3) - t10xy(1)
c
      zol = zeta_a
      hol = zol*zi/z1
      tep = u_level1(ix,iy,1)/windm
      if(tep.gt.1.)  tep = 1.0
      if(tep.lt.-1.) tep = -1.0
      thta  = acos(tep)
      utau2 = utau*utau
c     au13m=-utau2*cos(thta)
c     au23m=-utau2*sin(thta)*sign(1.,u_level1(ix,iy,2))
c     aut3m(1)= qstar(1)
c
      tau13m(ix,iy)   = -utau2*cos(thta)
      tau23m(ix,iy)   = -utau2*sin(thta)*sign(1.,u_level1(ix,iy,2))
      taut3m(ix,iy,1) = qstar(1)
c
c Diagnose the vapor flux from saturation at the local wall temperature.
      t_grnd(ix,iy,iqv) = saturation_specific_humidity(
     +                             t_grnd(ix,iy,1),surface_pressure)
      taut3m(ix,iy,iqv) = utau*(t_grnd(ix,iy,iqv) -
     +                               u_level1(ix,iy,2+iqv))/dnom
c
c
c ------- end of x-y loops
c
      enddo
      enddo
c
      return
      end

      subroutine forcing
c
c ----------- update surface temperature based on a
c             constant cooling rate
c
      use pars
      use fields
      use fftwk
      use con_data
      use con_stats
      include 'mpif.h'
c
      t_surface = t_surf_i - c_rate*time
c
      do j=iys,iye
      do i=1,nnx
         t_grnd(i,j,1) = t_surface
      enddo
      enddo
c
      return
      end

      subroutine bcast_pbc
c
c ---- send upper boundary conditions to other processors
c      for fft solution of pressure
c
      use pars
      use fields
      include 'mpif.h'
      integer istatus(mpi_status_size)
c
      if(numprocs .eq. 1) go to 999
c
      irow_r = mod(myid,ncpu_s)
      irow_t = is_s(numprocs-1) + irow_r
      num = nnx*(iye+1-iys)
c
c ----- check which row myid is in
c
      if(iss .ne. is_s(numprocs-1)) then
c
c ------ not in the top row, receive from top
c
        call mpi_recv(pbc(1,iys,1),num,mpi_real8,irow_t,1,
     +       mpi_comm_world,istatus,ierr)
      else
c
c ------ myid is in the top row, send to everyone below
c
        do l=irow_r,irow_t-ncpu_s,ncpu_s
           call mpi_send(pbc(1,iys,1),num,mpi_real8,l,1,
     +          mpi_comm_world,ierr)
        enddo
      endif
c
c --------- same thing for another variable
c
      if(iss .ne. is_s(numprocs-1)) then
c
c ------ not in the top row, receive from top
c
        call mpi_recv(pbc2(1,iys,1),num,mpi_real8,irow_t,1,
     +       mpi_comm_world,istatus,ierr)
      else
c
c ------ in the top row, send to everyone below
c
        do l=irow_r,irow_t-ncpu_s,ncpu_s
           call mpi_send(pbc2(1,iys,1),num,mpi_real8,l,1,
     +          mpi_comm_world,ierr)
        enddo
      endif
c
  999 continue
c
      return
      end

      subroutine bcast_surf
c
c ---- send bottom geometry to all other processors
c      for computation of pressure drag at all z
c
      use pars
      use fields
      include 'mpif.h'
      integer istatus(mpi_status_size)
c
      if(iss == 0) then
        k = 1
        do j=iys,iye
        do i=1,nnx
           gms(i,j,1) = gm(i,j,k,1)
           gms(i,j,2) = gm(i,j,k,2)
           gms(i,j,3) = gm(i,j,k,3)
        enddo
        enddo
      endif
c
      if(numprocs == 1) go to 999
c
      irow_r = mod(myid,ncpu_s)
      irow_t = is_s(numprocs-1) + irow_r
      num    = nnx*(iye+1-iys)
c
c ----- check which row myid is in
c
      if(iss /= is_s(0)) then
c
c ------ not in the bottom row, receive from bottom
c
        call mpi_recv(gms(1,iys,1),num,mpi_real8,irow_r,1,
     +       mpi_comm_world,istatus,ierr)
      else
c
c ------ myid is in the bottom row, send to everyone else
c
        do l=irow_r+ncpu_s,irow_t,ncpu_s
           call mpi_send(gms(1,iys,1),num,mpi_real8,l,1,
     +          mpi_comm_world,ierr)
        enddo
      endif
c
c --------- same thing for another variable
c
      if(iss /= is_s(0)) then
c
c ------ not in the bottom row, receive from bottom
c
        call mpi_recv(gms(1,iys,2),num,mpi_real8,irow_r,1,
     +       mpi_comm_world,istatus,ierr)
      else
c
c ------ myid is in the bottom row, send to everyone else
c
        do l=irow_r+ncpu_s,irow_t,ncpu_s
           call mpi_send(gms(1,iys,2),num,mpi_real8,l,1,
     +          mpi_comm_world,ierr)
        enddo
      endif
c
c --------- same thing for another variable
c
      if(iss /= is_s(0)) then
c
c ------ not in the bottom row, receive from bottom
c
        call mpi_recv(gms(1,iys,3),num,mpi_real8,irow_r,1,
     +       mpi_comm_world,istatus,ierr)
      else
c
c ------ myid is in the bottom row, send to everyone else
c
        do l=irow_r+ncpu_s,irow_t,ncpu_s
           call mpi_send(gms(1,iys,3),num,mpi_real8,l,1,
     +          mpi_comm_world,ierr)
        enddo
      endif
  999 continue
c
      return
      end
