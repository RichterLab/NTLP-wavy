      subroutine spline(x,y,n,yp1,ypn,y2)
      integer n, nmax
      real yp1, ypn, x(n), y(n), y2(n)
      parameter (nmax=5000)
      integer i, k
      real p, qn, sig, un, u(nmax)
      if(yp1 .gt. .99e30) then
         y2(1) = 0.0
         u(1)  = 0.0
      else
         y2(1) = -0.5
         u(1) = (3./(x(2) - x(1)))*((y(2) - y(1))/(x(2) - x(1)) - yp1)
      endif
      do i=2,n-1
         sig = (x(i) - x(i-1))/(x(i+1) - x(i-1))
         p = sig*y2(i-1) + 2.0
         y2(i) = (sig - 1.0)/p
         u(i) = (6.0*((y(i+1) - y(i))/(x(i+1) - x(i)) - (y(i) - y(i-1))
     +          /(x(i) - x(i-1)))/(x(i+1) - x(i-1)) - sig*u(i-1))/p
      enddo
      if(ypn .gt. .99e+30) then
         qn = 0.0
         un = 0.0
      else
         qn = 0.5
         un = (3.0/(x(n) - x(n-1)))*
     +        (ypn - (y(n) - y(n-1))/(x(n) - x(n-1)))
      endif
      y2(n) = (un - qn*u(n-1))/(qn*y2(n-1) + 1.0)
      do k=n-1,1,-1
         y2(k) = y2(k)*y2(k+1) + u(k)
      enddo
c
      return
      end

      subroutine splint(xa,ya,y2a,n,x,y)
      integer n
      real x,y, xa(n), y2a(n), ya(n)
      integer k,khi,klo
      real a,b,h
      klo = 1
      khi = n
    1 continue
        if(khi - klo .gt. 1) then
           k = (khi + klo)/2
           if(xa(k) .gt. x) then
              khi = k
           else
              klo = k
           endif
           go to 1
      endif
      h = xa(khi) - xa(klo)
      a = (xa(khi) - x)/h
      b = (x - xa(klo))/h
      y = a*ya(klo) + b*ya(khi) +
     +    ((a**3 - a)*y2a(klo) + (b**3 - b)*y2a(khi))*(h**2)/6.0
c
      return
      end

      subroutine hx_deriv(ax_s,trigx,xk,nnx,ax)
c
c -------- get an x derivative saving the input. Use fftpack routines
c          with fftpack storage a0, (a1,b1), (a2,b2),...,an
c          assumes that first wavenumber xk(1) = 0.0
c
c          assumes that wavenumbers are normalized by number of points
c
      real xk(nnx), trigx(2*nnx+15), ax_s(nnx), ax(nnx)
c
      fn = 1.0/float(nnx)
      do i=1,nnx
         ax(i) = ax_s(i)*fn
      enddo
c
      call rfftf(nnx,ax(1),trigx)
c
      ii      = 1
      ax(1)   = 0.0
      ax(nnx) = 0.0
      do ix=2,nnx-1,2
         ii       = ii + 1
         temp     = ax(ix)
         ax(ix)   = -xk(ii)*ax(ix+1)
         ax(ix+1) = xk(ii)*temp
      enddo
      call rfftb(nnx,ax(1),trigx)
c
      return
      end

      subroutine gal_interp(f,trigx,nnx,xk,dx,fi)
c
c ---------- propagate array f forward in space by distance dx
c            input is fourier coefficients in fftpack order
c
      real f(nnx), trigx(15+4*nnx), fi(nnx), xk(nnx)
c
      ncx = nnx/2 + 1
c
c --------- generate new coefficients
c
      cc    = 1.0
      ss    = 0.0
      fi(1) = f(1)*cc
      kk    = 1
      do i=2,nnx-1,2
         kk = kk + 1
         cc = cos(xk(kk)*dx)
         ss = sin(xk(kk)*dx)
         aa = f(i)
         bb = f(i+1)
         fi(i)   = aa*cc - bb*ss
         fi(i+1) = bb*cc + aa*ss
      enddo
      cc      = cos(xk(ncx)*dx)
      ss      = 0.0
      aa      = f(nnx)
      fi(nnx) = aa*cc
c
c --------- transform back to get function at correct x points
c
      call rfftb(nnx,fi(1),trigx)
c
      return
      end

      subroutine hdot_interp(f,trigx,nnx,xk,dx,cs,fi)
c
c ----------- get hdot assuming packet moves with speed cs
c
      real f(nnx), trigx(15+4*nnx), fi(nnx), xk(nnx)
c
      ncx = nnx/2 + 1
c
c --------- generate modified fourier coefficients
c
      uu    = -cs
      fi(1) = 0.0
      kk    = 1
      do i=2,nnx-1,2
         kk = kk + 1
         uk = xk(kk)*uu
         cc = cos(xk(kk)*dx)
         ss = sin(xk(kk)*dx)
         aa = f(i)
         bb = f(i+1)
         fi(i)     = uk*(aa*ss + bb*cc)
         fi(i+1)   = uk*(bb*ss - aa*cc)
      enddo
      fi(nnx) = 0.0
c
c --------- transform back to get function at correct x points
c
      call rfftb(nnx,fi(1),trigx)
c
      return
      end

      subroutine surf_setup_gabls
c
c ------- set basic parameters of gabls surface and evaluate pieces that are
c         independent of time
c
      use pars
      use fields
      use fftwk
      use con_data
      use con_stats
      use wavy_pars
c
c --------- allocate surface arrays
c
      allocate(eta0(nnx,nny))
c
      wave = xl/4.0
      fac  = pi2/wave
      ak   = 0.3
      ampl = ak*wave/pi2
      dx   = xl/float(nnx)
      do j=iys,iye
      do i=1,nnx
         eta0(i,j)  = ampl*cos(fac*dx*float(i-1))
         u_orbit(i,j) = 0.0
         v_orbit(i,j) = 0.0
      enddo
      enddo
c
      return
      end

      subroutine get_surf_gabls(t_bndy)
c
c ------- generate new gabls surface at t = t_bndy. smoothly add or subtract
c         bumps by varying the amplitude
c
      use pars
      use fields
      use fftwk
      use con_data
      use con_stats
      use wavy_pars
c
c     t1_st  =  10.0 ! time relative to t_zero set by i_move_step
c
      t1_st  = 100000.0 ! to make surface always flat for initialization
c
      t1_en  = t1_st + 200.0
c
      b_rate = 1.0/(t1_en - t1_st)
c
      if(t_bndy .lt. t1_st) then
         ampl_fac  = 1.0
         ampl_rate = 0.0
      elseif(t_bndy .ge. t1_st .and. t_bndy .lt. t1_en) then
         ampl_fac  = amax1((1.0 - b_rate*(t_bndy - t1_st)),0.0)
         ampl_rate = -b_rate
      elseif(t_bndy .ge. t1_en) then
         ampl_fac  = 0.0
         ampl_rate = 0.0
      endif
c
      do j=iys,iye
      do i=1,nnx
         bndy(i,j)    = ampl_fac*eta0(i,j)
         hdot(i,j)    = ampl_rate*eta0(i,j)
         w_orbit(i,j) = hdot(i,j)
      enddo
      enddo
c
      return
      end

      subroutine surf_setup
c
c ------- set basic parameters of surface and evaluate pieces that are
c         independent of time
c
      use pars
      use fields
      use fftwk
      use con_data
      use con_stats
      use wavy_pars
      include 'mpif.h'
      integer istatus(mpi_status_size)
c
      real amp(nnx,nny), spec_dir(nnx,nny)
c
c --------- allocate surface arrays
c
      allocate(omega(nnx,nny),
     +         eta0(nnx,nny),
     +         z_hat(2,nnx,nny),
     +         v_wrk(nny,jxs:jxe,2),
     +         s_wrk(nnx+2,iys:iye,2),
     +         eta_wrk(nny,i2xs:i2xe),
     +         eta_wrk2(nny,jxs:jxe),
     +         ran_amp(2,nnx,nny),
     +         kmag_i(nny,ncx))
c
c ------------- get omega
c
      do j=1,nny
      do i=1,nnx
         omega(i,j) = sqrt(sqrt(xkn(i)**2 + ykn(j)**2)*grav)
      enddo
      enddo
c
c --------- special array of wavenumbers for computing u_o, v_o
c
      do i=2,ncx
         temp = xkn(i)**2
         do j=1,nny
            kmag_i(j,i) = 1.0/sqrt(ykn(j)**2 + temp)
         enddo
      enddo
      do j=2,nny
         kmag_i(j,1) = 1.0/sqrt(ykn(j)**2)
      enddo
c
c ------- zero (kx, ky) wavenumber
c
      kmag_i(1,1) = 0.0
c
c     if(l_root) then
c
c ------- normalize random amplitudes so that their squared sum = 1
c         on root processor
c
         idum = -wave_seed
         do j=1,nny
         do i=1,nnx
            ran_amp(1,i,j) =  gasdev(idum)
            ran_amp(2,i,j) =  gasdev(idum)
         enddo
         enddo
         sum1 = 0.0
         sum2 = 0.0
         do j=1,nny
         do i=1,nnx
            sum1 = sum1 + ran_amp(1,i,j)
            sum2 = sum2 + ran_amp(2,i,j)
         enddo
         enddo
         sum1 = sum1*fnxy
         sum2 = sum2*fnxy
         var1 = 0.0
         var2 = 0.0
         do j=1,nny
         do i=1,nnx
            var1 = var1 + (ran_amp(1,i,j) - sum1)**2
            var2 = var2 + (ran_amp(2,i,j) - sum2)**2
         enddo
         enddo
         var1 = var1*fnxy
         var2 = var2*fnxy
c        write(6,1345) sum1,var1, sum2,var2
c1345    format(' 1345: get surf:',/,
c    +          '      sum1 = ',e15.6,' var1 = ',e15.6,/,
c    +          '      sum2 = ',e15.6,' var2 = ',e15.6)
c
c --------- first construct the pieces independent of t
c
c     fac_a = 1.0/sqrt(2.0)
      fac_a = 1.0/2.0
      dkx   = pi2/xl
      dky   = pi2/yl
c
c ---------- Donelan from Lee 2023
c
      if(i_spec == 1) then
         angle  = atan(0.0)
         wind_x = cos(angle)
         wind_y = sin(angle)
         age     = 1.0/1.8
         omega_p = 0.663
         call donelan(dkx,dky,xkn,ykn,nnx,nny,u10,
     +                age,omega_p,angle,i_dir,amp,spec_dir,l_root)
c
      elseif(i_spec == 2) then
c
c ---------- Donelan from Imelda
c
         angle  = atan(0.0)
         wind_x = cos(angle)
         wind_y = sin(angle)
         age     = 1.0/1.2
         omega_p = 0.712
c
         call donelan(dkx,dky,xkn,ykn,nnx,nny,u10,
     +                age,omega_p,angle,i_dir,amp,spec_dir,l_root)
c
      elseif(i_spec == 3) then
c
c ---------- Erin with sech directional spectrum 20-30 m/s
c
         angle  = atan(0.0)
         wind_x = cos(angle)
         wind_y = sin(angle)
         age     = 1.0/1.2
         freq_p  = 0.07
         alpha   = 7.482e-06
         beta_d  = 1.81
c
         call erin(dkx,dky,xkn,ykn,nnx,nny,u10,
     +              age,freq_p,angle,i_dir,amp,spec_dir,
     +              alpha,beta_d,l_root)
c
      elseif(i_spec == 4) then
c
c ---------- Erin with sech directional spectrum 30-40 m/s
c
         angle  = atan(0.0)
         wind_x = cos(angle)
         wind_y = sin(angle)
         age     = 1.0/1.2
         freq_p  = 0.0703
         alpha   = 7.44e-06
         beta_d  = 1.61
c
         call erin(dkx,dky,xkn,ykn,nnx,nny,u10,
     +              age,freq_p,angle,i_dir,amp,spec_dir,
     +              alpha, beta_d,l_root)
c
      elseif(i_spec == 5) then
c
c ---------- Erin 20-30 m/s, but with swell propagation at angles
c
         angle  = atan(0.0)
         wind_x = cos(angle)
         wind_y = sin(angle)
         age     = 1.0/1.2
         freq_p = 0.0703
c
c        Fit to the spectra: alpha = 7.240e-06   beta = 1.7968
c
         call erin_swell(dkx,dky,xkn,ykn,nnx,nny,u10,
     +                age,freq_p,angle,i_dir,amp,spec_dir)
c
      elseif(i_spec == 6) then
c
c ---------- Donelan from Imelda with increase in peaky
c
         angle  = atan(0.0)
         wind_x = cos(angle)
         wind_y = sin(angle)
c        age     = 1.0/1.2
         age     = 0.2
         omega_p = 0.0997
         omega_p = 0.712
c
         call donelan(dkx,dky,xkn,ykn,nnx,nny,u10,
     +                age,omega_p,angle,i_dir,amp,spec_dir,l_root)
c
c
      else
        write(6,7401) i_spec
 7401   format('7401, bad case, i_spec = ',i5)
        stop
      endif
c
      sum_z_hat = 0.0
      if(i_dir == 0) then
         do j=1,nny
         do i=1,nnx
            amp_root  = sqrt(amp(i,j)*dkx*dky*0.5)
            eta0(i,j) = fac_a*amp_root
            sum_z_hat = sum_z_hat + eta0(i,j)
         enddo
         enddo
      elseif(i_dir == 1) then
         do j=1,nny
         do i=1,nnx
            amp_root  = sqrt(amp(i,j)*dkx*dky)
            eta0(i,j) = fac_a*amp_root
            sum_z_hat = sum_z_hat + eta0(i,j)
         enddo
         enddo
      elseif(i_dir == 2) then
         do j=1,nny
         do i=1,nnx
            amp_root  = sqrt(amp(i,j)*dkx*dky)
            eta0(i,j) = fac_a*amp_root
            sum_z_hat = sum_z_hat + eta0(i,j)
         enddo
         enddo
      endif
      write(6,5002) sum_z_hat
 5002 format('5002: sum_z_hat =',e20.10)
c
      sum_eta = 0.0
      do j=1,nny
      do i=1,nnx
         sum_eta = sum_eta + ((eta0(i,j)/fac_a)**2)*2.0
      enddo
      enddo
      write(6,5001) sum_eta
 5001 format('5001: after surf_setup sum_eta = ',e20.10)
c
      i_fac = wave_cutoff_divisor
c
      m_cut_x = nnx/i_fac
      m_cut_y = nny/i_fac
c
      i_cut_l = m_cut_x
      i_cut_u = nnx + 2 - i_cut_l
      do j=1,nny
      do i=i_cut_l,i_cut_u
         eta0(i,j) = 0.0
      enddo
      enddo
      j_cut_l = m_cut_y
      j_cut_u = nny + 2 - j_cut_l
      do j=j_cut_l,j_cut_u
      do i=1,nnx
         eta0(i,j) = 0.0
      enddo
      enddo
c
c --------- broadcast root values to other processes
c
      call mpi_bcast(eta0,nnx*nny,mpi_real8,
     +              i_root,mpi_comm_world,ierr)
c
      return
      end

      subroutine donelan(dkx,dky,xk,yk,nx,ny,u10,
     +                   age,omega_p,dir_mean,
     +                   i_dir,amp,spec_dir,l_root)
c
c -------- get amplitude of wavenumber spectrum according to donelan
c          that includes directional dependence. The routine converts the
c          frequency-directional spectrum F(omega,phi)
c          into a wavenumber-directional spectrum according to ocean optics book
c
c     Inputs are :
c
c     (xk,yk) --- (kx,ky) wavenumbers
c     u10     --- wind speed at 10 m
c     age     --- wave age = cp/u10
c     omega_p --- spectral peak in rad/s
c     dir_mean -- mean direction of wave field in radians from x-axis
c
c     Output :
c
c     amp --- amplitude of spectrum at wavenumber (xk,yk)
c     u10 --- wind speed at 10 m
c     spec_dir -- directional spectrum
c
      real xk(nx), yk(ny), amp(nx,ny), spec_dir(nx,ny)
c
      data ionce, small /0, 1.0e-03/
      save grav, pi2, ionce, small
      real kmag
c
      if(ionce == 0) then
        grav  = 9.81
        pi2   = 8.0*atan(1.0)
        ionce = 1
      endif
c
      cp      = grav/omega_p
      u10     = cp/age
      age_i   = 1.0/age
c
      if(l_root) then
         write(6,5601) cp, u10, omega_p, age, dir_mean,
     +                 dkx, dky, nx, ny,i_dir
 5601    format(' 5601: in Donelan: ',/,
     +          'cp = ',e15.6,' u10 = ',e15.6,' omega_p = ',e15.6,
     +          ' age = ',e15.6,/,
     +          ' dir mean = ',e15.6,/,
     +          ' dkx = ',e20.10,' dky = ',e20.10,
     +          ' nx = ',i6,' ny = ',i6,/,
     +       '    i_dir = ',i5)
      endif
c
      aa      = amin1(age_i,5.0)
      aa      = amax1(aa, 1.0)
      sigma_d = 0.08*(1.0 + 4.0/(aa**3))
c
      aa      = amin1(age_i,5.0)
      aa      = amax1(aa, 0.83)
      alpha_d = 0.006*(aa**0.55)
c
      if(age_i .le. 1.0) then
        gamma_d = 1.7
      else
        aa = amin1(age_i,5.0)
        gamma_d = 1.7 + 6.0*alog10(age_i)
      endif
c
      tol      = 1.0e-20
      sum_spec = 0.0
      sum_dir  = 0.0
      do j=1,ny
      do i=1,nx
         amp(i,j)      = 0.0
         spec_dir(i,j) = 1.0
      enddo
      enddo
c
c -------- first get Donelan omni spectra
c
      do j=1,ny
      do i=1,nx
         kmag    = sqrt(xk(i)**2 + yk(j)**2)
         if(i==1 .and. j==1) then
           amp(i,j) = 0.0
           omega    = 0.0
           go to 999
         endif
         omega = sqrt(grav*kmag)
         gamma = exp(-(omega - omega_p)**2/
     +           (2.0*(sigma_d**2)*omega_p**2))
         fac   = exp(-(omega_p/omega)**4)
         fac1  = gamma_d**gamma
         spec  = alpha_d*(grav**2)*(omega/omega_p)*
     +               fac*fac1/(omega**5)
c ------ see ocean optics to convert freq into wavenumber
c        and omni spectra to 2d spectrum
c
         amp(i,j)  = spec*grav*0.5/omega
         amp(i,j) = amp(i,j)/kmag
  999 continue
      enddo
      enddo
c
c -------- get donelan sech spectrum
c
      r_to_d = 360.0/pi2
      if(i_dir == 1) then
        sum_dir = 1.0
        do j=2,ny
        do i=2,nx
           kmag    = sqrt(xk(i)**2 + yk(j)**2)
           omega = sqrt(grav*kmag)
           if(abs(xk(i)) <= small) then
             xk(i) = small
           endif
c
c ---------- get angles from 0 to 180 and -180 to 0
c
           angle = atan2(yk(j),xk(i))
           ratio = omega/omega_p
           if(ratio .gt. 0.56 .and. ratio .lt. 0.95) then
             beta = 2.61*ratio**1.3
           elseif(ratio .ge. 0.95 .and. ratio .lt. 1.6) then
             beta = 2.28/ratio**1.3
           else
             beta = 1.24
           endif
           fac           = (angle - dir_mean)*beta
           sech          = 2.0/(exp(fac) + exp(-fac))
           spec_dir(i,j) = 0.5*beta*sech**2
        enddo
        enddo
        j = 1
        do i=2,nx
           kmag    = sqrt(xk(i)**2 + yk(j)**2)
           omega = sqrt(grav*kmag)
           if(abs(xk(i)) <= small) then
             xk(i) = small
           endif
c
c ---------- get angles from 0 to 180 and -180 to 0
c
           angle = atan2(yk(j),xk(i))
           ratio = omega/omega_p
           if(ratio .gt. 0.56 .and. ratio .lt. 0.95) then
             beta = 2.61*ratio**1.3
           elseif(ratio .ge. 0.95 .and. ratio .lt. 1.6) then
             beta = 2.28/ratio**1.3
           else
             beta = 1.24
           endif
           fac           = (angle - dir_mean)*beta
           sech          = 2.0/(exp(fac) + exp(-fac))
           spec_dir(i,j) = 0.5*beta*sech**2
        enddo
        i = 1
        do j=2,ny
           kmag    = sqrt(xk(i)**2 + yk(j)**2)
           omega = sqrt(grav*kmag)
           if(abs(xk(i)) <= small) then
             xk(i) = small
           endif
c
c ---------- get angles from 0 to 180 and -180 to 0
c
           angle = atan2(yk(j),xk(i))
           ratio = omega/omega_p
           if(ratio .gt. 0.56 .and. ratio .lt. 0.95) then
             beta = 2.61*ratio**1.3
           elseif(ratio .ge. 0.95 .and. ratio .lt. 1.6) then
             beta = 2.28/ratio**1.3
           else
             beta = 1.24
           endif
           fac           = (angle - dir_mean)*beta
           sech          = 2.0/(exp(fac) + exp(-fac))
           spec_dir(i,j) = 0.5*beta*sech**2
        enddo
        spec_dir(1,1) = 1.0
c
c --------- get cosine squared spectrum
c
      elseif(i_dir == 2) then
         call cosine_dir(xk,yk,nx,ny,spec_dir,sum_dir)
      endif
c
c ------- product, special if cosine-squared use
c         spectrum in cosine routine
c
      sum_spec2 = 0.0
      do j=1,ny
      do i=1,nx
         sum_spec2 = sum_spec2 + amp(i,j)*dkx*dky
      enddo
      enddo
c
      do j=1,ny
      do i=1,nx
         amp(i,j) = amp(i,j)*spec_dir(i,j)
      enddo
      enddo
      if(i_dir == 0) then
         sum_dir = 1.0
      endif
c
c -------- rescale the spectrum to account for directional
c          spectrum with cosine^2
c
      sum_spec = 0.0
      do j=1,ny
      do i=1,nx
         amp(i,j) = amp(i,j)/sum_dir
         sum_spec = sum_spec + amp(i,j)*dkx*dky
      enddo
      enddo
c
      if(l_root) then
         write(6,6000) sum_spec2, sum_spec, sum_dir, sum_spec*sum_dir
 6000    format(' 6000: in Donelan ',/,
     +          ' Sum omni spectrum = ',e15.6,/,
     +          ' Sum total spectrum = ',e15.6,/,
     +          ' Sum directional spectrum = ',e15.6,/,
     +          ' Sum spectrum without weighting = ',e15.6)
      endif
c
      return
      end

      subroutine erin(dkx,dky,xk,yk,nx,ny,u10,
     +                   age,freq_p,dir_mean,
     +                   i_dir,amp,spec_dir,alpha,beta_d,
     +                   l_root)
c
c -------- get amplitude of wavenumber spectrum according to erin
c          that includes directional dependence. The routine converts the
c          frequency-directional spectrum F(f,phi)
c          into a wavenumber-directional spectrum according to ocean optics book
c          and the relation F(f)df = F^*(omega) d omega ... F^*(omega) = (1/pi2)*F(f)
c
c     Inputs are :
c
c     (xk,yk) --- (kx,ky) wavenumbers
c     u10     --- wind speed at 10 m
c     age     --- wave age = cp/u10
c     freq_p  --- spectral peak in 1/s
c     alpha   --- spectral magnitude
c     beta_d  --- spectral decay
c     dir_mean -- mean direction of wave field in radians from x-axis
c
c     Output :
c
c     amp --- amplitude of spectrum at wavenumber (xk,yk)
c     u10 --- wind speed at 10 m
c     spec_dir -- directional spectrum
c
      real xk(nx), yk(ny), amp(nx,ny), spec_dir(nx,ny)
c
      data ionce, small /0, 1.0e-03/
      save grav, pi2, ionce, small
      real kmag
c
      if(ionce == 0) then
        grav  = 9.81
        pi2   = 8.0*atan(1.0)
        ionce = 1
      endif
c
      cp      = grav/(pi2*freq_p)
      u10     = cp/age
      age_i   = 1.0/age
      omega_p = pi2*freq_p
      alpha_d = grav*grav*alpha
c
      if(l_root) then
      write(6,5601) cp, u10, freq_p, omega_p, age, dir_mean,
     +              dkx, dky, nx, ny,i_dir, alpha_d, beta_d
 5601 format(' 5601 in Erin: ',/,
     +       'cp = ',e15.6,' u10 = ',e15.6,' freq_p = ',e15.6,
     +       ' omega_p = ',e15.6,/,
     +       ' age = ',e15.6,
     +       ' dir mean = ',e15.6,/,
     +       ' dkx = ',e20.10,' dky = ',e20.10,
     +       ' nx = ',i6,' ny = ',i6,/,
     +       ' i_dir = ',i5,' alpha_d = ',e20.10,' beta_d = ',e20.10)
      endif
c
c ------- alpha_d has units to make spectrum m^2/hz
c
c     alpha_d = 0.00072
c     beta_d  = 1.81
c
      tol      = 1.0e-20
      sum_spec = 0.0
      sum_dir  = 0.0
      do j=1,ny
      do i=1,nx
         amp(i,j)      = 0.0
         spec_dir(i,j) = 1.0
      enddo
      enddo
c
c -------- first get Donelan omni spectra
c
      do j=1,ny
      do i=1,nx
         kmag    = sqrt(xk(i)**2 + yk(j)**2)
         if(i==1 .and. j==1) then
           amp(i,j) = 0.0
           omega    = 0.0
           go to 999
         endif
         omega = sqrt(grav*kmag)
         freq  = omega/pi2
         fac   = exp(-beta_d*(freq_p/freq)**4)
         fac1  = 1.0/(freq**5)
c
c -------- to get F(omega) divide by pi2 F(f)df/d omega = F(omega)
c
         spec  = alpha_d*fac1*fac/pi2
c
c ------ see ocean optics to convert freq into wavenumber
c        and omni spectra to 2d spectrum
c
         amp(i,j)  = spec*grav*0.5/omega
         amp(i,j) = amp(i,j)/kmag
  999 continue
      enddo
      enddo
c
c -------- use donelan sech spectrum, sum_dir = 1
c
      r_to_d = 360.0/pi2
      if(i_dir == 1) then
        sum_dir = 1.0
        do j=2,ny
        do i=2,nx
           kmag    = sqrt(xk(i)**2 + yk(j)**2)
           omega = sqrt(grav*kmag)
           if(abs(xk(i)) <= small) then
             xk(i) = small
           endif
c
c ---------- get angles from 0 to 180 and -180 to 0
c
           angle = atan2(yk(j),xk(i))
           ratio = omega/omega_p
           if(ratio .gt. 0.56 .and. ratio .lt. 0.95) then
             beta = 2.61*ratio**1.3
           elseif(ratio .ge. 0.95 .and. ratio .lt. 1.6) then
             beta = 2.28/ratio**1.3
           else
             beta = 1.24
           endif
           fac           = (angle - dir_mean)*beta
           sech          = 2.0/(exp(fac) + exp(-fac))
           spec_dir(i,j) = 0.5*beta*sech**2
        enddo
        enddo
        j = 1
        do i=2,nx
           kmag    = sqrt(xk(i)**2 + yk(j)**2)
           omega = sqrt(grav*kmag)
           if(abs(xk(i)) <= small) then
             xk(i) = small
           endif
c
c ---------- get angles from 0 to 180 and -180 to 0
c
           angle = atan2(yk(j),xk(i))
           ratio = omega/omega_p
           if(ratio .gt. 0.56 .and. ratio .lt. 0.95) then
             beta = 2.61*ratio**1.3
           elseif(ratio .ge. 0.95 .and. ratio .lt. 1.6) then
             beta = 2.28/ratio**1.3
           else
             beta = 1.24
           endif
           fac           = (angle - dir_mean)*beta
           sech          = 2.0/(exp(fac) + exp(-fac))
           spec_dir(i,j) = 0.5*beta*sech**2
        enddo
        i = 1
        do j=2,ny
           kmag    = sqrt(xk(i)**2 + yk(j)**2)
           omega = sqrt(grav*kmag)
           if(abs(xk(i)) <= small) then
             xk(i) = small
           endif
c
c ---------- get angles from 0 to 180 and -180 to 0
c
           angle = atan2(yk(j),xk(i))
           ratio = omega/omega_p
           if(ratio .gt. 0.56 .and. ratio .lt. 0.95) then
             beta = 2.61*ratio**1.3
           elseif(ratio .ge. 0.95 .and. ratio .lt. 1.6) then
             beta = 2.28/ratio**1.3
           else
             beta = 1.24
           endif
           fac           = (angle - dir_mean)*beta
           sech          = 2.0/(exp(fac) + exp(-fac))
           spec_dir(i,j) = 0.5*beta*sech**2
        enddo
        spec_dir(1,1) = 1.0
c
c --------- get cosine squared spectrum
c
      elseif(i_dir == 2) then
         call cosine_dir(xk,yk,nx,ny,spec_dir,sum_dir)
      endif
c
c ------- product, special if cosine-squared use
c         spectrum in cosine routine
c
      sum_spec2 = 0.0
      do j=1,ny
      do i=1,nx
         sum_spec2 = sum_spec2 + amp(i,j)*dkx*dky
      enddo
      enddo
c
c ------- weight spectrum by directional spectrum
c
      do j=1,ny
      do i=1,nx
         amp(i,j) = amp(i,j)*spec_dir(i,j)
      enddo
      enddo
      if(i_dir == 0) then
         sum_dir = 1.0
      endif
c
c -------- rescale the spectrum to account for directional
c          spectrum with cosine^2
c
      sum_spec = 0.0
      do j=1,ny
      do i=1,nx
         amp(i,j) = amp(i,j)/sum_dir
         sum_spec = sum_spec + amp(i,j)*dkx*dky
      enddo
      enddo
c
      if(l_root) then
         write(6,6000) sum_spec2, sum_spec, sum_dir, sum_spec*sum_dir
 6000    format(' 6000: in Erin ',/,
     +          ' Sum omni spectrum = ',e15.6,/,
     +          ' Sum total spectrum = ',e15.6,/,
     +          ' Sum directional spectrum = ',e15.6,/,
     +          ' Sum spectrum without weighting = ',e15.6)
      endif
c
      return
      end

      subroutine erin_swell(dkx,dky,xk,yk,nx,ny,u10,
     +                   age,freq_p,dir_mean,
     +                   i_dir,amp,spec_dir)
c
c -------- get amplitude of wavenumber spectrum according to erin
c          that includes directional dependence. The routine converts the
c          frequency-directional spectrum F(f,phi)
c          into a wavenumber-directional spectrum according to ocean optics book
c          and the relation F(f)df = F^*(omega) d omega ... F^*(omega) = (1/pi2)*F(f)
c
c     Inputs are :
c
c     (xk,yk) --- (kx,ky) wavenumbers
c     u10     --- wind speed at 10 m
c     age     --- wave age = cp/u10
c     omega_p --- spectral peak in rad/s
c     dir_mean -- mean direction of wave field in radians from x-axis
c
c     Output :
c
c     amp --- amplitude of spectrum at wavenumber (xk,yk)
c     u10 --- wind speed at 10 m
c     spec_dir -- directional spectrum
c
      real xk(nx), yk(ny), amp(nx,ny), spec_dir(nx,ny)
c
      data ionce, small /0, 1.0e-03/
      save grav, pi2, ionce, small
      real kmag
c
      if(ionce .eq. 0) then
        grav  = 9.81
        pi2   = 8.0*atan(1.0)
        ionce = 1
      endif
      write(6,7801) i_dir
 7801 format('7801: i_dir = ',i5)
      d_to_r = pi2/360.0
c
      cp      = grav/(pi2*freq_p)
      u10     = cp/age
      age_i   = 1.0/age
      omega_p = pi2*freq_p
c
      write(6,5601) cp, u10, freq_p, omega_p, age, dir_mean,
     +              dkx, dky, nx, ny,i_dir
 5601 format(' 5601 in Erin: ',/,
     +       'cp = ',e15.6,' u10 = ',e15.6,' freq_p = ',e15.6,
     +       ' omega_p = ',e15.6,/,
     +       ' age = ',e15.6,
     +       ' dir mean = ',e15.6,/,
     +       ' dkx = ',e20.10,' dky = ',e20.10,
     +       ' nx = ',i6,' ny = ',i6,/,
     +       ' i_dir = ',i5)
c
c ------- alpha_d has units to make spectrum m^2/hz
c
      alpha_d = 0.0006967 ! 7.24e-06xg^2
      beta_d  = 1.7968
c
      tol      = 1.0e-20
      sum_spec = 0.0
      sum_dir  = 0.0
      do j=1,ny
      do i=1,nx
         amp(i,j)      = 0.0
         spec_dir(i,j) = 1.0
      enddo
      enddo
c
c -------- first get Erin omni spectra
c
      do j=1,ny
      do i=1,nx
         kmag    = sqrt(xk(i)**2 + yk(j)**2)
         if(i==1 .and. j==1) then
           amp(i,j) = 0.0
           omega    = 0.0
           go to 999
         endif
         omega = sqrt(grav*kmag)
         freq  = omega/pi2
         fac   = exp(-beta_d*(freq_p/freq)**4)
         fac1  = 1.0/(freq**5)
c
c -------- to get F(omega) divide by pi2 F(f)df/d omega = F(omega)
c
         spec  = alpha_d*fac1*fac/pi2
c
c ------ see ocean optics to convert radial freq into wavenumber
c        and omni spectra to 2d spectrum
c
         amp(i,j)  = spec*grav*0.5/omega
         amp(i,j) = amp(i,j)/kmag
  999 continue
      enddo
      enddo
c
c -------- get donelan sech spectrum, sum_dir = 1
c
      r_to_d = 360.0/pi2
      if(i_dir == 1) then
           f_low   = 0.035 ! lower limit of curve fit
           dir_low = d_to_r*(
     +          1.052971e+07*f_low**7
     +           -2.060508e+07*f_low**6
     +           +1.647024e+07*f_low**5
     +           -6.907428e+06*f_low**4
     +           +1.619886e+06*f_low**3
     +           -2.074429e+05*f_low**2
     +           +1.265419e+04*f_low
     +           -1.195718e+02 )
           dir_low = d_to_r*270 - dir_low ! waves move north
        sum_dir = 1.0
        do j=2,ny
        do i=2,nx
           kmag    = sqrt(xk(i)**2 + yk(j)**2)
           omega = sqrt(grav*kmag)
           if(abs(xk(i)) <= small) then
             xk(i) = small
           endif
           freq  = omega/pi2
           f     = freq
           dir_mean = d_to_r*(
     +          1.052971e+07*f**7
     +           -2.060508e+07*f**6
     +           +1.647024e+07*f**5
     +           -6.907428e+06*f**4
     +           +1.619886e+06*f**3
     +           -2.074429e+05*f**2
     +           +1.265419e+04*f
     +           -1.195718e+02)
           dir_mean = -dir_mean + d_to_r*270.0 ! waves propagate north
c
           angle = atan2(yk(j),xk(i))
           ratio = omega/omega_p
           if(ratio .gt. 0.56 .and. ratio .lt. 0.95) then
             beta = 2.61*ratio**1.3
           elseif(ratio .ge. 0.95 .and. ratio .lt. 1.6) then
             beta = 2.28/ratio**1.3
           else
             beta = 1.24
           endif
           fac           = (angle - dir_mean)*beta
           sech_fac      = 2.0/(exp(fac) + exp(-fac))
           spec_dir(i,j) = 0.5*beta*(sech_fac**2)
        enddo
        enddo
        j=1
        do i=2,nx
           kmag    = sqrt(xk(i)**2 + yk(j)**2)
           omega   = sqrt(grav*kmag)
           if(abs(xk(i)) <= small) then
             xk(i) = small
           endif
           freq  = omega/pi2
           f     = freq
           if(f <= f_low) then
              dir_mean = dir_low
           else
              dir_mean = d_to_r*(
     +          1.052971e+07*f**7
     +           -2.060508e+07*f**6
     +           +1.647024e+07*f**5
     +           -6.907428e+06*f**4
     +           +1.619886e+06*f**3
     +           -2.074429e+05*f**2
     +           +1.265419e+04*f
     +           -1.195718e+02 )
           dir_mean = -dir_mean + d_to_r*270.0
           endif
           angle = atan2(yk(j),xk(i))
           ratio = omega/omega_p
           if(ratio .gt. 0.56 .and. ratio .lt. 0.95) then
             beta = 2.61*ratio**1.3
           elseif(ratio .ge. 0.95 .and. ratio .lt. 1.6) then
             beta = 2.28/ratio**1.3
           else
             beta = 1.24
           endif
           fac           = (angle - dir_mean)*beta
           sech_fac      = 2.0/(exp(fac) + exp(-fac))
           spec_dir(i,j) = 0.5*beta*(sech_fac**2)
        enddo
        i=1
        do j=2,ny
           kmag    = sqrt(xk(i)**2 + yk(j)**2)
           omega   = sqrt(grav*kmag)
           if(abs(xk(i)) <= small) then
             xk(i) = small
           endif
           freq  = omega/pi2
           f     = freq
           if(f <= f_low) then
              dir_mean = dir_low
           else
              dir_mean = d_to_r*(
     +          1.052971e+07*f**7
     +           -2.060508e+07*f**6
     +           +1.647024e+07*f**5
     +           -6.907428e+06*f**4
     +           +1.619886e+06*f**3
     +           -2.074429e+05*f**2
     +           +1.265419e+04*f
     +           -1.195718e+02 )
           dir_mean = -dir_mean + d_to_r*270.0
           endif
           angle = atan2(yk(j),xk(i))
           ratio = omega/omega_p
           if(ratio .gt. 0.56 .and. ratio .lt. 0.95) then
             beta = 2.61*ratio**1.3
           elseif(ratio .ge. 0.95 .and. ratio .lt. 1.6) then
             beta = 2.28/ratio**1.3
           else
             beta = 1.24
           endif
           fac           = (angle - dir_mean)*beta
           sech_fac      = 2.0/(exp(fac) + exp(-fac))
           spec_dir(i,j) = 0.5*beta*(sech_fac**2)
        enddo
        i = 1
        j = 1
        spec_dir(i,j) = 1.0
c
c --------- get cosine squared spectrum
c
      elseif(i_dir == 2) then
         call cosine_dir(xk,yk,nx,ny,spec_dir,sum_dir)
      endif
c
c ------- product, special if cosine-squared use
c         spectrum in cosine routine
c
      sum_spec2 = 0.0
      do j=1,ny
      do i=1,nx
         sum_spec2 = sum_spec2 + amp(i,j)*dkx*dky
      enddo
      enddo
c
c ------- weight spectrum by directional spectrum
c
      do j=1,ny
      do i=1,nx
         amp(i,j) = amp(i,j)*spec_dir(i,j)
      enddo
      enddo
      if(i_dir == 0) then
         sum_dir = 1.0
      endif
c
c -------- rescale the spectrum to account for directional
c          spectrum with cosine^2, or sech sum_dir = 1
c
      sum_spec = 0.0
      do j=1,ny
      do i=1,nx
         amp(i,j) = amp(i,j)/sum_dir
         sum_spec = sum_spec + amp(i,j)*dkx*dky
      enddo
      enddo
c
      write(6,6000) sum_spec2, sum_spec, sum_dir, sum_spec*sum_dir
 6000 format(' 6000: in Erin ',/,
     +       ' Sum omni spectrum = ',e15.6,/,
     +       ' Sum total spectrum = ',e15.6,/,
     +       ' Sum directional spectrum = ',e15.6,/,
     +       ' Sum spectrum without weighting = ',e15.6)
c
      return
      end

      subroutine cosine_dir(xk,yk,nx,ny,spec_dir,sum_dir)
c
c -------- create a cosine squared directional spectrum
c
      parameter (n_phi = 256)
      real phi(n_phi), dir_phi(n_phi),
     +     xk(nx), yk(ny), spec_dir(nx,ny)
      integer s_fac
      data ionce, s_fac, small /0,7, 1.0e-03/
c
      pi2 = 8.0*atan(1.0)
c
      del_phi = pi2/float(n_phi)
      do i=1,n_phi
         phi(i)     = float(i-1)*del_phi - pi2*0.5
         dir_phi(i) = cos(phi(i)/2.0)**(2*s_fac)
      enddo
      write(6,6701) (phi(i), dir_phi(i),i=1,n_phi)
 6701 format('6701: phi ',5x,' dir_phi ',/,(2e20.10))
      sum_dir = 0.0
      do i=2,n_phi
         sum_dir = sum_dir + del_phi*0.5*(dir_phi(i) + dir_phi(i-1))
      enddo
      write(6,4000) sum_dir
 4000 format('4000: sr cosine, sum = ',e15.6)
      write(6,4001) nx,ny
 4001 format('4001: nx = ',i5,' ny = ',i5)
c
c ------- get spectrum in terms of (xk,yk)
c
      r_to_d = 360.0/pi2
      do j=2,ny
      do i=2,nx
         if(abs(xk(i)) <= small) then
           xk(i) = small
         endif
c
c ------- angles from 0 to 180 and -180 to 0
c
         angle = atan2(yk(j),xk(i))
         spec_dir(i,j) = cos(angle/2.0)**(2*s_fac)
        enddo
      enddo
      j = 1
      do i=2,nx
         if(abs(xk(i)) <= small) then
           xk(i) = small
         endif
         angle = atan2(yk(j),xk(i))
         spec_dir(i,j) = cos(angle/2.0)**(2*s_fac)
      enddo
      i = 1
      do j=2,ny
         if(abs(xk(i)) <= small) then
           xk(i) = small
         endif
         angle = atan2(yk(j),xk(i))
         spec_dir(i,j) = cos(angle/2.0)**(2*s_fac)
      enddo
      spec_dir(1,1) = 0.0
c
c -------- rescale directional spectrum to get 1
c
c     do j=1,ny
c     do i=1,nx
c        spec_dir(i,j) = spec_dir(i,j)/sum_dir
c     enddo
c     enddo
c
      return
      end

      subroutine surf_setup_tank
c
c ------- basic parameters of wavy surface from lab experiments
c
      use pars
      use fields
      use fftwk
      use con_data
      use con_stats
      use wavy_pars
      use tank_pars
c
      real xx(nx_tank), zz_tank(nx_tank), us(nx_tank), ws(nx_tank),
     +     y2(nx_tank), u2(nx_tank), w2(nx_tank), xles(nnx)

c
c --------- allocate surface arrays
c
      allocate(z_tank(nnx), u_tank(nnx), w_tank(nnx),
     +         z_tank_f(nnx), u_tank_f(nnx), w_tank_f(nnx),
     +         z_tank_i(nnx), u_tank_i(nnx), w_tank_i(nnx),
     +         hdot_i(nnx), hx_i(nnx))
c
      i_tank = 1
      lut    = 89
      close(lut)
      if(i_tank == 1) then     ! no breaking case
         open(lut,file='./les_tank_nobreak.dat')
         npts_t  = 1485
         wave_l  = 0.232780E+02*0.01
         c_speed = 0.602861E+00
         wave_k  = pi2/wave_l
         ustar_tank = 0.381 ! from table 2 of banner 1990
      elseif(i_tank == 2) then ! breaking case
         open(lut,file='./les_tank_break.dat')
         npts_t  = 1485
         wave_l  = 0.235351E+02*0.01
         c_speed = 0.606335E+00
         wave_k  = pi2/wave_l
         ustar_tank = 0.4928 ! from table 2 of banner 1990
      elseif(i_tank == 3) then     ! mono wave case
         open(lut,file='./les_tank_mono.dat')
         npts_t  = 1500
         wave_l  = 0.232780
         c_speed = 0.602861E+00
         wave_k  = pi2/wave_l
         ustar_tank = 0.381 ! from table 2 of banner 1990
      elseif(i_tank == 6) then     ! mono wave case with no drift
         open(lut,file='./les_tank_mono_3.dat')
         npts_t  = 1500
         wave_l  = 0.232780E+02*0.01
         c_speed = 0.602861E+00
         wave_k  = pi2/wave_l
         ustar_tank = 0.381 ! from table 2 of banner 1990
      elseif(i_tank == 7) then     ! no breaking case with drift = 0
         open(lut,file='./les_tank_nobreak_orb.dat')
         npts_t  = 1485
         wave_l  = 0.232780E+02*0.01
         c_speed = 0.602861E+00
         wave_k  = pi2/wave_l
         ustar_tank = 0.381 ! from table 2 of banner 1990
      elseif(i_tank == 8) then     ! mono wave case ak = 0.1 with no drift
         open(lut,file='./les_tank_mono_4.dat')
         npts_t  = 1500
         wave_l  = 0.232780E+02*0.01
         c_speed = 0.602861E+00
         wave_k  = pi2/wave_l
         ustar_tank = 0.381 ! from table 2 of banner 1990
      elseif(i_tank == 9) then ! breaking case with no drift
         open(lut,file='./les_tank_break_nodrift.dat')
         npts_t  = 1485
         wave_l  = 0.235351E+02*0.01
         c_speed = 0.606335E+00
         wave_k  = pi2/wave_l
         ustar_tank = 0.4928 ! from table 2 of banner 1990
      endif
c
      do i=1,4
         read(lut,'(a1)') idum
      enddo
      do i=1,npts_t
         read(lut,*) xx(i), zz_tank(i), us(i), ws(i)
      enddo
c
c ---------- change lengths to m from cm and make dimensionless by
c            wavelength
c
      do i=1,npts_t
         xx(i)      = xx(i)*0.01/wave_l
         zz_tank(i) = zz_tank(i)*0.01/wave_l
         us(i)      = us(i)/ustar_tank
         ws(i)      = ws(i)/ustar_tank
      enddo
c
      c_speed = c_speed/ustar_tank
      wave_l  = 1.0
      wave_k  = pi2
c
      if(l_debug) write(nprt,1001) (i,xx(i), zz_tank(i),us(i),ws(i),
     +                  i=1,nnx)
 1001 format(' 1001: tank ',/,
     +       ' i ',5x,' xx ',5x,' zz ',5x,' us ',5x,
     +       ' ws ',/,(i5,4e15.6))
c
c ---------- fit a spline to the data
c
      yp1 = 2.0e+30
      ypn = yp1
      call spline(xx,zz_tank,npts_t,yp1,ypn,y2)
      call spline(xx,us,npts_t,yp1,ypn,u2)
      call spline(xx,ws,npts_t,yp1,ypn,w2)
c
c ---------- interpolate into the spline function at les points
c
      ddx = xl/float(nnx)
      do i=1,nnx
         xles(i) = float(i-1)*ddx
         call splint(xx,zz_tank,y2,npts_t,xles(i),z_tank(i))
         call splint(xx,us,u2,npts_t,xles(i),u_tank(i))
         call splint(xx,ws,w2,npts_t,xles(i),w_tank(i))
      enddo
c
c     write(nprt,4002) (xx(i),zz_tank(i),i=1,npts_t)
c4002 format(' xx ',5x,' zz tank ',/,(2e15.6))
c     write(nprt,4004) (xx(i),ws(i),i=1,npts_t)
c4004 format(' xx ',5x,' ws tank ',/,(2e15.6))
c     write(nprt,4003) (xles(i), z_tank(i),i=1,nnx)
c4003 format(' xles ',5x,' zz les ',/,(2e15.6))
c     write(nprt,4005) (xles(i), w_tank(i),i=1,nnx)
c4005 format(' xles ',5x,' w les ',/,(2e15.6))
c
      sum = 0.0
      do i=1,nnx
         sum = sum + z_tank(i)
      enddo
      sum = sum/float(nnx)
      do i=1,nnx
         z_tank(i) = z_tank(i) - sum
      enddo
c
c --------- force mean w = 0 from the data
c
      sum_w = 0.0
      do i=1,nnx
         sum_w = sum_w + w_tank(i)
      enddo
      sum_w = sum_w/float(nnx)
      do i=1,nnx
         w_tank(i) = w_tank(i) - sum_w
      enddo
c
      if(l_debug) write(nprt,4001) sum, sum_w
 4001 format(' Mean wave height = ',e15.6,' sum w = ',e15.6)
c
c --------- get fourier coefficients at t = 0
c           to use in building shape at t > 0
c
      fnx = 1.0/float(nnx)
      do i=1,nnx
         z_tank_f(i) = z_tank(i)*fnx
         u_tank_f(i) = u_tank(i)*fnx
         w_tank_f(i) = w_tank(i)*fnx
      enddo
      call rfftf(nnx,z_tank_f(1),trigx(1,1))
      call rfftf(nnx,u_tank_f(1),trigx(1,1))
      call rfftf(nnx,w_tank_f(1),trigx(1,1))
c
c ------ dealias the inputs to match the grid resolution
c        careful with the indices, match fftpack order
c
      ix_cut   = 2*int(float(nnx)/3.) + 2
c     ix_cut   = 44
c
      do i=ix_cut,nnx
         z_tank_f(i) = 0.0
         u_tank_f(i) = 0.0
         w_tank_f(i) = 0.0
      enddo
c
c ------ DEBUG
c
c     do i=1,nnx
c        z_tank_i(i) = z_tank(i)
c        u_tank_i(i) = u_tank(i)
c        w_tank_i(i) = w_tank(i)
c     enddo
c
      return
      end

      subroutine get_surf(t_bndy)
c
c ------- generate new surface at t = t_bndy
c         allow for time varying amplitude to smoothly add wave
c         spectrum from a restart. wave shape is given by
c         ocean optics web book https://www.oceanopticsbook.info
c
      use pars
      use fields
      use fftwk
      use fftw_wrk
      use con_data
      use con_stats
      use wavy_pars
      real zo_p(4)
      include 'mpif.h'
      integer istatus(mpi_status_size)
c
c ------------ for doing restart with gradually growing bumps
c              specify initial and end times to blend over
c
      t1_st  = wave_ramp_delay
c
c     t1_st  = 100000.0 ! to make surface always flat for initialization
c
      t1_en  = t1_st + wave_ramp_duration
c
      b_rate = 1.0/(t1_en - t1_st)
c
c --------- for debug turn on waves right away
c
      if(t_bndy .lt. t1_st) then
         ampl_fac  = 0.0
         ampl_rate = 0.0
      elseif(t_bndy .ge. t1_st .and. t_bndy .lt. t1_en) then
         ampl_fac  = amax1((b_rate*(t_bndy - t1_st)),0.0)
         ampl_rate = b_rate
      elseif(t_bndy .ge. t1_en) then
         ampl_fac  = 1.0
         ampl_rate = 0.0
      endif
c
         if(l_debug) write(nprt,3201) t1_st, t1_en, t_bndy, ampl_fac,
     +              ampl_rate
 3201    format('3201: t1_st = ',e15.6,' t1_en = ',e15.6,
     +       ' t_bndy = ',e15.6,' ampl_fac = ',e15.6,
     +       ' ampl_rate = ',e15.6)
c
      nx2 = 2*nnx
c
c ---------- make wave shape in fourier space
c            using recipe in oceanoptics web book
c
      do j=1,nny
      do i=1,nnx
         z_hat(1,i,j)  = 0.0
         z_hat(2,i,j)  = 0.0
      enddo
      enddo
      do j=2,nny
      do i=2,nnx
         mmy          = nny+2-j
         mmx          = nnx+2-i
         comg         = cos(omega(i,j)*t_bndy)
         somg         = sin(omega(i,j)*t_bndy)
         zo_p(1)      = ran_amp(1,i,j)*eta0(i,j)
         zo_p(2)      = ran_amp(2,i,j)*eta0(i,j)
         zo_p(3)      = ran_amp(1,mmx,mmy)*eta0(mmx,mmy)
         zo_p(4)      = ran_amp(2,mmx,mmy)*eta0(mmx,mmy)
c
         z_hat(1,i,j) = (zo_p(1) + zo_p(3))*comg +
     +                  (zo_p(2) + zo_p(4))*somg
         z_hat(2,i,j) = (zo_p(3) - zo_p(1))*somg +
     +                  (zo_p(2) - zo_p(4))*comg
      enddo
      enddo
      i = 1
      do j=2,nny
         mmy          = nny+2-j
         comg         = cos(omega(i,j)*t_bndy)
         somg         = sin(omega(i,j)*t_bndy)
         zo_p(1)      = ran_amp(1,i,j)*eta0(i,j)
         zo_p(2)      = ran_amp(2,i,j)*eta0(i,j)
         zo_p(3)      = ran_amp(1,i,mmy)*eta0(i,mmy)
         zo_p(4)      = ran_amp(2,i,mmy)*eta0(i,mmy)
c
         z_hat(1,i,j) = (zo_p(1) + zo_p(3))*comg +
     +                  (zo_p(2) + zo_p(4))*somg
         z_hat(2,i,j) = (zo_p(3) - zo_p(1))*somg +
     +                  (zo_p(2) - zo_p(4))*comg
      enddo
      j = 1
      do i=2,nnx
         mmx          = nnx+2-i
         comg         = cos(omega(i,j)*t_bndy)
         somg         = sin(omega(i,j)*t_bndy)
         zo_p(1)      = ran_amp(1,i,j)*eta0(i,j)
         zo_p(2)      = ran_amp(2,i,j)*eta0(i,j)
         zo_p(3)      = ran_amp(1,mmx,j)*eta0(mmx,j)
         zo_p(4)      = ran_amp(2,mmx,j)*eta0(mmx,j)
c
         z_hat(1,i,j) = (zo_p(1) + zo_p(3))*comg +
     +                  (zo_p(2) + zo_p(4))*somg
         z_hat(2,i,j) = (zo_p(3) - zo_p(1))*somg +
     +                  (zo_p(2) - zo_p(4))*comg
      enddo
      j = 1
      i = 1
      z_hat(1,i,j)  = 0.0
      z_hat(2,i,j)  = 0.0
c
c -------- get the physical surface
c
      call fft2d_cmplx_mpi(z_hat(1,1,iys),eta_wrk(1,i2xs),trigcx,trigc,
     +           nnx,nx2,nny,i2xs,i2xe,i2x_s,i2x_e,iys,iye,iy_s,iy_e,
     +           1,1,myid,ncpu_s,numprocs)
      do j=iys,iye
      do i=1,nnx
         bndy(i,j)  = z_hat(1,i,j)*ampl_fac
      enddo
      enddo
c
c -------- get variance of surface
c
      sumb = 0.0
      do j=iys,iye
      do i=1,nnx
         sumb = sumb + bndy(i,j)
      enddo
      enddo
      sumb = sumb*fnxy
      call mpi_sum_xy(sumb,myid,iss,ise,1)
      do j=iys,iye
      do i=1,nnx
         bndy(i,j) = bndy(i,j) - sumb
      enddo
      enddo
c
      varb = 0.0
      do j=iys,iye
      do i=1,nnx
         varb = varb + bndy(i,j)**2
      enddo
      enddo
      varb = varb*fnxy
      call mpi_sum_xy(varb,myid,iss,ise,1)
c
        if(l_debug) write(nprt,8102) sumb, varb
 8102   format(' 8102: sum bndy = ',e15.6,' variance bndy = ',e15.6)
c
      return
      end

      subroutine get_orbit
c
c ------- generate orbital velocities at t = t_bndy
c         get the orbital velocity of the wave (eq 7)
c         in grue etal orbital velocity in spatial wave elevation
c         measurement: nonlinear computation and approximation
c         27th Int. conf. in offshore mechanics
c         use storage of fft2d_mpi for wavenumbers
c
      use pars
      use fields
      use fftwk
      use fftw_wrk
      use con_data
      use con_stats
      use wavy_pars
      real bndyx(nnx,iys:iye), bndyy(nnx,iys:iye,1)
      include 'mpif.h'
      integer istatus(mpi_status_size)
c
      do j=iys,iye
      do i=1,nnx
         bndyx(i,j)     = bndy(i,j)
         bndyy(i,j,1)   = bndy(i,j)
      enddo
      enddo
c
      call xderivp(bndyx(1,iys),trigx(1,1),xk(1),nnx,iys,iye)
      call yd_mpi(bndyy(1,iys,1),trigx(1,2),yk(1),
     +            nnx,nny,ixs,ixe,ix_s,ix_e,
     +            iys,iye,iy_s,iy_e,1,1,myid,ncpu_s,numprocs)
c
c --------- get hdot from the grid movement in grid_speed
c
      sum = 0.0
      do j=iys,iye
      do i=1,nnx
         sum = sum + hdot_t(i,j,2)
      enddo
      enddo
      sum = sum*fnxy
      call mpi_sum_xy(sum,myid,iss,ise,1)
      do j=iys,iye
      do i=1,nnx
         hdot_t(i,j,2) = hdot_t(i,j,2) - sum
         s_wrk(i,j,1)  = hdot_t(i,j,2)
      enddo
      enddo
c
c ----------- get coefficients of hdot store them in v_wrk
c
      call fft2d_mpi(s_wrk(1,iys,1),v_wrk(1,jxs,1),trigx(1,1),trigc,
     +           nnx,nny,jxs,jxe,jx_s,jx_e,iys,iye,iy_s,iy_e,
     +           1,1,myid,ncpu_s,numprocs,-2)
c
c ---------- divide by 1/k, multiply by (kx, ky) to get derivatives
c            careful with order of coefficients from fft2d
c            setup calculation for u_o, v_o
c
      do i=jxs,jxe,2
         ii = i/2 + 1
         do j=1,nny
            save_a         =  v_wrk(j,i,1)
            save_b         =  v_wrk(j,i+1,1)
            v_wrk(j,i,1)   = -kmag_i(j,ii)*xkn(ii)*save_b
            v_wrk(j,i+1,1) =  kmag_i(j,ii)*xkn(ii)*save_a
            v_wrk(j,i,2)   = -kmag_i(j,ii)*ykn(j)*save_b
            v_wrk(j,i+1,2) =  kmag_i(j,ii)*ykn(j)*save_a
         enddo
      enddo
c
c --------- get intermediate velocities
c
      call fft2d_mpi(s_wrk(1,iys,1),v_wrk(1,jxs,1),trigx(1,1),trigc,
     +           nnx,nny,jxs,jxe,jx_s,jx_e,iys,iye,iy_s,iy_e,
     +           1,2,myid,ncpu_s,numprocs,2)
c
c --------  build u_o, v_o using semi-linear rule
c
      do j=iys,iye
      do i=1,nnx
         fac          = (hdot_t(i,j,2) + bndyx(i,j)*s_wrk(i,j,1) +
     +                  bndyy(i,j,1)*s_wrk(i,j,2))/
     +                  (1.0 + bndyx(i,j)**2 + bndyy(i,j,1)**2)
         u_orbit(i,j) = s_wrk(i,j,1) - fac*bndyx(i,j)
         v_orbit(i,j) = s_wrk(i,j,2) - fac*bndyy(i,j,1)
      enddo
      enddo
c
c --------- for debug set orbital velocities = 0
c
c     do j=iys,iye
c     do i=1,nnx
c        u_orbit(i,j) = 0.0
c        v_orbit(i,j) = 0.0
c        w_orbit(i,j) = 0.0
c     enddo
c     enddo
c
c --------  w_o = hdot +  u_o*h_x + v_o*h_y
c
      do j=iys,iye
      do i=1,nnx
         w_orbit(i,j) = hdot_t(i,j,2) + u_orbit(i,j)*bndyx(i,j) +
     +                  v_orbit(i,j)*bndyy(i,j,1)
      enddo
      enddo
c
c ----------- make sure mean of w_orbit = 0
c
      sum_w = 0.0
      do j=iys,iye
      do i=1,nnx
         sum_w = sum_w + w_orbit(i,j)
      enddo
      enddo
      sum_w = sum_w*fnxy
      call mpi_sum_xy(sum_w,myid,iss,ise,1)
c
      do j=iys,iye
      do i=1,nnx
         w_orbit(i,j) = w_orbit(i,j) - sum_w
      enddo
      enddo
c
c     j = iys
c     write(nprt,8002) t_bndy
c8002 format(' 8002: t bndy = ',e15.6)
c     write(nprt,8001) (i,bndy(i,j),u_orbit(i,j),v_orbit(i,j),
c    +                  w_orbit(i,j),hdot(i,j),i=1,nnx)
c8001 format(' 8001: get surf',/,
c    +       ' i ',5x,' bndy ',5x,' u orb',5x,' v orb',5x,
c    +       ' w orb ',5x,' hdot',/,
c    +       (i5,5e15.6))
c
      return
      end

      subroutine get_surf_tank(t_bndy)
c
c ------- generate new surface at t = t_bndy
c         for the laboratory wave. Assume the shape moves
c         with uniform phase speed. Build w_o and hdot so
c         that they satisfy the inputs for u_o and h
c         with fix sr. hx_deriv
c
      use pars
      use fields
      use fftwk
      use con_data
      use con_stats
      use wavy_pars
      use tank_pars
c
c ------------ for doing restart with gradually growing bumps
c              specify initial and end times to blend over
c              more aggressive strategy to trigger turbulence
c
c     t1_st  = 0.85340788E+01 + 0.01 ! time from volume ub1020
c
      t1_st  =  0.01 ! time relative to t_zero set by i_move_step
c
c     t1_st  = 100000.0 ! to make surface always flat for initialization
c
      t1_en  = t1_st + 0.25
      b_rate = 1.0/(t1_en - t1_st)
c
c --------- for debug turn on waves right away
c
      if(t_bndy .lt. t1_st) then
         ampl_fac  = 0.0
         ampl_rate = 0.0
      elseif(t_bndy .ge. t1_st .and. t_bndy .lt. t1_en) then
         ampl_fac  = amax1((b_rate*(t_bndy - t1_st)),0.0)
         ampl_rate = b_rate
      elseif(t_bndy .ge. t1_en) then
         ampl_fac  = 1.0
         ampl_rate = 0.0
      endif
c
c ------------ get (u,w) components of surface velocity and wave
c              height. Make h, hdot, uo, wo match
c
      dist = -c_speed*t_bndy
c     dist = 0.0
      call gal_interp(u_tank_f,trigx(1,1),nnx,xkn,dist,u_tank_i)
      call gal_interp(z_tank_f,trigx(1,1),nnx,xkn,dist,z_tank_i)
      call hdot_interp(z_tank_f,trigx(1,1),nnx,xkn,dist,c_speed,hdot_i)
      call hx_deriv(z_tank_i,trigx(1,1),xkn,nnx,hx_i)
c
c     write(nprt,1012) c_speed, t_bndy
c1012 format(' 1012: tank s_speed = ',e15.6,' t_bndy = ',e15.6)
c
      sum   = 0.0
      sum_w = 0.0
      do i=1,nnx
         sum = sum + z_tank_i(i)
      enddo
      sum = sum/float(nnx)
c     write(nprt,1013) sum
c1013 format(' 1013: tank sum z = ',e15.6)
c
c     ampl_fac = 1.0
      do j=iys,iye
      do i=1,nnx
         u_orbit(i,j) = u_tank_i(i)*ampl_fac
         v_orbit(i,j) = 0.0
         bndy(i,j)    = z_tank_i(i)*ampl_fac
      enddo
      enddo
c
c     j = iys
c     write(nprt,7001) (i, bndy(i,j),u_orbit(i,j),w_orbit(i,j),i=1,nnx)
c7001 format(' 7001 debug ',/,' i',5x,' bndy ',5x,' u orbit',
c    +       5x,' w orbit',/,(i5,3e15.6))
c
c -------- get variance of surface
c
      sumb = 0.0
      do j=iys,iye
      do i=1,nnx
         sumb = sumb + bndy(i,j)
      enddo
      enddo
      sumb = sumb*fnxy
      call mpi_sum_xy(sumb,myid,iss,ise,1)
c
      varb = 0.0
      do j=iys,iye
      do i=1,nnx
         varb = varb + (bndy(i,j) - sumb)**2
      enddo
      enddo
      varb = varb*fnxy
      call mpi_sum_xy(varb,myid,iss,ise,1)
c     write(6,8102) sumb, varb
c8102 format(' 8102: sum bndy = ',e15.6,' variance bndy = ',e15.6)
c
c -------- use w_o = hdot + u_o*h_x + v_o*h_y
c
      do j=iys,iye
      do i=1,nnx
         hdot(i,j)    = hdot_i(i)*ampl_fac
         w_orbit(i,j) = hdot(i,j) + u_orbit(i,j)*hx_i(i)*ampl_fac
      enddo
      enddo
c
c ----------- make sure mean of w_orbit = 0
c
      sum_w = 0.0
      do j=iys,iye
      do i=1,nnx
         sum_w = sum_w + w_orbit(i,j)
      enddo
      enddo
      sum_w = sum_w*fnxy
      call mpi_sum_xy(sum_w,myid,iss,ise,1)
c
      do j=iys,iye
      do i=1,nnx
         w_orbit(i,j)    = w_orbit(i,j) - sum_w
      enddo
      enddo
c
c     j = iys
c     write(nprt,8002) t_bndy
c8002 format(' t bndy = ',e15.6)
c     write(nprt,8001) (i,bndy(i,j),u_orbit(i,j),w_orbit(i,j),i=1,nnx)
c8001 format(' 8001 get surf',/,
c    +       ' i ',5x,' bndy ',5x,' u orb',5x,' w orb ',/,
c    +       (i5,3e15.6))
c
      return
      end

      subroutine l_bndy(t_bndy)
c
c ---------- build the shape of the lower boundary
c            and compute its speed of movement
c            at time t_bndy
c
      use pars
      use fields
      use con_data
      use con_stats
c
c -------- pick boundary shape
c
      ikase = 1 ! wavy bottom with 2 waves
      ikase = 4 ! 3-D hill
      ikase = 2 ! monochromatic wave
      ikase = 6 ! propagating monochromatic wave plus cross swell
      ikase = 7 ! stationary monochromatic wave , ak = 0.5
      ikase = 3 ! 2-D hill
      ikase = 5 ! propagating monochromatic wave
c
      if(ikase .eq. 1) then ! multiple waves
c
         wave = xl/4.0
         fac  = pi2/wave
         ak   = 0.1
         ampl = ak*wave/pi2
         wave2 = xl/8.0
         fac2  = pi2/wave2
         ak2   = 0.01
         ampl2 = ak2*wave2/pi2
         phase = 0.0
         do j=iys,iye
         do i=1,nnx
            bndy(i,j) = ampl*cos(fac*xgrid(i) + phase) +
     +                  ampl2*sin(fac2*xgrid(i))
            hdot(i,j) = 0.0
            u_orbit(i,j) = 0.0
            v_orbit(i,j) = 0.0
         enddo
         enddo
c
      else if(ikase .eq. 2) then ! monochromatic wave
c
         wave = xl/4.0
         fac  = pi2/wave
         ak   = 0.1
         ampl = ak*wave/pi2
         do j=iys,iye
         do i=1,nnx
            bndy(i,j) = ampl*cos(fac*xgrid(i))
            hdot(i,j) = 0.0
            u_orbit(i,j) = 0.0
            v_orbit(i,j) = 0.0
         enddo
         enddo
c
      elseif(ikase .eq. 3) then ! 2-D hill
c
         a      = 25.0
         xcntr  = 0.5*xl
         hill_l = 67.0
c
         a      = 25.0
         hill_l = 67.0
c
c --------- flat hill for generating wt flow
c
c        a      = 0.0
c
         do j=iys,iye
         do i=1,nnx
            if(xgrid(i) .ge. (xcntr - 2.0*hill_l) .and.
     +         xgrid(i) .le. (xcntr + 2.0*hill_l)) then
              x_temp    = xgrid(i) - xcntr
              bndy(i,j) = a*(1.0 + cos(pi2*x_temp/(4.0*hill_l)))
            else
              bndy(i,j) = 0.0
            endif
            hdot(i,j) = 0.0
            u_orbit(i,j) = 0.0
            v_orbit(i,j) = 0.0
         enddo
         enddo
c
      elseif(ikase .eq. 4) then ! 3-D hill
c
         xo    = xl/2.0
         yo    = yl/2.0
         ampl  = 60.000
         rlen  = 1000.0
         do j=iys,iye
         do i=1,nnx
            rad = sqrt((xgrid(i)-xo)**2 + (ygrid(j)-yo)**2)
            if(rad .le. rlen*0.5) then
               bndy(i,j) = ampl*(1.0 + cos(pi2*rad/rlen))
            else
               bndy(i,j) = 0.0
            endif
            hdot(i,j) = 0.0
            u_orbit(i,j) = 0.0
            v_orbit(i,j) = 0.0
         enddo
         enddo
c
      else if(ikase .eq. 5) then ! propagating monochromatic wave
c
         wave_l  = xl/12.0
         wave_k  = pi2/wave_l
         ak      = 0.1
         ampl    = ak*wave_l/pi2
         c_speed = sqrt(grav/wave_k)
c
c ---------- for start set ampl = 0
c
c        ampl = 0.0
c
c ---------- get Cartesian orbital velocities
c
         f_rad = sqrt(grav*sqrt(wave_k**2))
         con_u = grav*wave_k/f_rad
         do j=iys,iye
         do i=1,nnx
            bndy(i,j) = ampl*cos(wave_k*(xgrid(i) - c_speed*t_bndy))
            hdot(i,j) = ampl*wave_k*c_speed*
     +                    sin(wave_k*(xgrid(i) - c_speed*t_bndy))
            u_orbit(i,j) = bndy(i,j)*con_u
            v_orbit(i,j) = 0.0
         enddo
         enddo
c
      else if(ikase .eq. 6) then ! propagating monochromatic wave
                                 ! long wave moving vertically
c
         wave_l  = xl/12.0
         wave_k  = pi2/wave_l
         ak      = 0.1
         ampl    = ak*wave_l/pi2
         c_speed = sqrt(grav/wave_k)
c
         wave_l2 = xl/6.0
         wave_k2 = pi2/wave_l2
         ak2     = 0.025
         ampl2   = ak2*wave_l2/pi2
         c_spd2  = sqrt(grav/wave_k2)
         do j=iys,iye
         do i=1,nnx
            bndy(i,j) = ampl*cos(wave_k*(xgrid(i) - c_speed*t_bndy))
            hdot(i,j) = ampl*wave_k*c_speed*
     +                    sin(wave_k*(xgrid(i) - c_speed*t_bndy))
            bndy2     = ampl2*cos(wave_k2*(ygrid(j) - c_spd2*t_bndy))
            bndy(i,j) = bndy2 + bndy(i,j)
         enddo
         enddo
c
c ---------- get Cartesian orbital velocities
c
         f_rad = sqrt(grav*sqrt(wave_k**2 + wave_k2**2))
         con_u = grav*wave_k/f_rad
         con_v = grav*wave_k2/f_rad
         do j=iys,iye
         do i=1,nnx
            u_orbit(i,j) = bndy(i,j)*con_u
            v_orbit(i,j) = bndy(i,j)*con_v
         enddo
         enddo
c
c        i = nnx/4
c        j = (iys + iye)/2
c        write(nprt,3101) wave_l, c_speed, bndy(i,j),hdot(i,j)
c3101    format(' 3101 bndy ',/,
c    +   ' wave l = ',e15.6,' c = ',e15.6,
c    +   ' bndy = ',e15.6,' hdot = ',e15.6)
c
      else if(ikase .eq. 7) then ! stationary monochromatic wave
                                 ! long wave moving vertically
c
         wave_l  = xl/2.0
         wave_k  = pi2/wave_l
         ak      = 0.5
c
c -------- make it flat
c
         ak      = 0.0
         ampl    = ak*wave_l/pi2
         c_speed = sqrt(grav/wave_k)
         c_speed = 0.0
c
         do j=iys,iye
         do i=1,nnx
            bndy(i,j) = ampl*cos(wave_k*(xgrid(i)))
            hdot(i,j) = 0.0
         enddo
         enddo
c
c ---------- get Cartesian orbital velocities
c
         f_rad = sqrt(grav*sqrt(wave_k**2))
         con_u = grav*wave_k/f_rad
         con_u = 0.0
         do j=iys,iye
         do i=1,nnx
            u_orbit(i,j) = 0.0
            v_orbit(i,j) = 0.0
         enddo
         enddo
c
c        i = nnx/4
c        j = (iys + iye)/2
c        write(nprt,3101) wave_l, c_speed, bndy(i,j),hdot(i,j)
c3101    format(' 3101 bndy ',/,
c    +   ' wave l = ',e15.6,' c = ',e15.6,
c    +   ' bndy = ',e15.6,' hdot = ',e15.6)
c
c
      endif
c
c     j = iys
c     write(nprt,5001) (i,bndy(i,j),i=1,nnx)
c5001 format(' i ',5x,' bndy ',/,(i5,e15.6))
c
      return
      end
