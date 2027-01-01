c ----------------------------------------------------------------------
      module pars
c ----------------------------------------------------------------------
      integer :: iti = 0, itmax = 1000, imean = 5,
     +           ismlt = 0, ifree = 2, isfc = 0, iradup = 0,
     +           iupwnd = 1, iskew = 1, ibuoy = 1, ifilt = 0,
     +           itcut = 1, isubs = 0, ibrcl = 0, i_move_step = -1,
     +           method = 3, idebug = 0, iz_space = 5, ivis0 = 0,
     +           ifix_dt = 0, new_vis = -1, iflat = 0,
     +           i_spec = 2, lpbc = 2, k_stab = -1, no_pgrad = 1,
     +           i_fft = 1, i_dir = 1, i_sponge = 1,
     +           wave_seed = 1, wave_cutoff_divisor = 3
      integer, parameter :: iocean = 0, i3d_surf = 1, k8 = 8
      integer, parameter :: mabl_case = 1, surface_layer_case = 2
      integer :: icase = mabl_case
      character(len=32) :: pressure_preconditioner = 'g33_mean'
      integer :: ibuoy_moist = 1
      real :: tmax = 0.0, itape = 100.0, ihst = 0.5, iviz = 2.5,
     +        checkpoint_start_time = 0.0, history_start_time = 0.0,
     +        viz_start_time = 0.0
      real :: initial_specific_humidity = 0.015,
     +        free_atmosphere_humidity_gradient = -3.0e-6,
     +        surface_pressure = 101325.0
      real :: domain_x = 3000.0, domain_y = 3000.0,
     +        domain_z = 1500.0,
     +        initial_boundary_layer_height = 400.0,
     +        roughness = 0.001, zos = -1.0, gravity = 9.81,
     +        reference_temperature = 290.0,
     +        surface_temperature = 300.0,
     +        free_atmosphere_gradient = 0.003,
     +        geostrophic_u = 28.0, geostrophic_v = 0.0,
     +        coriolis = 1.0e-4, heat_flux = 0.01,
     +        spinup_heat_flux = 0.2
      integer :: spinup_heat_steps = 10000
      real :: fixed_dt = 0.02, wave_ramp_delay = 0.5,
     +        wave_ramp_duration = 200.0
      integer, parameter :: max_particle_seeds = 32
      logical :: particles_enabled = .false., msave_particles = .false.
      logical :: particle_explicit = .false.
      logical :: particle_evaporation = .false.
      logical :: spray_enabled = .false.
      integer :: particle_count = 0, particle_seed = 1
      real :: spray_multiplicity = 0.0, spray_start_time = 0.0,
     +        spray_launch_height = 0.01, spray_launch_speed = 3.0
      real :: particle_interval = 1.0, particle_radius = 50.0e-6,
     +        particle_salinity = 0.035,
     +        particle_position(3,max_particle_seeds) = 0.0,
     +        particle_velocity(3,max_particle_seeds) = 0.0
c
c -------- number of vars, size of problem in (x,y,z), max size, max processors
c
         integer, parameter :: iqv = 2, nscl = 2, nvar = (4+nscl)
         integer, parameter :: nxg1  = 512, nyg1  = 512, nzg1  = 512
         integer, parameter :: maxnx = 512, maxny = 512, maxnz = 512
      integer :: viz_i(maxnx) = 0, viz_j(maxny) = 0,
     +           viz_k(maxnz) = 0
      integer :: probe_i(maxnx) = 0, probe_j(maxny) = 0
      real :: height_above_wave(maxnz) = -1.0,
     +        probe_interval = 0.0, probe_start_time = 0.0
c
c ------------ leave following definitions as is
c
         integer, parameter :: maxnz1 = maxnz + 1,
     +                         maxnz2 = maxnz + 2,
     +                         maxnx2 = maxnx + 2,
     +                         maxny2 = maxny + 2
c ----------------------------------------------------------------------
      integer ::    nnx, nny, nnz, nxy, ncx, nnxp1, nnyp1, ncy,
     +              nnxp2, nnyp2, nnzp1, ivis, nnzm1,
     +              izs, ize, ixs, ixe, jxs, jxe, kxs, kxe,
     +              mxs, mxe, iss, ise, iys, iye, jys, jye, i2xs, i2xe,
     +              nnx_c, nny_c, nnz_c, imesh
c ----------------------------------------------------------------------
      character case*3
c ----------------------------------------------------------------------
      integer  ::   nvel, npre, nprt, nvelc, ngrd,
     +              kfile, jfile, ibcl, ibcu, igrdr
      integer ::    itn = 0
      logical ::    mnout, micut, mhis, msave,
     +              l_root, l_debug, msave_v, msave_probe
c ----------------------------------------------------------------------
      real    ::    windm,u1xy,v1xy,t1xy(nscl),
     +              t10xy(nscl),au13m,au23m,aut3m(nscl),tsfcm(nscl),
     +              thstar(nscl), eavg(maxnz), tr_tau(0:maxnz),
     +              pxym(0:maxnz1), zi_min, a_exp_grd, a_exp_grd2,
     +              a_decay, p_surf
      integer ::    izi, iz_min, i_match
      real, allocatable ::
     +              wind(:,:), tau13m(:,:), tau23m(:,:),
     +              taut3m(:,:,:), t_grnd(:,:,:)
c ----------------------------------------------------------------------
      real ::       u_mn(0:maxnz1), v_mn(0:maxnz1),
     +              w_mn(0:maxnz1), t_mn(0:maxnz1,nscl)
c ----------------------------------------------------------------------
      real ::       dzw(0:maxnz2), dzu(0:maxnz2),
     +              dzw_i(0:maxnz2), dzu_i(0:maxnz2),
     +              weit(0:maxnz1), weitm(0:maxnz1)
c ----------------------------------------------------------------------
      real ::       t_factor, t_ref, c_rate, t_surf_i
c ----------------------------------------------------------------------
      real ::       dsl_z(0:maxnz1),
     +              xksurf, viscon, vise, almin_c, stabmin,
     +              ck, ceps, csmag, stab_c, vis_mean(0:maxnz), pow3
      integer ::    nmatch
c ----------------------------------------------------------------------
      real ::       zetas(3), gama(3), etas(4),
     +              umax,vmax,wmax, wabs, emax, vismax,
     +              tzero,
     +              ucfl, vcfl, wcfl,
     +              t_stage, t_stage2, t_stage3,
     +              dtalp
c ----------------------------------------------------------------------
      real, parameter :: surface_layer_ustar = 0.830952048
      real ::       cfl = 0.5, dpdx_con = 0.79122**2
      real ::       dpdx_con_z
c ----------------------------------------------------------------------
      integer, parameter :: ip_accel=100
      integer ::    ip_max, ip_ramp
      real ::       ptol, p_iter, p_err, accel_min, accel_max,
     +              accel(ip_accel),
     +              avg_j(0:maxnz1)
c ----------------------------------------------------------------------
      real, allocatable ::
     +              t11bc(:,:), t12bc(:,:), t13bc(:,:), t22bc(:,:),
     +              t23bc(:,:), t33bc(:,:), ustar(:,:), t1tbc(:,:,:),
     +              t2tbc(:,:,:), t3tbc(:,:,:), amol(:,:)
c ----------------------------------------------------------------------
      real, allocatable :: sigma_w(:), sigma_u(:)
c ----------------------------------------------------------------------
      integer, parameter :: path_length = 512
      character(len=path_length) :: path_res = '', path_ran = '',
     +                             path_seed = '.'
      character(len=path_length) :: path_sav, path_his, path_prt,
     +              path_sav_v, path_sav_c, path_sav_p, path_sav_g
      character(len=3) :: case_inp = 'ze7'
c ----------------------------------------------------------------------
      integer ::    myid, numprocs, i_root,
     +              ziloc, myid_newvis, ncpu_z, maxp
      integer ::    ncpu_s = 64
      integer, allocatable, dimension(:) ::
     +              ix_s, ix_e, jx_s, jx_e,
     +              kx_s, kx_e, mx_s, mx_e,
     +              iy_s, iy_e, jy_s, jy_e,
     +              is_s, is_e, iz_s, iz_e,
     +              i2x_s, i2x_e
      end module pars
c ----------------------------------------------------------------------
      module moisture
      use pars, only: ibuoy_moist
      implicit none
      private
      public :: saturation_specific_humidity, rh,
     +          humidity_reference_state, dry_air_heat_capacity,
     +          saturation_vapor_pressure, dry_air_gas_constant,
     +          molecular_weight_ratio,
     +          buoyancy_temperature, virtual_temperature_increment,
     +          buoyancy_scalar_flux
      real, parameter :: dry_air_gas_constant = 287.05,
     +                   dry_air_heat_capacity = 1000.0,
     +                   molecular_weight_ratio = 0.622,
     +                   vapor_buoyancy_factor =
     +                     1.0/molecular_weight_ratio - 1.0
      contains

      pure elemental real function virtual_temperature_increment(
     +                                                     theta,qv)
      real, intent(in) :: theta,qv
      virtual_temperature_increment = 0.0
      if(ibuoy_moist .eq. 1) virtual_temperature_increment =
     +                                  vapor_buoyancy_factor*theta*qv
      end function virtual_temperature_increment

      pure elemental real function buoyancy_temperature(theta,qv)
      real, intent(in) :: theta,qv
      buoyancy_temperature = theta +
     +                       virtual_temperature_increment(theta,qv)
      end function buoyancy_temperature

      pure real function buoyancy_scalar_flux(heat_flux,vapor_flux,
     +                                        theta_mid,qv_mid)
      real, intent(in) :: heat_flux,vapor_flux,theta_mid,qv_mid
c With a shared resistance, the product rule is exact at the midpoint.
      buoyancy_scalar_flux = heat_flux
      if(ibuoy_moist .eq. 1) buoyancy_scalar_flux = heat_flux +
     +         vapor_buoyancy_factor*(qv_mid*heat_flux +
     +                                theta_mid*vapor_flux)
      end function buoyancy_scalar_flux

      pure real function saturation_vapor_pressure(temperature)
      real, intent(in) :: temperature
      real :: celsius

c Modified Magnus fit used by the original wavy solver, in Pa.
      celsius = temperature - 273.15
      saturation_vapor_pressure = 610.94 *
     +                  exp(17.6257*celsius/(243.04+celsius))
      end function saturation_vapor_pressure

      pure real function saturation_specific_humidity(temperature,
     +                                                  pressure)
      real, intent(in) :: temperature, pressure
      real :: vapor_pressure

      vapor_pressure = saturation_vapor_pressure(temperature)
      saturation_specific_humidity = molecular_weight_ratio *
     +   vapor_pressure / (pressure -
     +   (1.0-molecular_weight_ratio)*vapor_pressure)
      end function saturation_specific_humidity

      pure subroutine humidity_reference_state(height,surface_pressure,
     +        gravity,reference_temperature,pressure,exner_factor)
      real, intent(in) :: height,surface_pressure,gravity,
     +                    reference_temperature
      real, intent(out) :: pressure,exner_factor

c For a dry adiabat, the Exner factor equals T_base / T_ref.
      exner_factor = 1.0 - gravity*height /
     +              (dry_air_heat_capacity*reference_temperature)
      pressure = surface_pressure * exner_factor**
     +           (dry_air_heat_capacity/dry_air_gas_constant)
      end subroutine humidity_reference_state

      pure real function rh(qv,temperature,pressure)
      real, intent(in) :: qv, temperature, pressure

      rh = 100.0 * pressure*qv /
     +   ((molecular_weight_ratio + (1.0-molecular_weight_ratio)*qv)*
     +    saturation_vapor_pressure(temperature))
      end function rh
      end module moisture
c ----------------------------------------------------------------------
      module wavy_pars
c
      integer, parameter ::
     +           i_ranp = 0
c
      real :: u10, angle, wind_x, wind_y, dkx, dky
c
c --------- data arrays
c
      real, allocatable ::
     +      omega(:,:), eta_wrk(:,:), eta_wrk2(:,:), eta0(:,:),
     +      z_hat(:,:,:),
     +      v_wrk(:,:,:), s_wrk(:,:,:), kmag_i(:,:),ran_amp(:,:,:)
      end module wavy_pars
c ----------------------------------------------------------------------
      module tank_pars
c
      integer, parameter ::
     +           nx_tank = 2000
c
      real :: wave_l, c_speed
c
c --------- data arrays
c
      real, allocatable ::
     +      z_tank(:), u_tank(:), w_tank(:),
     +      z_tank_f(:), u_tank_f(:), w_tank_f(:),
     +      z_tank_i(:), u_tank_i(:), w_tank_i(:),
     +      hdot_i(:), hx_i(:)
      end module tank_pars
c ----------------------------------------------------------------------
      module fields
        real, allocatable ::
     +      u(:,:,:), v(:,:,:), w(:,:,:), t(:,:,:,:), e(:,:,:),
     +      r1(:,:,:), r2(:,:,:), r3(:,:,:), r4(:,:,:,:), r5(:,:,:),
     +      uf(:,:,:), vf(:,:,:), wf(:,:,:),
     +      ufi(:,:,:), vfi(:,:,:), wfi(:,:,:), rj(:,:,:)
        real, allocatable ::
     +      ux(:,:,:), uy(:,:,:), vx(:,:,:), vy(:,:,:),
     +      wx(:,:,:), wy(:,:,:),
     +      p(:,:,:), ptop(:,:,:), p_old(:,:,:),
     +      vis_m(:,:,:), vis_s(:,:,:)
        real, allocatable ::
     +      ubc(:,:,:), vbc(:,:,:), wbc(:,:,:), tbc(:,:,:,:),
     +      ebc(:,:,:), pbc(:,:,:), pbc2(:,:,:),
     +      ufbc(:,:,:), vfbc(:,:,:), wfbc(:,:,:)
        real, allocatable ::
     +      xgrid(:), ygrid(:), zgrid_w(:,:,:,:), zgrid_u(:,:,:),
     +      gm(:,:,:,:), gm2(:,:,:,:), gms(:,:,:),
     +      bndy(:,:), hdot(:,:),
     +      w_orbit(:,:), u_orbit(:,:), v_orbit(:,:),
     +      bndy_t(:,:,:), hdot_t(:,:,:),
     +      z1b(:,:), z1b_2(:,:)
      end module fields
c ----------------------------------------------------------------------
      module fftwk
        real, allocatable :: trigx(:,:), trigc(:), trigcx(:)
      end module fftwk
c ----------------------------------------------------------------------
      module fftw_wrk
c
c ---------- setup plans and arrays for using FFTW
c            use legacy fortran calls
c
        include 'fftw3.f'
        integer*8 pln_xf, pln_xb, pln_yf, pln_yb, pln_cf, pln_cb,
     +            pln_cxb
        integer   nx_w, ny_w
        real, allocatable :: x_in(:), x_out(:), y_in(:), y_out(:),
     +                       c_in(:,:), c_out(:,:),
     +                       cx_in(:,:), cx_out(:,:)
        contains
          subroutine plans
c
c --------- build plans given array size
c
          allocate(x_in(nx_w+2), x_out(nx_w+2))
          allocate(y_in(ny_w+2), y_out(ny_w+2))
          allocate(c_in(2,ny_w), c_out(2,ny_w))
          allocate(cx_in(2,nx_w), cx_out(2,nx_w))
c
c --------- plans for x
c
          call dfftw_plan_dft_r2c_1d
     +         (pln_xf,nx_w,x_in,x_out,FFTW_MEASURE)
          call dfftw_plan_dft_c2r_1d
     +         (pln_xb,nx_w,x_out,x_out,FFTW_MEASURE)
c
c --------- plans for y
c
          call dfftw_plan_dft_r2c_1d
     +         (pln_yf,ny_w,y_in,y_out,FFTW_MEASURE)
          call dfftw_plan_dft_c2r_1d
     +         (pln_yb,ny_w,y_out,y_out,FFTW_MEASURE)
c
c --------- plans for complex in y
c
          call dfftw_plan_dft_1d
     +         (pln_cf,ny_w,c_in,c_out,FFTW_FORWARD,FFTW_MEASURE)
          call dfftw_plan_dft_1d
     +         (pln_cb,ny_w,c_in,c_out,FFTW_BACKWARD,FFTW_MEASURE)
c
c --------- plans for complex in x
c
          call dfftw_plan_dft_1d
     +         (pln_cxb,nx_w,cx_in,cx_out,FFTW_BACKWARD,FFTW_MEASURE)
c
          return
          end subroutine plans
      end module fftw_wrk
c ----------------------------------------------------------------------
      module con_data
c ----------------------------------------------------------------------
        use pars, only : nscl
        type con_d
        sequence
        real ::  zo, vk, vkin, vk74, vk74in,
     +           grav, gcp, fcor, fcor_h, zi, pi2,
     +           batagk, t00, batag, vgcont, ugcont,
     +           cdbtm, dtdzf(nscl), dtjump, ugal, divgls,
     +           z1, zw1, utausv, xl, yl, zl, dx, dy, dz,
     +           dt, dt1, dt_new,
     +           fnxy, dzdz, dsl, c23, dtgama, dtzeta, xkmax,
     +           time, t_zero, zody, zody74, tsfcc(nscl),
     +           utau, qstar(nscl), wtsfc(nscl),
     +           uusfc, uvsfc, uwsfc, vvsfc, vwsfc, wwsfc, amonin,
     +           zol, hol, smal_e, sml_eg, drg_x, drg_y
        end type con_d
        type(con_d), target :: c_c
        real, pointer ::
     +           zo, vk, vkin, vk74, vk74in,
     +           grav, gcp, fcor, fcor_h, zi, pi2,
     +           batagk, t00, batag, vgcont, ugcont,
     +           cdbtm, dtdzf(:), dtjump, ugal, divgls,
     +           z1, zw1, utausv, xl, yl, zl, dx, dy, dz,
     +           dt, dt1, dt_new,
     +           fnxy, dzdz, dsl, c23, dtgama, dtzeta, xkmax,
     +           time, t_zero, zody, zody74, tsfcc(:),
     +           utau, qstar(:), wtsfc(:),
     +           uusfc, uvsfc, uwsfc, vvsfc, vwsfc, wwsfc, amonin,
     +           zol, hol, smal_e, sml_eg, drg_x, drg_y
      contains
         subroutine fill_cc
c
c --------------- pointer associations for constant variables
c
             zo     => c_c%zo
             vk     => c_c%vk
             vkin   => c_c%vkin
             vk74   => c_c%vk74
             vk74in => c_c%vk74in
             grav   => c_c%grav
             gcp    => c_c%gcp
             fcor   => c_c%fcor
             fcor_h => c_c%fcor_h
             zi     => c_c%zi
             pi2    => c_c%pi2
             batagk => c_c%batagk
             t00    => c_c%t00
             batag  => c_c%batag
             vgcont => c_c%vgcont
             ugcont => c_c%ugcont
             cdbtm  => c_c%cdbtm
             dtdzf  => c_c%dtdzf
             dtjump => c_c%dtjump
             ugal   => c_c%ugal
             divgls => c_c%divgls
             z1     => c_c%z1
             zw1    => c_c%zw1
             utausv => c_c%utausv
             xl     => c_c%xl
             yl     => c_c%yl
             zl     => c_c%zl
             dx     => c_c%dx
             dy     => c_c%dy
             dz     => c_c%dz
             dt     => c_c%dt
             dt1    => c_c%dt1
             dt_new => c_c%dt_new
             fnxy   => c_c%fnxy
             dzdz   => c_c%dzdz
             dsl    => c_c%dsl
             c23    => c_c%c23
             dtgama => c_c%dtgama
             dtzeta => c_c%dtzeta
             xkmax  => c_c%xkmax
             time   => c_c%time
             t_zero => c_c%t_zero
             zody   => c_c%zody
             zody74 => c_c%zody74
             tsfcc  => c_c%tsfcc
             utau   => c_c%utau
             qstar  => c_c%qstar
             wtsfc  => c_c%wtsfc
             uusfc  => c_c%uusfc
             uvsfc  => c_c%uvsfc
             uwsfc  => c_c%uwsfc
             vvsfc  => c_c%vvsfc
             vwsfc  => c_c%vwsfc
             wwsfc  => c_c%wwsfc
             amonin => c_c%amonin
             zol    => c_c%zol
             hol    => c_c%hol
             smal_e => c_c%smal_e
             sml_eg => c_c%sml_eg
             drg_x  => c_c%drg_x
             drg_y  => c_c%drg_y
         return
         end subroutine fill_cc
      end module con_data
c ----------------------------------------------------------------------
      module con_stats
        use pars
        type con_s
        sequence
        real ::  wwsb(maxnz),engz(0:maxnz1),
     +           engsbz(0:maxnz1),
     +           englez(maxnz),uxym(0:maxnz1),
     +           vxym(0:maxnz1),wxym(0:maxnz1), pm(0:maxnz1),
     +           txym(0:maxnz1,nscl),divz(0:maxnz1),
     +           utle(maxnz,nscl), utsb(maxnz,nscl),
     +           vtle(maxnz,nscl), vtsb(maxnz,nscl),
     +           wtle(maxnz,nscl), wtsb(maxnz,nscl),
     +           wctle(maxnz,nscl), wt_tot(maxnz,nscl),
     +           z(0:maxnz1),zz(0:maxnz1),
     +           shrz(maxnz),buyz(maxnz),
     +           triz(maxnz),
     +           uwsb(maxnz),vwsb(maxnz),
     +           uwle(maxnz),vwle(maxnz),wwle(maxnz),
     +           uwcle(maxnz),vwcle(maxnz),
     +           uw_tot(maxnz),vw_tot(maxnz),
     +           drg_z_x(maxnz),drg_z_y(maxnz),
     +           drg_zs_x(maxnz),drg_zs_y(maxnz),
     +           wcube(maxnz), wfour(maxnz),
     +           tcube(maxnz,nscl),
     +           ups(maxnz), vps(maxnz),
     +           wps(maxnz), tps(maxnz,nscl),
     +           t_rprod(maxnz), t_wq(maxnz),
     +           t_wp(maxnz), t_tau(maxnz),
     +           t_tran(maxnz), t_buoy(maxnz),
     +           t_diss(maxnz), t_sprod(maxnz)
        real ::  xkn(maxnx),ykn(maxny),
     +           xk(maxnx),yk(maxny),
     +           xkk(maxnx),ykk(maxny),
     +           xks(maxnx2,maxny),wavexy(maxnx2,maxny)
        real ::  ug(maxnz),vg(maxnz),
     +           wls(maxnz),uls(maxnx)
        real ::  udrift,vdrift,
     +           stokesw,stokesa,
     +           stokess,stokes(maxnz1)
        real ::  dtg, dslg, dzg
        real ::  dfac(maxnz)
        end type con_s
        type(con_s), target :: c_s
c       Lower-face diagnostics are computed each output step.
        real :: uwsb_surface, vwsb_surface, wtsb_surface(nscl),
     +          rhxym(maxnz)
        real, pointer ::
     +           wwsb(:), engz(:), engsbz(:),
     +           englez(:), uxym(:), vxym(:), wxym(:), pm(:),
     +           txym(:,:), divz(:), utle(:,:), utsb(:,:),
     +           vtle(:,:), vtsb(:,:), wtle(:,:), wtsb(:,:),
     +           wctle(:,:), wt_tot(:,:), z(:), zz(:), shrz(:), buyz(:),
     +           triz(:), uwsb(:), vwsb(:), uwle(:), vwle(:), wwle(:),
     +           uwcle(:), vwcle(:),
     +           uw_tot(:), vw_tot(:), drg_z_x(:), drg_z_y(:),
     +           drg_zs_x(:), drg_zs_y(:),
     +           wcube(:), wfour(:),
     +           tcube(:,:), ups(:), vps(:),
     +           wps(:), tps(:,:), t_rprod(:), t_wq(:),
     +           t_wp(:), t_tau(:), t_tran(:), t_buoy(:),
     +           t_diss(:), t_sprod(:)
        real, pointer ::
     +           xkn(:), ykn(:), xk(:), yk(:), xkk(:), ykk(:),
     +           xks(:,:), wavexy(:,:)
        real, pointer ::
     +           ug(:), vg(:), wls(:), uls(:)
        real, pointer ::
     +           udrift, vdrift, stokesw, stokesa,
     +           stokess, stokes(:)
        real, pointer ::
     +           dtg, dslg, dzg
        real, pointer ::
     +           dfac(:)
      contains
         subroutine fill_cs
c
c -------------- pointer association for statistic arrays
c
             wwsb     => c_s%wwsb
             engz     => c_s%engz
             engsbz   => c_s%engsbz
             englez   => c_s%englez
             uxym     => c_s%uxym
             vxym     => c_s%vxym
             wxym     => c_s%wxym
             pm       => c_s%pm
             txym     => c_s%txym
             divz     => c_s%divz
             utle     => c_s%utle
             utsb     => c_s%utsb
             vtle     => c_s%vtle
             vtsb     => c_s%vtsb
             wtle     => c_s%wtle
             wctle    => c_s%wctle
             wtsb     => c_s%wtsb
             wt_tot   => c_s%wt_tot
             z        => c_s%z
             zz       => c_s%zz
             shrz     => c_s%shrz
             buyz     => c_s%buyz
             triz     => c_s%triz
             uwsb     => c_s%uwsb
             vwsb     => c_s%vwsb
             uwle     => c_s%uwle
             vwle     => c_s%vwle
             wwle     => c_s%wwle
             uwcle    => c_s%uwcle
             vwcle    => c_s%vwcle
             uw_tot   => c_s%uw_tot
             vw_tot   => c_s%vw_tot
             drg_z_x  => c_s%drg_z_x
             drg_z_y  => c_s%drg_z_y
             drg_zs_x => c_s%drg_zs_x
             drg_zs_y => c_s%drg_zs_y
             wcube    => c_s%wcube
             wfour    => c_s%wfour
             tcube    => c_s%tcube
             ups      => c_s%ups
             vps      => c_s%vps
             wps      => c_s%wps
             tps      => c_s%tps
             t_rprod  => c_s%t_rprod
             t_wq     => c_s%t_wq
             t_wp     => c_s%t_wp
             t_tau    => c_s%t_tau
             t_tran   => c_s%t_tran
             t_buoy   => c_s%t_buoy
             t_diss   => c_s%t_diss
             t_sprod  => c_s%t_sprod
             xkn      => c_s%xkn
             ykn      => c_s%ykn
             xk       => c_s%xk
             yk       => c_s%yk
             xkk      => c_s%xkk
             ykk      => c_s%ykk
             xks      => c_s%xks
             wavexy   => c_s%wavexy
             ug       => c_s%ug
             vg       => c_s%vg
             wls      => c_s%wls
             uls      => c_s%uls
             udrift   => c_s%udrift
             vdrift   => c_s%vdrift
             stokesw  => c_s%stokesw
             stokesa  => c_s%stokesa
             stokess  => c_s%stokess
             stokes   => c_s%stokes
             dtg      => c_s%dtg
             dslg     => c_s%dslg
             dzg      => c_s%dzg
             dfac     => c_s%dfac
         return
         end subroutine fill_cs
      end module con_stats
c ----------------------------------------------------------------------
