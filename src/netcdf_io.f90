module netcdf_io
  use netcdf
  use mpi, only: MPI_COMM_WORLD, MPI_Abort
  use iso_fortran_env, only: error_unit
  implicit none
  private
  public :: history_open, history_write, history_close

  integer :: ncid, record_index
  integer :: step_id, zu_id, zw_id
  integer :: time_id
  integer :: dt_id
  integer :: utau_id
  integer :: uwsfc_id
  integer :: vwsfc_id
  integer :: drg_x_id
  integer :: drg_y_id
  integer :: zi_id
  integer :: wtsfc_id
  integer :: tsfc_id, qsfc_id, wqsfc_id
  integer :: qxym_id, qps_id, rhxym_id
  integer :: wqle_id, wqsb_id, wq_tot_id
  integer :: p_iter_id
  integer :: p_err_id
  integer :: divgmax_id
  integer :: uxym_id
  integer :: vxym_id
  integer :: wxym_id
  integer :: txym_id, tempxym_id
  integer :: ups_id
  integer :: vps_id
  integer :: wps_id
  integer :: tps_id
  integer :: uwcle_id, vwcle_id
  integer :: wctle_id, wcqle_id, wcube_id, wfour_id, tcube_id, qcube_id
  integer :: wwle_id, wwsb_id, shrz_id, buyz_id
  integer :: utle_id, vtle_id, uqle_id, vqle_id, utsb_id, vtsb_id, uqsb_id, vqsb_id
  integer :: uwle_id
  integer :: uwsb_id
  integer :: uw_tot_id
  integer :: vwle_id
  integer :: vwsb_id
  integer :: vw_tot_id
  integer :: wtle_id
  integer :: wtsb_id
  integer :: wt_tot_id
  integer :: drg_z_x_id
  integer :: drg_z_y_id
  integer :: drg_zs_x_id
  integer :: drg_zs_y_id
  integer :: englez_id
  integer :: eavg_id
  integer :: t_rprod_id
  integer :: t_sprod_id
  integer :: t_buoy_id
  integer :: t_diss_id
  integer :: t_wq_id
  integer :: t_wp_id
  integer :: t_tau_id
  integer :: t_tran_id
  logical :: wxym_on_faces, wps_on_faces, t_diss_on_faces
  logical :: drg_zs_x_on_faces, drg_zs_y_on_faces

contains

  subroutine history_open
    use pars, only: case, iti, nnz, nscl, path_his, iflat, i_move_step, i_spec, i_dir, wave_seed, &
                    wave_cutoff_divisor, wave_ramp_delay, wave_ramp_duration
    use con_stats, only: z, zz
    integer :: time_dim, zu_dim, zw_dim, last_step
    real :: stored_ramp_delay, stored_ramp_duration
    logical :: exists
    character(len=3) :: stored_case
    character(len=:), allocatable :: history_path

    history_path = trim(path_his)//'/history.nc'
    inquire(file=history_path, exist=exists)
    if (exists .and. iti > 0) then
      call check(nf90_open(history_path, nf90_write, ncid))
      call check(nf90_inq_dimid(ncid, "time", time_dim))
      call check(nf90_inquire_dimension(ncid, time_dim, len=record_index))
      call check(nf90_inq_varid(ncid, "step", step_id))
      if (record_index > 0) then
        call check(nf90_get_var(ncid, step_id, last_step, start=[record_index]))
        if (last_step < 1) call fail('History ends in an incomplete record. Use a new output directory.')
        if (last_step > iti) call fail('History extends past the checkpoint. Use a new output directory.')
      end if
      call check(nf90_get_att(ncid, nf90_global, "case", stored_case))
      if (stored_case /= case) call fail('History belongs to a different case. Use a new output directory.')
      call check_history_grid("zu", zz(1:nnz))
      call check_history_grid("zw", z(0:nnz))
      call check_history_setting("scalar_count", nscl)
      call check_history_setting("iflat", iflat)
      call check_history_setting("wave_start_step", i_move_step)
      call check_history_setting("wave_spectrum", i_spec)
      call check_history_setting("wave_direction_mode", i_dir)
      call check_history_setting("wave_seed", wave_seed)
      call check_history_setting("wave_cutoff_divisor", wave_cutoff_divisor)
      call check(nf90_get_att(ncid, nf90_global, "wave_ramp_delay_s", stored_ramp_delay))
      call check(nf90_get_att(ncid, nf90_global, "wave_ramp_duration_s", stored_ramp_duration))
      if (stored_ramp_delay /= wave_ramp_delay .or. stored_ramp_duration /= wave_ramp_duration) &
        call fail('Wave ramp differs from the history file. Use a new output directory.')
      call history_variables
      call check(nf90_inq_dimid(ncid, "zu", zu_dim))
      call check(nf90_inq_dimid(ncid, "zw", zw_dim))
      wxym_on_faces = history_profile_on_faces(wxym_id, zu_dim, zw_dim, time_dim)
      wps_on_faces = history_profile_on_faces(wps_id, zu_dim, zw_dim, time_dim)
      t_diss_on_faces = history_profile_on_faces(t_diss_id, zu_dim, zw_dim, time_dim)
      drg_zs_x_on_faces = history_profile_on_faces(drg_zs_x_id, zu_dim, zw_dim, time_dim)
      drg_zs_y_on_faces = history_profile_on_faces(drg_zs_y_id, zu_dim, zw_dim, time_dim)
      call history_extra_profiles(zu_dim, zw_dim, time_dim, appending=.true.)
      record_index = record_index + 1
    else
      wxym_on_faces = .false.
      wps_on_faces = .false.
      t_diss_on_faces = .false.
      drg_zs_x_on_faces = .true.
      drg_zs_y_on_faces = .true.
      call check(nf90_create(history_path, merge(nf90_clobber, nf90_noclobber, iti == 0), ncid))
      call check(nf90_put_att(ncid, nf90_global, "case", case))
      call check(nf90_put_att(ncid, nf90_global, "scalar_count", nscl))
      call check(nf90_put_att(ncid, nf90_global, "iflat", iflat))
      call check(nf90_put_att(ncid, nf90_global, "wave_start_step", i_move_step))
      call check(nf90_put_att(ncid, nf90_global, "wave_spectrum", i_spec))
      call check(nf90_put_att(ncid, nf90_global, "wave_direction_mode", i_dir))
      call check(nf90_put_att(ncid, nf90_global, "wave_seed", wave_seed))
      call check(nf90_put_att(ncid, nf90_global, "wave_cutoff_divisor", wave_cutoff_divisor))
      call check(nf90_put_att(ncid, nf90_global, "wave_ramp_delay_s", wave_ramp_delay))
      call check(nf90_put_att(ncid, nf90_global, "wave_ramp_duration_s", wave_ramp_duration))
      call check(nf90_put_att(ncid, nf90_global, "statistics", &
        "Peter's RK stage 3 diagnostics on constant computational levels"))
      call check(nf90_def_dim(ncid, "time", nf90_unlimited, time_dim))
      call check(nf90_def_dim(ncid, "zu", nnz, zu_dim))
      call check(nf90_def_dim(ncid, "zw", nnz+1, zw_dim))
      call check(nf90_def_var(ncid, "step", nf90_int, [time_dim], step_id))
      call define_real("zu", "m", "Reference height at cell centers", [zu_dim], zu_id)
      call define_real("zw", "m", "Reference height at vertical cell faces", [zw_dim], zw_id)
      call define_real("time", "s", "Simulation clock at the start of the completed RK step", [time_dim], time_id)
      call define_real("dt", "s", "Time step used for the completed RK step", [time_dim], dt_id)
      call define_real("utau", "m s-1", "Friction velocity from surface shear", [time_dim], utau_id)
      call define_real("uwsfc", "m2 s-2", "Streamwise surface shear stress per unit density", [time_dim], uwsfc_id)
      call define_real("vwsfc", "m2 s-2", "Spanwise surface shear stress per unit density", [time_dim], vwsfc_id)
      call define_real("drg_x", "m2 s-2", "Streamwise pressure stress at the first center", [time_dim], drg_x_id)
      call define_real("drg_y", "m2 s-2", "Spanwise pressure stress at the first center", [time_dim], drg_y_id)
      call define_real("zi", "m", "Boundary layer height", [time_dim], zi_id)
      call define_real("wtsfc", "K m s-1", "Surface potential temperature flux", [time_dim], wtsfc_id)
      call define_real("tsfc", "K", "Mean wall temperature", [time_dim], tsfc_id)
      call define_real("qsfc", "kg kg-1", "Mean saturated surface specific humidity", [time_dim], qsfc_id)
      call define_real("wqsfc", "kg kg-1 m s-1", "Mean upward surface vapor flux", [time_dim], wqsfc_id)
      call define_real("p_iter", "1", "Pressure iteration count", [time_dim], p_iter_id)
      call define_real("p_err", "", "Pressure iteration residual from the solver", [time_dim], p_err_id)
      call define_real("divgmax", "s-2", "Maximum plane-mean squared flux divergence", [time_dim], divgmax_id)
      call define_real("uxym", "m s-1", "Mean streamwise velocity", &
                       [zu_dim, time_dim], uxym_id)
      call define_real("vxym", "m s-1", "Mean spanwise velocity", &
                       [zu_dim, time_dim], vxym_id)
      call define_real("wxym", "m s-1", "Mean vertical velocity", &
                       [zu_dim, time_dim], wxym_id)
      call define_real("txym", "K", "Mean potential temperature", &
                       [zu_dim, time_dim], txym_id)
      call define_real("tempxym", "K", "Mean air temperature using reference-level pressure", &
                       [zu_dim, time_dim], tempxym_id)
      call define_real("ups", "m2 s-2", "Streamwise velocity variance", &
                       [zu_dim, time_dim], ups_id)
      call define_real("vps", "m2 s-2", "Spanwise velocity variance", &
                       [zu_dim, time_dim], vps_id)
      call define_real("wps", "m2 s-2", "Vertical velocity variance", &
                       [zu_dim, time_dim], wps_id)
      call define_real("tps", "K2", "Potential temperature variance", &
                       [zu_dim, time_dim], tps_id)
      call define_real("qxym", "kg kg-1", "Mean specific humidity", [zu_dim, time_dim], qxym_id)
      call define_real("qps", "kg2 kg-2", "Specific humidity variance", [zu_dim, time_dim], qps_id)
      call define_real("rhxym", "%", "Mean relative humidity using reference-level pressure", [zu_dim, time_dim], rhxym_id)
      call history_extra_profiles(zu_dim, zw_dim, time_dim, appending=.false.)
      call define_real("uwle", "m2 s-2", "Resolved streamwise momentum flux", &
                       [zw_dim, time_dim], uwle_id)
      call define_real("uwsb", "m2 s-2", "Subgrid streamwise momentum flux", &
                       [zw_dim, time_dim], uwsb_id)
      call define_real("uw_tot", "m2 s-2", "Total streamwise momentum flux", &
                       [zw_dim, time_dim], uw_tot_id)
      call define_real("vwle", "m2 s-2", "Resolved spanwise momentum flux", &
                       [zw_dim, time_dim], vwle_id)
      call define_real("vwsb", "m2 s-2", "Subgrid spanwise momentum flux", &
                       [zw_dim, time_dim], vwsb_id)
      call define_real("vw_tot", "m2 s-2", "Total spanwise momentum flux", &
                       [zw_dim, time_dim], vw_tot_id)
      call define_real("wtle", "K m s-1", "Resolved potential temperature flux", &
                       [zw_dim, time_dim], wtle_id)
      call define_real("wtsb", "K m s-1", "Subgrid potential temperature flux", &
                       [zw_dim, time_dim], wtsb_id)
      call define_real("wt_tot", "K m s-1", "Total potential temperature flux", &
                       [zw_dim, time_dim], wt_tot_id)
      call define_real("wqle", "kg kg-1 m s-1", "Resolved vapor flux", &
                       [zw_dim, time_dim], wqle_id)
      call define_real("wqsb", "kg kg-1 m s-1", "Subgrid vapor flux", &
                       [zw_dim, time_dim], wqsb_id)
      call define_real("wq_tot", "kg kg-1 m s-1", "Total vapor flux", &
                       [zw_dim, time_dim], wq_tot_id)
      call define_real("drg_z_x", "m2 s-2", "Streamwise pressure stress profile", &
                       [zu_dim, time_dim], drg_z_x_id)
      call define_real("drg_z_y", "m2 s-2", "Spanwise pressure stress profile", &
                       [zu_dim, time_dim], drg_z_y_id)
      call define_real("drg_zs_x", "m2 s-2", "Streamwise pressure stress interpolated to vertical faces", &
                       [zw_dim, time_dim], drg_zs_x_id)
      call define_real("drg_zs_y", "m2 s-2", "Spanwise pressure stress interpolated to vertical faces", &
                       [zw_dim, time_dim], drg_zs_y_id)
      call define_real("englez", "m2 s-2", "Resolved turbulent kinetic energy", &
                       [zu_dim, time_dim], englez_id)
      call define_real("eavg", "m2 s-2", "Subgrid turbulent kinetic energy", &
                       [zu_dim, time_dim], eavg_id)
      call define_real("t_rprod", "m2 s-3", "Resolved shear production", &
                       [zw_dim, time_dim], t_rprod_id)
      call define_real("t_sprod", "m2 s-3", "Subgrid contribution to shear production", &
                       [zw_dim, time_dim], t_sprod_id)
      call define_real("t_buoy", "m2 s-3", "Buoyancy production", &
                       [zw_dim, time_dim], t_buoy_id)
      call define_real("t_diss", "m2 s-3", "Dissipation term in the solver budget", &
                       [zu_dim, time_dim], t_diss_id)
      call define_real("t_wq", "m2 s-3", "Turbulent transport", &
                       [zw_dim, time_dim], t_wq_id)
      call define_real("t_wp", "m2 s-3", "Pressure transport", &
                       [zw_dim, time_dim], t_wp_id)
      call define_real("t_tau", "m2 s-3", "Subgrid transport", &
                       [zw_dim, time_dim], t_tau_id)
      call define_real("t_tran", "m2 s-3", "Total transport", &
                       [zw_dim, time_dim], t_tran_id)
      call check(nf90_enddef(ncid))
      call check(nf90_put_var(ncid, zu_id, zz(1:nnz)))
      call check(nf90_put_var(ncid, zw_id, z(0:nnz)))
      record_index = 1
    end if
  end subroutine history_open

  subroutine history_extra_profiles(zu_dim, zw_dim, time_dim, appending)
    integer, intent(in) :: zu_dim, zw_dim, time_dim
    logical, intent(in) :: appending
    logical :: redefining

    redefining = .false.
    call bind_profile("uwcle", "m2 s-2", "Resolved Cartesian u-w covariance", zu_dim, uwcle_id)
    call bind_profile("vwcle", "m2 s-2", "Resolved Cartesian v-w covariance", zu_dim, vwcle_id)
    call bind_profile("wctle", "K m s-1", "Resolved Cartesian w-potential temperature covariance", zu_dim, wctle_id)
    call bind_profile("wcqle", "kg kg-1 m s-1", "Resolved Cartesian w-specific humidity covariance", zu_dim, wcqle_id)
    call bind_profile("wcube", "m3 s-3", "Third central moment of vertical velocity", zu_dim, wcube_id)
    call bind_profile("wfour", "m4 s-4", "Fourth central moment of vertical velocity", zu_dim, wfour_id)
    call bind_profile("tcube", "K3", "Third central moment of potential temperature", zu_dim, tcube_id)
    call bind_profile("qcube", "kg3 kg-3", "Third central moment of specific humidity", zu_dim, qcube_id)
    call bind_profile("wwle", "m2 s-2", "Resolved vertical momentum flux through vertical coordinate faces", zw_dim, wwle_id)
    call bind_profile("wwsb", "m2 s-2", "Subgrid vertical momentum flux through vertical coordinate faces", zw_dim, wwsb_id)
    call bind_profile("utle", "K m s-1", "Resolved streamwise potential temperature flux", zu_dim, utle_id)
    call bind_profile("vtle", "K m s-1", "Resolved spanwise potential temperature flux", zu_dim, vtle_id)
    call bind_profile("uqle", "kg kg-1 m s-1", "Resolved streamwise vapor flux", zu_dim, uqle_id)
    call bind_profile("vqle", "kg kg-1 m s-1", "Resolved spanwise vapor flux", zu_dim, vqle_id)
    call bind_profile("utsb", "K m s-1", "Subgrid streamwise potential temperature flux", zu_dim, utsb_id)
    call bind_profile("vtsb", "K m s-1", "Subgrid spanwise potential temperature flux", zu_dim, vtsb_id)
    call bind_profile("uqsb", "kg kg-1 m s-1", "Subgrid streamwise vapor flux", zu_dim, uqsb_id)
    call bind_profile("vqsb", "kg kg-1 m s-1", "Subgrid spanwise vapor flux", zu_dim, vqsb_id)
    call bind_profile("shrz", "m2 s-3", "Shear production of subgrid turbulent kinetic energy", zu_dim, shrz_id)
    call bind_profile("buyz", "m2 s-3", "Subgrid buoyancy production", zw_dim, buyz_id)
    if (redefining) call check(nf90_enddef(ncid))

  contains

    subroutine bind_profile(name, units, description, level_dim, varid)
      character(len=*), intent(in) :: name, units, description
      integer, intent(in) :: level_dim
      integer, intent(out) :: varid
      integer :: status

      if (appending) then
        status = nf90_inq_varid(ncid, name, varid)
        if (status /= nf90_enotvar) then
          call check(status)
          if (history_profile_on_faces(varid, zu_dim, zw_dim, time_dim) .neqv. (level_dim == zw_dim)) &
            call fail('Unexpected vertical grid for '//name//'. Use a new history file.')
          return
        end if
        if (.not. redefining) then
          ! New profiles retain NetCDF fill values in earlier records.
          call check(nf90_redef(ncid))
          redefining = .true.
        end if
      end if
      call define_real(name, units, description, [level_dim, time_dim], varid)
    end subroutine bind_profile

  end subroutine history_extra_profiles

  subroutine history_variables
    call check(nf90_inq_varid(ncid, "time", time_id))
    call check(nf90_inq_varid(ncid, "dt", dt_id))
    call check(nf90_inq_varid(ncid, "utau", utau_id))
    call check(nf90_inq_varid(ncid, "uwsfc", uwsfc_id))
    call check(nf90_inq_varid(ncid, "vwsfc", vwsfc_id))
    call check(nf90_inq_varid(ncid, "drg_x", drg_x_id))
    call check(nf90_inq_varid(ncid, "drg_y", drg_y_id))
    call check(nf90_inq_varid(ncid, "zi", zi_id))
    call check(nf90_inq_varid(ncid, "wtsfc", wtsfc_id))
    call check(nf90_inq_varid(ncid, "tsfc", tsfc_id))
    call check(nf90_inq_varid(ncid, "qsfc", qsfc_id))
    call check(nf90_inq_varid(ncid, "wqsfc", wqsfc_id))
    call check(nf90_inq_varid(ncid, "p_iter", p_iter_id))
    call check(nf90_inq_varid(ncid, "p_err", p_err_id))
    call check(nf90_inq_varid(ncid, "divgmax", divgmax_id))
    call check(nf90_inq_varid(ncid, "uxym", uxym_id))
    call check(nf90_inq_varid(ncid, "vxym", vxym_id))
    call check(nf90_inq_varid(ncid, "wxym", wxym_id))
    call check(nf90_inq_varid(ncid, "txym", txym_id))
    call check(nf90_inq_varid(ncid, "tempxym", tempxym_id))
    call check(nf90_inq_varid(ncid, "ups", ups_id))
    call check(nf90_inq_varid(ncid, "vps", vps_id))
    call check(nf90_inq_varid(ncid, "wps", wps_id))
    call check(nf90_inq_varid(ncid, "tps", tps_id))
    call check(nf90_inq_varid(ncid, "qxym", qxym_id))
    call check(nf90_inq_varid(ncid, "qps", qps_id))
    call check(nf90_inq_varid(ncid, "rhxym", rhxym_id))
    call check(nf90_inq_varid(ncid, "uwle", uwle_id))
    call check(nf90_inq_varid(ncid, "uwsb", uwsb_id))
    call check(nf90_inq_varid(ncid, "uw_tot", uw_tot_id))
    call check(nf90_inq_varid(ncid, "vwle", vwle_id))
    call check(nf90_inq_varid(ncid, "vwsb", vwsb_id))
    call check(nf90_inq_varid(ncid, "vw_tot", vw_tot_id))
    call check(nf90_inq_varid(ncid, "wtle", wtle_id))
    call check(nf90_inq_varid(ncid, "wtsb", wtsb_id))
    call check(nf90_inq_varid(ncid, "wt_tot", wt_tot_id))
    call check(nf90_inq_varid(ncid, "wqle", wqle_id))
    call check(nf90_inq_varid(ncid, "wqsb", wqsb_id))
    call check(nf90_inq_varid(ncid, "wq_tot", wq_tot_id))
    call check(nf90_inq_varid(ncid, "drg_z_x", drg_z_x_id))
    call check(nf90_inq_varid(ncid, "drg_z_y", drg_z_y_id))
    call check(nf90_inq_varid(ncid, "drg_zs_x", drg_zs_x_id))
    call check(nf90_inq_varid(ncid, "drg_zs_y", drg_zs_y_id))
    call check(nf90_inq_varid(ncid, "englez", englez_id))
    call check(nf90_inq_varid(ncid, "eavg", eavg_id))
    call check(nf90_inq_varid(ncid, "t_rprod", t_rprod_id))
    call check(nf90_inq_varid(ncid, "t_sprod", t_sprod_id))
    call check(nf90_inq_varid(ncid, "t_buoy", t_buoy_id))
    call check(nf90_inq_varid(ncid, "t_diss", t_diss_id))
    call check(nf90_inq_varid(ncid, "t_wq", t_wq_id))
    call check(nf90_inq_varid(ncid, "t_wp", t_wp_id))
    call check(nf90_inq_varid(ncid, "t_tau", t_tau_id))
    call check(nf90_inq_varid(ncid, "t_tran", t_tran_id))
  end subroutine history_variables

  subroutine history_write(it)
    use pars, only: nnz, iqv, p_iter, p_err, eavg, surface_pressure
    use con_data, only: time, dt, utau, uwsfc, vwsfc, drg_x, drg_y, zi, wtsfc, tsfcc, grav, t00
    use con_stats, only: zz, divz, uxym, vxym, wxym, txym, ups, vps, wps, tps, &
                         uwcle, vwcle, wctle, wcube, wfour, tcube, &
                         wwle, wwsb, utle, vtle, utsb, vtsb, shrz, buyz, &
                         uwle, uwsb, uw_tot, vwle, vwsb, vw_tot, wtle, wtsb, wt_tot, &
                         uwsb_surface, vwsb_surface, wtsb_surface, rhxym, &
                         drg_z_x, drg_z_y, drg_zs_x, drg_zs_y, englez, &
                         t_rprod, t_sprod, t_buoy, t_diss, t_wq, t_wp, t_tau, t_tran
    use moisture, only: humidity_reference_state
    integer, intent(in) :: it
    integer :: k
    real :: air_temperature(nnz), level_pressure, exner_factor

    ! The Exner factor is uniform within each reference level.
    do k = 1, nnz
      call humidity_reference_state(zz(k), surface_pressure, grav, t00, level_pressure, exner_factor)
      air_temperature(k) = txym(k,1)*exner_factor
    end do

    call check(nf90_put_var(ncid, time_id, time, start=[record_index]))
    call check(nf90_put_var(ncid, dt_id, dt, start=[record_index]))
    call check(nf90_put_var(ncid, utau_id, utau, start=[record_index]))
    call check(nf90_put_var(ncid, uwsfc_id, uwsfc, start=[record_index]))
    call check(nf90_put_var(ncid, vwsfc_id, vwsfc, start=[record_index]))
    call check(nf90_put_var(ncid, drg_x_id, drg_x, start=[record_index]))
    call check(nf90_put_var(ncid, drg_y_id, drg_y, start=[record_index]))
    call check(nf90_put_var(ncid, zi_id, zi, start=[record_index]))
    call check(nf90_put_var(ncid, wtsfc_id, wtsfc(1), start=[record_index]))
    call check(nf90_put_var(ncid, tsfc_id, tsfcc(1), start=[record_index]))
    call check(nf90_put_var(ncid, qsfc_id, tsfcc(iqv), start=[record_index]))
    call check(nf90_put_var(ncid, wqsfc_id, wtsfc(iqv), start=[record_index]))
    call check(nf90_put_var(ncid, p_iter_id, p_iter, start=[record_index]))
    call check(nf90_put_var(ncid, p_err_id, p_err, start=[record_index]))
    call check(nf90_put_var(ncid, divgmax_id, maxval(divz(1:nnz)), start=[record_index]))
    call put_profile(uxym_id, uxym(1:nnz))
    call put_profile(vxym_id, vxym(1:nnz))
    call put_profile_on_file_grid(wxym_id, wxym(1:nnz), wxym_on_faces)
    call put_profile(txym_id, txym(1:nnz,1))
    call put_profile(tempxym_id, air_temperature)
    call put_profile(ups_id, ups(1:nnz))
    call put_profile(vps_id, vps(1:nnz))
    call put_profile_on_file_grid(wps_id, wps(1:nnz), wps_on_faces)
    call put_profile(tps_id, tps(1:nnz,1))
    call put_profile(qxym_id, txym(1:nnz,iqv))
    call put_profile(qps_id, tps(1:nnz,iqv))
    call put_profile(rhxym_id, rhxym(1:nnz))
    call put_profile(uwcle_id, uwcle(1:nnz))
    call put_profile(vwcle_id, vwcle(1:nnz))
    call put_profile(wctle_id, wctle(1:nnz,1))
    call put_profile(wcqle_id, wctle(1:nnz,iqv))
    call put_profile(wcube_id, wcube(1:nnz))
    call put_profile(wfour_id, wfour(1:nnz))
    call put_profile(tcube_id, tcube(1:nnz,1))
    call put_profile(qcube_id, tcube(1:nnz,iqv))
    call put_profile(utle_id, utle(1:nnz,1))
    call put_profile(vtle_id, vtle(1:nnz,1))
    call put_profile(uqle_id, utle(1:nnz,iqv))
    call put_profile(vqle_id, vtle(1:nnz,iqv))
    call put_profile(utsb_id, utsb(1:nnz,1))
    call put_profile(vtsb_id, vtsb(1:nnz,1))
    call put_profile(uqsb_id, utsb(1:nnz,iqv))
    call put_profile(vqsb_id, vtsb(1:nnz,iqv))
    call put_profile(shrz_id, shrz(1:nnz))
    call put_profile(buyz_id, [real(nf90_fill_double), buyz(1:nnz)])
    ! The no-through-flow condition makes the resolved surface flux zero.
    call put_profile(wwle_id, [0.0, wwle(1:nnz)])
    call put_profile(wwsb_id, [real(nf90_fill_double), wwsb(1:nnz)])
    call put_profile(uwle_id, [0.0, uwle(1:nnz)])
    call put_profile(uwsb_id, [uwsb_surface, uwsb(1:nnz)])
    call put_profile(uw_tot_id, [uwsb_surface, uw_tot(1:nnz)])
    call put_profile(vwle_id, [0.0, vwle(1:nnz)])
    call put_profile(vwsb_id, [vwsb_surface, vwsb(1:nnz)])
    call put_profile(vw_tot_id, [vwsb_surface, vw_tot(1:nnz)])
    call put_profile(wtle_id, [0.0, wtle(1:nnz,1)])
    call put_profile(wtsb_id, [wtsb_surface(1), wtsb(1:nnz,1)])
    call put_profile(wt_tot_id, [wtsb_surface(1), wt_tot(1:nnz,1)])
    call put_profile(wqle_id, [0.0, wtle(1:nnz,iqv)])
    call put_profile(wqsb_id, [wtsb_surface(iqv), wtsb(1:nnz,iqv)])
    call put_profile(wq_tot_id, [wtsb_surface(iqv), wt_tot(1:nnz,iqv)])
    call put_profile(drg_z_x_id, drg_z_x(1:nnz))
    call put_profile(drg_z_y_id, drg_z_y(1:nnz))
    call put_profile_on_file_grid(drg_zs_x_id, drg_zs_x(1:nnz), drg_zs_x_on_faces)
    call put_profile_on_file_grid(drg_zs_y_id, drg_zs_y(1:nnz), drg_zs_y_on_faces)
    call put_profile(englez_id, englez(1:nnz))
    call put_profile(eavg_id, eavg(1:nnz))
    call put_profile(t_rprod_id, [real(nf90_fill_double), t_rprod(1:nnz)])
    call put_profile(t_sprod_id, [real(nf90_fill_double), t_sprod(1:nnz)])
    call put_profile(t_buoy_id, [real(nf90_fill_double), t_buoy(1:nnz)])
    call put_profile_on_file_grid(t_diss_id, t_diss(1:nnz), t_diss_on_faces)
    call put_profile(t_wq_id, [real(nf90_fill_double), t_wq(1:nnz)])
    call put_profile(t_wp_id, [real(nf90_fill_double), t_wp(1:nnz)])
    call put_profile(t_tau_id, [real(nf90_fill_double), t_tau(1:nnz)])
    call put_profile(t_tran_id, [real(nf90_fill_double), t_tran(1:nnz)])
    call check(nf90_put_var(ncid, step_id, it, start=[record_index]))
    call check(nf90_sync(ncid))
    record_index = record_index + 1
  end subroutine history_write

  subroutine history_close
    call check(nf90_close(ncid))
  end subroutine history_close

  subroutine check_history_grid(name, expected)
    character(len=*), intent(in) :: name
    real, intent(in) :: expected(:)
    real :: stored(size(expected))
    integer :: dimid, length, varid

    call check(nf90_inq_dimid(ncid, name, dimid))
    call check(nf90_inquire_dimension(ncid, dimid, len=length))
    if (length /= size(expected)) call fail('History grid length differs from the checkpoint grid.')
    call check(nf90_inq_varid(ncid, name, varid))
    call check(nf90_get_var(ncid, varid, stored))
    if (any(stored /= expected)) call fail('History coordinates differ from the checkpoint grid.')
  end subroutine check_history_grid

  subroutine check_history_setting(name, expected)
    character(len=*), intent(in) :: name
    integer, intent(in) :: expected
    integer :: stored

    call check(nf90_get_att(ncid, nf90_global, name, stored))
    if (stored /= expected) call fail(trim(name)//' differs from the history file. Use a new output directory.')
  end subroutine check_history_setting

  subroutine define_real(name, units, description, dimids, varid)
    character(len=*), intent(in) :: name, units, description
    integer, intent(in) :: dimids(:)
    integer, intent(out) :: varid

    call check(nf90_def_var(ncid, name, nf90_double, dimids, varid))
    if (len_trim(units) > 0) call check(nf90_put_att(ncid, varid, "units", units))
    call check(nf90_put_att(ncid, varid, "long_name", description))
  end subroutine define_real

  logical function history_profile_on_faces(varid, zu_dim, zw_dim, time_dim) result(on_faces)
    integer, intent(in) :: varid, zu_dim, zw_dim, time_dim
    integer :: rank, dims(nf90_max_var_dims)
    character(len=nf90_max_name) :: name

    call check(nf90_inquire_variable(ncid, varid, name=name, ndims=rank, dimids=dims))
    if (rank /= 2) call fail('Unexpected dimensions for '//trim(name)//'. Use a new history file.')
    if (dims(2) /= time_dim .or. (dims(1) /= zu_dim .and. dims(1) /= zw_dim)) &
      call fail('Unexpected dimensions for '//trim(name)//'. Use a new history file.')
    on_faces = dims(1) == zw_dim
  end function history_profile_on_faces

  subroutine put_profile_on_file_grid(varid, values, on_faces)
    integer, intent(in) :: varid
    real, intent(in) :: values(:)
    logical, intent(in) :: on_faces

    ! Appending to a history keeps the existing variable layout and its surface padding.
    if (on_faces) then
      call put_profile(varid, [real(nf90_fill_double), values])
    else
      call put_profile(varid, values)
    end if
  end subroutine put_profile_on_file_grid

  subroutine put_profile(varid, values)
    integer, intent(in) :: varid
    real, intent(in) :: values(:)
    call check(nf90_put_var(ncid, varid, values, start=[1, record_index]))
  end subroutine put_profile

  subroutine check(status)
    integer, intent(in) :: status
    if (status /= nf90_noerr) call fail(nf90_strerror(status))
  end subroutine check

  subroutine fail(message)
    character(len=*), intent(in) :: message
    integer :: mpi_error

    write(error_unit, '(a)') 'NetCDF history: '//trim(message)
    call MPI_Abort(MPI_COMM_WORLD, 1, mpi_error)
  end subroutine fail
end module netcdf_io
