module probe_io
  use iso_fortran_env, only: error_unit
  use mpi, only: MPI_Abort, MPI_COMM_WORLD, MPI_REAL8, MPI_SUCCESS, MPI_SUM
  use netcdf
  use pars, only: case, height_above_wave, i_root, iqv, iti, iys, iye, izs, ize, &
                  l_root, nnz, path_seed, probe_i, probe_j, surface_pressure
  use fields, only: bndy_t, t, u, v, w, xgrid, ygrid, zgrid_u
  use con_data, only: dt, grav, t00, time
  use con_stats, only: zz
  use moisture, only: humidity_reference_state, rh
  implicit none
  private
  public :: probe_open, probe_write, probe_close

  integer, parameter :: theta_field = 4, qv_field = 5, zeta_field = 6
  integer, parameter :: rh_field = 7, z_phys_field = 8, nfields = 8
  integer, parameter :: availability = nfields + 1, wave_height = nfields + 2
  integer, parameter :: wave_following = 1, fixed_z = 2, nmodes = 2
  character(len=5), parameter :: suffixes(nmodes) = [character(len=5) :: '_zeta', '_z']
  character(len=36), parameter :: height_references(nmodes) = [character(len=36) :: &
    'fixed height above the wave', 'fixed height above mean sea level']
  character(len=8), parameter :: field_names(nfields) = [character(len=8) :: &
    'u', 'v', 'w', 'theta', 'qv', 'zeta', 'rh', 'z_phys']
  character(len=8), parameter :: field_units(nfields) = [character(len=8) :: &
    'm s-1', 'm s-1', 'm s-1', 'K', 'kg kg-1', 'm', '%', 'm']
  character(len=56), parameter :: field_descriptions(nfields) = [character(len=56) :: &
    'Cartesian streamwise velocity', 'Cartesian spanwise velocity', 'Cartesian vertical velocity', &
    'Potential temperature', 'Specific humidity', 'Computational height of the probe', &
    'Relative humidity using reference-state pressure', 'Physical height of the probe']

  integer, allocatable :: selected_i(:), selected_j(:)
  real, allocatable :: heights(:)
  integer :: ncid = -1, record_index, step_id, time_id, surface_id, field_ids(nfields,nmodes)

contains

  subroutine probe_open
    character(len=:), allocatable :: path
    character(len=3) :: stored_case
    logical :: append_file
    integer :: create_mode, time_dim, i_dim, j_dim, height_dim, dims(4)
    integer :: i_id, j_id, x_id, y_id, height_id, mode, field, last_step

    call select_probes
    path = trim(path_seed)//'/cm1out_probe.nc'
    inquire(file=path, exist=append_file)
    append_file = append_file .and. iti > 0
    if (append_file) then
      call check(nf90_open(path, nf90_write, ncid))
      call check(nf90_get_att(ncid, nf90_global, 'case', stored_case))
      if (stored_case /= case) call fail('File belongs to a different case. Use a new output directory.')
    else
      create_mode = merge(nf90_clobber, nf90_noclobber, iti == 0)
      call check(nf90_create(path, ior(create_mode, nf90_64bit_offset), ncid))
      call check(nf90_put_att(ncid, nf90_global, 'case', case))
      call check(nf90_put_att(ncid, nf90_global, 'sampling', &
        'Linear interpolation between physical cell centers after RK stage 3'))
    end if

    call bind_dimension('time', nf90_unlimited, time_dim)
    call bind_dimension('probe_i', size(selected_i), i_dim)
    call bind_dimension('probe_j', size(selected_j), j_dim)
    call bind_dimension('height_above_wave', size(heights), height_dim)
    call bind_variable('time', nf90_double, [time_dim], 's', 'Model time at the end of the sampled step', time_id)
    call bind_variable('step', nf90_int, [time_dim], '1', 'Completed model step', step_id)
    call bind_variable('probe_i', nf90_int, [i_dim], '1', 'Selected 1-based x index', i_id)
    call bind_variable('probe_j', nf90_int, [j_dim], '1', 'Selected 1-based y index', j_id)
    call bind_variable('x', nf90_double, [i_dim], 'm', 'Physical x coordinate', x_id)
    call bind_variable('y', nf90_double, [j_dim], 'm', 'Physical y coordinate', y_id)
    call bind_variable('height_above_wave', nf90_double, [height_dim], 'm', &
                       'Nominal height above the wave (_zeta) or mean sea level (_z)', height_id)
    call bind_variable('surface_height', nf90_double, [i_dim, j_dim, time_dim], 'm', 'Local wave elevation', surface_id)
    dims = [height_dim, i_dim, j_dim, time_dim]
    do mode = 1, nmodes
      do field = 1, nfields
        call bind_variable(trim(field_names(field))//trim(suffixes(mode)), nf90_double, dims, field_units(field), &
                           field_descriptions(field), field_ids(field,mode))
        if (.not. append_file) then
          call check(nf90_put_att(ncid, field_ids(field,mode), 'height_reference', trim(height_references(mode))))
          call check(nf90_put_att(ncid, field_ids(field,mode), '_FillValue', nf90_fill_double))
        end if
      end do
    end do

    if (append_file) then
      call check(nf90_inquire_dimension(ncid, time_dim, len=record_index))
      if (record_index > 0) then
        call check(nf90_get_var(ncid, step_id, last_step, start=[record_index]))
        if (last_step < 1) call fail('File ends with an incomplete record. Use a new output directory.')
        if (last_step > iti) call fail('File extends past the checkpoint. Use a new output directory.')
      end if
      record_index = record_index + 1
      call check_coordinate(i_id, real(selected_i))
      call check_coordinate(j_id, real(selected_j))
      call check_coordinate(x_id, xgrid(selected_i))
      call check_coordinate(y_id, ygrid(selected_j))
      call check_coordinate(height_id, heights)
    else
      call check(nf90_enddef(ncid))
      call check(nf90_put_var(ncid, i_id, selected_i))
      call check(nf90_put_var(ncid, j_id, selected_j))
      call check(nf90_put_var(ncid, x_id, xgrid(selected_i)))
      call check(nf90_put_var(ncid, y_id, ygrid(selected_j)))
      call check(nf90_put_var(ncid, height_id, heights))
      record_index = 1
    end if

  contains

    subroutine bind_dimension(name, length, dimid)
      character(len=*), intent(in) :: name
      integer, intent(in) :: length
      integer, intent(out) :: dimid
      integer :: stored_length

      if (append_file) then
        call check(nf90_inq_dimid(ncid, name, dimid))
        if (length == nf90_unlimited) return
        call check(nf90_inquire_dimension(ncid, dimid, len=stored_length))
        if (stored_length /= length) call fail('Probe selections changed. Use a new output directory.')
      else
        call check(nf90_def_dim(ncid, name, length, dimid))
      end if
    end subroutine bind_dimension

    subroutine bind_variable(name, xtype, dims, units, description, varid)
      character(len=*), intent(in) :: name, units, description
      integer, intent(in) :: xtype, dims(:)
      integer, intent(out) :: varid
      integer :: status

      if (append_file) then
        status = nf90_inq_varid(ncid, trim(name), varid)
        if (status == nf90_enotvar) call fail('Missing '//trim(name)//'. Use a new output directory.')
        call check(status)
      else
        call check(nf90_def_var(ncid, trim(name), xtype, dims, varid))
        call check(nf90_put_att(ncid, varid, 'units', trim(units)))
        call check(nf90_put_att(ncid, varid, 'long_name', trim(description)))
      end if
    end subroutine bind_variable

    subroutine check_coordinate(varid, expected)
      integer, intent(in) :: varid
      real, intent(in) :: expected(:)
      real :: stored(size(expected))

      call check(nf90_get_var(ncid, varid, stored))
      if (any(stored /= expected)) call fail('Probe coordinates changed. Use a new output directory.')
    end subroutine check_coordinate

  end subroutine probe_open

  subroutine probe_write(it)
    integer, intent(in) :: it
    integer :: a, b, h, i, j, nh, ni, mode, field, ierr
    real :: pressure, exner, surface
    real, allocatable :: local(:,:,:,:), samples(:,:,:,:)
    external :: MPI_Reduce

    if (.not. allocated(heights)) call select_probes
    nh = size(heights)
    ni = size(selected_i)
    allocate(local(nh,ni,wave_height,nmodes), samples(nh,ni,wave_height,nmodes))

    ! Process one y selection at a time to limit buffer size for large lists.
    do b = 1, size(selected_j)
      j = selected_j(b)
      local = 0.0
      if (j >= iys .and. j <= iye) then
        do a = 1, ni
          i = selected_i(a)
          ! The surface used to construct zgrid_u is available in every vertical slab.
          surface = bndy_t(i,j,2)
          if (izs == 1) local(1,a,wave_height,wave_following) = surface
          call sample_column(i, j, surface, surface, local(:,a,:,wave_following))
          call sample_column(i, j, surface, 0.0, local(:,a,:,fixed_z))
        end do
      end if
      call MPI_Reduce(local, samples, size(local), MPI_REAL8, MPI_SUM, i_root, MPI_COMM_WORLD, ierr)
      if (ierr /= MPI_SUCCESS) call fail('MPI probe reduction failed.')
      if (.not. l_root) cycle

      call check(nf90_put_var(ncid, surface_id, samples(1,:,wave_height,wave_following), &
                             start=[1, b, record_index], count=[ni, 1, 1]))
      do mode = 1, nmodes
        do a = 1, ni
          surface = samples(1,a,wave_height,wave_following)
          do h = 1, nh
            if (samples(h,a,availability,mode) == 1.0) then
              call humidity_reference_state(samples(h,a,zeta_field,mode), surface_pressure, grav, t00, pressure, exner)
              samples(h,a,rh_field,mode) = rh(samples(h,a,qv_field,mode), samples(h,a,theta_field,mode)*exner, pressure)
            else
              samples(h,a,1:rh_field,mode) = nf90_fill_double
            end if
            if (mode == wave_following) then
              samples(h,a,z_phys_field,mode) = surface + heights(h)
            else if (heights(h) > surface) then
              samples(h,a,z_phys_field,mode) = heights(h)
            else
              samples(h,a,z_phys_field,mode) = nf90_fill_double
            end if
          end do
        end do
        do field = 1, nfields
          call check(nf90_put_var(ncid, field_ids(field,mode), samples(:,:,field,mode), &
                                 start=[1, 1, b, record_index], count=[nh, ni, 1, 1]))
        end do
      end do
    end do

    if (l_root) then
      call check(nf90_put_var(ncid, time_id, time + dt, start=[record_index]))
      ! Write the step number last to mark a complete record.
      call check(nf90_put_var(ncid, step_id, it, start=[record_index]))
      call check(nf90_sync(ncid))
      record_index = record_index + 1
    end if
  end subroutine probe_write

  subroutine sample_column(i, j, surface, reference_height, values)
    integer, intent(in) :: i, j
    real, intent(in) :: surface, reference_height
    real, intent(inout) :: values(:,:)
    integer :: h, k
    real :: lower, upper, weight

    do h = 1, size(heights)
      if (heights(h) <= surface - reference_height) cycle
      do k = max(1, izs-1), min(ize, nnz-1)
        lower = zgrid_u(i,j,k) - reference_height
        upper = zgrid_u(i,j,k+1) - reference_height
        if (upper <= lower .or. heights(h) < lower .or. heights(h) > upper) cycle
        ! Interior centers belong to the interval that starts there. Include the last center too.
        if (heights(h) == upper .and. k < nnz-1) cycle
        weight = (heights(h) - lower) / (upper - lower)

        ! Use halo geometry to bracket across slabs, but take field values only from their owners.
        if (k >= izs) then
          values(h,1:zeta_field) = (1.0 - weight)*center_values(i, j, k)
          values(h,availability) = 1.0
        end if
        if (k < ize) values(h,1:zeta_field) = values(h,1:zeta_field) + weight*center_values(i, j, k+1)
        exit
      end do
    end do
  end subroutine sample_column

  function center_values(i, j, k) result(values)
    integer, intent(in) :: i, j, k
    real :: values(zeta_field)

    values = [u(i,j,k), v(i,j,k), w(i,j,k), t(i,j,1,k), t(i,j,iqv,k), zz(k)]
  end function center_values

  subroutine select_probes
    selected_i = pack(probe_i, probe_i > 0)
    selected_j = pack(probe_j, probe_j > 0)
    heights = pack(height_above_wave, height_above_wave > 0.0)
  end subroutine select_probes

  subroutine probe_close
    if (ncid < 0) return
    call check(nf90_close(ncid))
    ncid = -1
  end subroutine probe_close

  subroutine check(status)
    integer, intent(in) :: status

    if (status /= nf90_noerr) call fail(nf90_strerror(status))
  end subroutine check

  subroutine fail(message)
    character(len=*), intent(in) :: message
    integer :: ierr

    write(error_unit, '(a)') 'cm1out_probe.nc: '//trim(message)
    call MPI_Abort(MPI_COMM_WORLD, 1, ierr)
  end subroutine fail
end module probe_io
