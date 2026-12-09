module viz_io
  use iso_fortran_env, only: error_unit, real32
  use mpi, only: MPI_Abort, MPI_COMM_WORLD, MPI_REAL4, MPI_SUCCESS
  use netcdf
  use pars, only: case, i_root, iti, iy_s, iy_e, iz_s, iz_e, l_root, myid, nnx, nny, nnz, &
                  numprocs, path_seed, pxym, viz_i, viz_j, viz_k, iqv, nscl, surface_pressure
  use fields, only: e, gm, hdot_t, p, t, u, u_orbit, v, v_orbit, w, w_orbit, wf, &
                    xgrid, ygrid, zgrid_u, zgrid_w
  use con_data, only: amonin, c23, dt, grav, t00, time, utau, zi
  use con_stats, only: zz
  use moisture, only: rh, humidity_reference_state
  implicit none
  private
  public :: viz_write, viz_close

  integer, parameter :: xy = 1, xz = 2, yz = 3
  integer, parameter :: normal_axis(3) = [3, 2, 1]
  integer, parameter :: plane_axes(2,3) = reshape([1, 2, 1, 3, 2, 3], [2, 3])
  character(len=2), parameter :: suffix(3) = ['xy', 'xz', 'yz']
  character(len=4), parameter :: index_name(3) = ['k_xy', 'j_xz', 'i_yz']
  character(len=7), parameter :: position_name(3) = [character(len=7) :: 'zeta_xy', 'y_xz', 'x_yz']

  integer, parameter :: nflow = 11, nsurface = 7
  character(len=24), parameter :: flow_name(nflow) = [character(len=24) :: &
    'u', 'v', 'w', 'theta', 'qv', 'rh', 'pressure_perturbation', &
    'grid_speed', 'vertical_flux_velocity', 'z_phys', 'z_face']
  character(len=8), parameter :: flow_units(nflow) = [character(len=8) :: &
    'm s-1', 'm s-1', 'm s-1', 'K', 'kg kg-1', '%', 'm2 s-2', 'm s-1', 'm s-1', 'm', 'm']
  character(len=76), parameter :: flow_description(nflow) = [character(len=76) :: &
    'Cartesian streamwise velocity', 'Cartesian spanwise velocity', 'Cartesian vertical velocity', &
    'Potential temperature', 'Specific humidity', 'Relative humidity using reference-level pressure', &
    'Kinematic pressure diagnostic p - pxym - (2/3)e', &
    'Vertical grid speed at the upper cell face', 'Contravariant vertical flux velocity at the upper cell face', &
    'Physical height of the cell center', 'Physical height of the upper cell face']

  character(len=28), parameter :: surface_name(nsurface) = [character(len=28) :: &
    'surface_height', 'surface_grid_speed', 'u_orbit', 'v_orbit', 'w_orbit', &
    'surface_pressure_stress_x', 'surface_pressure_stress_y']
  character(len=8), parameter :: surface_units(nsurface) = [character(len=8) :: &
    'm', 'm s-1', 'm s-1', 'm s-1', 'm s-1', 'm2 s-2', 'm2 s-2']
  character(len=72), parameter :: surface_description(nsurface) = [character(len=72) :: &
    'Physical wave surface height', 'Surface height rate used by the grid-speed calculation', &
    'Streamwise orbital velocity', 'Spanwise orbital velocity', 'Vertical orbital velocity', &
    'Streamwise surface pressure stress diagnostic -p (1/J) zeta_x', &
    'Spanwise surface pressure stress diagnostic -p (1/J) zeta_y']

  type :: slice_selection
    integer, allocatable :: indices(:)
    integer :: index_id, position_id
    integer :: field_ids(nflow)
  end type slice_selection

  type(slice_selection) :: slices(3)
  integer :: ncid = -1, record_index
  integer :: step_id, time_id, dt_id, zi_id, utau_id, amonin_id
  integer :: surface_ids(nsurface)
  logical :: initialized = .false.

contains

  subroutine viz_write(it)
    integer, intent(in) :: it
    integer :: orientation, section, field
    real(real32), allocatable :: plane(:,:,:)

    if (.not. initialized) then
      slices(xy)%indices = pack(viz_k, viz_k > 0)
      slices(xz)%indices = pack(viz_j, viz_j > 0)
      slices(yz)%indices = pack(viz_i, viz_i > 0)
      if (l_root) call open_viz
      initialized = .true.
    end if

    if (l_root) then
      call check(nf90_put_var(ncid, time_id, time, start=[record_index]))
      call check(nf90_put_var(ncid, dt_id, dt, start=[record_index]))
      call check(nf90_put_var(ncid, zi_id, zi, start=[record_index]))
      call check(nf90_put_var(ncid, utau_id, utau, start=[record_index]))
      call check(nf90_put_var(ncid, amonin_id, amonin, start=[record_index]))
    end if

    do orientation = xy, yz
      do section = 1, size(slices(orientation)%indices)
        call gather_plane(orientation, slices(orientation)%indices(section), .false., plane)
        if (.not. l_root) cycle
        do field = 1, nflow
          call check(nf90_put_var(ncid, slices(orientation)%field_ids(field), plane(field,:,:), &
                     start=[1, 1, section, record_index], count=[size(plane,2), size(plane,3), 1, 1]))
        end do
      end do
    end do

    ! The first vertical slab owns the surface. Its tiles are the same as for an XY cut at k=1.
    call gather_plane(xy, 1, .true., plane)
    if (l_root) then
      do field = 1, nsurface
        call check(nf90_put_var(ncid, surface_ids(field), plane(field,:,:), &
                   start=[1, 1, record_index], count=[nnx, nny, 1]))
      end do
      ! Mark the record complete only after the coordinates and all fields have been written.
      call check(nf90_put_var(ncid, step_id, it, start=[record_index]))
      call check(nf90_sync(ncid))
      record_index = record_index + 1
    end if
  end subroutine viz_write

  subroutine gather_plane(orientation, grid_index, surface, plane)
    integer, intent(in) :: orientation, grid_index
    logical, intent(in) :: surface
    real(real32), allocatable, intent(out) :: plane(:,:,:)
    real(real32), allocatable :: local(:), received(:)
    integer :: counts(0:numprocs-1), offsets(0:numprocs-1)
    integer :: lower(2), upper(2), extent(2), dims(2), grid_shape(3), point(3)
    integer :: nfields, send_count, total, rank, a, b, i, j, k, first, last, ierr
    real :: level_pressure, exner_factor, rh_value
    ! Use the external binding for MPI modules that omit this collective.
    external :: MPI_Gatherv

    nfields = merge(nsurface, nflow, surface)
    call tile_bounds(orientation, grid_index, myid, lower, upper)
    extent = upper - lower + 1
    send_count = nfields * product(extent)
    allocate(local(max(1,send_count)))

    point(normal_axis(orientation)) = grid_index
    first = 1
    do b = lower(2), upper(2)
      point(plane_axes(2,orientation)) = b
      ! The vertical index is fixed for XY and shared by each row of XZ and YZ.
      k = point(3)
      if (.not. surface) &
        call humidity_reference_state(zz(k), surface_pressure, grav, t00, level_pressure, exner_factor)
      do a = lower(1), upper(1)
        point(plane_axes(1,orientation)) = a
        i = point(1)
        j = point(2)
        last = first + nfields - 1
        if (surface) then
          ! Use the active lower mesh face so the waterline matches z_phys.
          local(first:last) = real([zgrid_w(i,j,0,1), hdot_t(i,j,1), &
            u_orbit(i,j), v_orbit(i,j), w_orbit(i,j), &
            -p(i,j,1)*gm(i,j,1,2)*gm(i,j,1,1), -p(i,j,1)*gm(i,j,1,3)*gm(i,j,1,1)], real32)
        else
          rh_value = rh(t(i,j,iqv,k), t(i,j,1,k)*exner_factor, level_pressure)
          local(first:last) = real([u(i,j,k), v(i,j,k), w(i,j,k), t(i,j,1,k), t(i,j,iqv,k), rh_value, &
            p(i,j,k)-pxym(k)-c23*e(i,j,k), gm(i,j,k,5), wf(i,j,k), zgrid_u(i,j,k), zgrid_w(i,j,k,1)], real32)
        end if
        first = last + 1
      end do
    end do

    total = 0
    counts = 0
    offsets = 0
    if (l_root) then
      do rank = 0, numprocs-1
        call tile_bounds(orientation, grid_index, rank, lower, upper)
        counts(rank) = nfields * product(upper - lower + 1)
        offsets(rank) = total
        total = total + counts(rank)
      end do
    end if
    allocate(received(max(1,total)))
    call MPI_Gatherv(local, send_count, MPI_REAL4, received, counts, offsets, MPI_REAL4, i_root, MPI_COMM_WORLD, ierr)
    if (ierr /= MPI_SUCCESS) call fail('MPI slice gather failed')
    if (.not. l_root) return

    grid_shape = [nnx, nny, nnz]
    dims = grid_shape(plane_axes(:,orientation))
    if (total /= nfields * product(dims)) call fail('MPI tiles do not cover the requested plane')
    allocate(plane(nfields, dims(1), dims(2)))
    do rank = 0, numprocs-1
      if (counts(rank) == 0) cycle
      call tile_bounds(orientation, grid_index, rank, lower, upper)
      extent = upper - lower + 1
      first = offsets(rank) + 1
      last = offsets(rank) + counts(rank)
      plane(:,lower(1):upper(1),lower(2):upper(2)) = reshape(received(first:last), [nfields, extent])
    end do
  end subroutine gather_plane

  subroutine tile_bounds(orientation, grid_index, rank, lower, upper)
    integer, intent(in) :: orientation, grid_index, rank
    integer, intent(out) :: lower(2), upper(2)
    integer :: first(3), last(3), normal

    first = [1, iy_s(rank), iz_s(rank)]
    last = [nnx, iy_e(rank), iz_e(rank)]
    normal = normal_axis(orientation)
    lower = first(plane_axes(:,orientation))
    upper = last(plane_axes(:,orientation))
    if (grid_index < first(normal) .or. grid_index > last(normal)) upper = lower - 1
  end subroutine tile_bounds

  subroutine open_viz
    character(len=:), allocatable :: path
    character(len=3) :: stored_case
    logical :: append_file
    integer :: axis_dims(3), axis_ids(3), time_dim, plane_dim, dims(4)
    integer :: orientation, field, nplanes, status, last_step, scalar_count, create_mode
    integer, allocatable :: stored_indices(:)

    path = trim(path_seed)//'/viz.nc'
    inquire(file=path, exist=append_file)
    append_file = append_file .and. iti > 0
    if (append_file) then
      call check(nf90_open(path, nf90_write, ncid))
      call check(nf90_get_att(ncid, nf90_global, 'case', stored_case))
      if (stored_case /= case) call fail('viz.nc belongs to a different case. Use a new output directory.')
      call check(nf90_get_att(ncid, nf90_global, 'scalar_count', scalar_count))
      if (scalar_count /= nscl) call fail('viz.nc has a different scalar count. Use a new output directory.')
    else
      create_mode = merge(nf90_clobber, nf90_noclobber, iti == 0)
      call check(nf90_create(path, ior(create_mode, nf90_64bit_offset), ncid))
      call check(nf90_put_att(ncid, nf90_global, 'case', case))
      call check(nf90_put_att(ncid, nf90_global, 'scalar_count', nscl))
      call check(nf90_put_att(ncid, nf90_global, 'sampling', &
        'Fields after RK stage 3 on the physical grid used for that step'))
    end if

    call bind_dimension('time', nf90_unlimited, append_file, time_dim)
    call bind_dimension('x', nnx, append_file, axis_dims(1))
    call bind_dimension('y', nny, append_file, axis_dims(2))
    call bind_dimension('zeta', nnz, append_file, axis_dims(3))

    call bind_variable('step', nf90_int, [time_dim], '1', 'Completed model step', append_file, step_id)
    call bind_variable('time', nf90_double, [time_dim], 's', 'Simulation clock at the start of the completed step', &
                       append_file, time_id)
    call bind_variable('dt', nf90_double, [time_dim], 's', 'Time step used for the completed step', append_file, dt_id)
    call bind_variable('zi', nf90_double, [time_dim], 'm', 'Boundary layer height', append_file, zi_id)
    call bind_variable('utau', nf90_double, [time_dim], 'm s-1', 'Friction velocity from surface shear', append_file, utau_id)
    call bind_variable('amonin', nf90_double, [time_dim], 'm', 'Obukhov length', append_file, amonin_id)
    call bind_variable('x', nf90_double, [axis_dims(1)], 'm', 'Physical x coordinate', append_file, axis_ids(1))
    call bind_variable('y', nf90_double, [axis_dims(2)], 'm', 'Physical y coordinate', append_file, axis_ids(2))
    call bind_variable('zeta', nf90_double, [axis_dims(3)], 'm', 'Computational cell-center height', &
                       append_file, axis_ids(3))

    do orientation = xy, yz
      nplanes = size(slices(orientation)%indices)
      if (nplanes == 0) then
        if (append_file) then
          status = nf90_inq_dimid(ncid, suffix(orientation)//'_plane', plane_dim)
          if (status == nf90_noerr) call fail('Slice selections differ from viz.nc. Use a new output directory.')
          if (status /= nf90_ebaddim) call check(status)
        end if
        cycle
      end if
      call bind_dimension(suffix(orientation)//'_plane', nplanes, append_file, plane_dim)
      call bind_variable(index_name(orientation), nf90_int, [plane_dim], '1', 'Selected 1-based grid index', &
                         append_file, slices(orientation)%index_id)
      call bind_variable(position_name(orientation), nf90_double, [plane_dim], 'm', 'Selected slice coordinate', &
                         append_file, slices(orientation)%position_id)
      dims = [axis_dims(plane_axes(:,orientation)), plane_dim, time_dim]
      do field = 1, nflow
        call bind_variable(trim(flow_name(field))//'_'//suffix(orientation), nf90_float, dims, &
                           flow_units(field), flow_description(field), append_file, slices(orientation)%field_ids(field))
      end do
      if (.not. append_file) then
        do field = 1, 7
          call check(nf90_put_att(ncid, slices(orientation)%field_ids(field), &
                                  'coordinates', trim(position_name(orientation))//' z_phys_'//suffix(orientation)))
        end do
        do field = 8, 9
          call check(nf90_put_att(ncid, slices(orientation)%field_ids(field), &
                                  'coordinates', trim(position_name(orientation))//' z_face_'//suffix(orientation)))
        end do
      end if
    end do

    do field = 1, nsurface
      call bind_variable(trim(surface_name(field)), nf90_float, [axis_dims(1:2), time_dim], surface_units(field), &
                         surface_description(field), append_file, surface_ids(field))
    end do

    if (append_file) then
      call check(nf90_inquire_dimension(ncid, time_dim, len=record_index))
      if (record_index > 0) then
        call check(nf90_get_var(ncid, step_id, last_step, start=[record_index]))
        if (last_step < 1) call fail('viz.nc ends with an incomplete record. Use a new output directory.')
        if (last_step > iti) call fail('viz.nc extends past the checkpoint. Use a new output directory.')
      end if
      record_index = record_index + 1

      call check_coordinate(axis_ids(1), xgrid(1:nnx))
      call check_coordinate(axis_ids(2), ygrid(1:nny))
      call check_coordinate(axis_ids(3), zz(1:nnz))
      do orientation = xy, yz
        nplanes = size(slices(orientation)%indices)
        if (nplanes == 0) cycle
        allocate(stored_indices(nplanes))
        call check(nf90_get_var(ncid, slices(orientation)%index_id, stored_indices))
        if (any(stored_indices /= slices(orientation)%indices)) &
          call fail('Slice selections differ from viz.nc. Use a new output directory.')
        deallocate(stored_indices)
      end do
    else
      call check(nf90_enddef(ncid))
      call check(nf90_put_var(ncid, axis_ids(1), xgrid(1:nnx)))
      call check(nf90_put_var(ncid, axis_ids(2), ygrid(1:nny)))
      call check(nf90_put_var(ncid, axis_ids(3), zz(1:nnz)))
      do orientation = xy, yz
        if (size(slices(orientation)%indices) == 0) cycle
        call check(nf90_put_var(ncid, slices(orientation)%index_id, slices(orientation)%indices))
        select case (orientation)
        case (xy)
          call check(nf90_put_var(ncid, slices(xy)%position_id, zz(slices(xy)%indices)))
        case (xz)
          call check(nf90_put_var(ncid, slices(xz)%position_id, ygrid(slices(xz)%indices)))
        case (yz)
          call check(nf90_put_var(ncid, slices(yz)%position_id, xgrid(slices(yz)%indices)))
        end select
      end do
      record_index = 1
    end if
  end subroutine open_viz

  subroutine bind_dimension(name, length, exists, dimid)
    character(len=*), intent(in) :: name
    integer, intent(in) :: length
    logical, intent(in) :: exists
    integer, intent(out) :: dimid
    integer :: stored_length, status

    if (exists) then
      status = nf90_inq_dimid(ncid, name, dimid)
      if (status == nf90_ebaddim) call fail('Grid or slice dimensions differ from viz.nc. Use a new output directory.')
      call check(status)
      if (length /= nf90_unlimited) then
        call check(nf90_inquire_dimension(ncid, dimid, len=stored_length))
        if (length /= stored_length) call fail('Grid or slice dimensions differ from viz.nc. Use a new output directory.')
      end if
    else
      call check(nf90_def_dim(ncid, name, length, dimid))
    end if
  end subroutine bind_dimension

  subroutine bind_variable(name, xtype, dims, units, description, exists, varid)
    character(len=*), intent(in) :: name, units, description
    integer, intent(in) :: xtype, dims(:)
    logical, intent(in) :: exists
    integer, intent(out) :: varid

    if (exists) then
      call check(nf90_inq_varid(ncid, name, varid))
    else
      call check(nf90_def_var(ncid, name, xtype, dims, varid))
      call check(nf90_put_att(ncid, varid, 'units', trim(units)))
      call check(nf90_put_att(ncid, varid, 'long_name', trim(description)))
    end if
  end subroutine bind_variable

  subroutine check_coordinate(varid, expected)
    integer, intent(in) :: varid
    real, intent(in) :: expected(:)
    real :: stored(size(expected))

    call check(nf90_get_var(ncid, varid, stored))
    if (any(stored /= expected)) call fail('Grid coordinates differ from viz.nc. Use a new output directory.')
  end subroutine check_coordinate

  subroutine viz_close
    if (ncid < 0) return
    call check(nf90_close(ncid))
    ncid = -1
  end subroutine viz_close

  subroutine check(status)
    integer, intent(in) :: status

    if (status /= nf90_noerr) call fail(nf90_strerror(status))
  end subroutine check

  subroutine fail(message)
    character(len=*), intent(in) :: message
    integer :: ierr

    write(error_unit, '(a)') 'NetCDF viz: '//trim(message)
    call MPI_Abort(MPI_COMM_WORLD, 1, ierr)
  end subroutine fail
end module viz_io
