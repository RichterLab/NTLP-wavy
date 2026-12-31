module droplets
  use iso_fortran_env, only: error_unit
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use mpi, only: MPI_Abort, MPI_COMM_WORLD, MPI_INTEGER, MPI_REAL8, MPI_SUM, MPI_SUCCESS, MPI_STATUS_SIZE
  use netcdf
  use pars, only: i_root, l_root, myid, ncpu_s, nnx, nny, nnz, numprocs, &
                  iys, iye, izs, ize, mxs, mxe, iy_s, iy_e, iz_s, iz_e, mx_s, mx_e, path_seed, &
                  particle_count, particle_position, particle_velocity, particle_radius
  use con_data, only: dx, dy, grav, xl, yl, zl
  use con_stats, only: zz
  use fields, only: u, v, w
  implicit none
  private
  public :: droplets_init, droplets_step, droplets_close

  ! Intel MPI's mpi module may omit these interfaces. Use the external Fortran bindings.
  external :: MPI_Allreduce, MPI_Alltoall, MPI_Alltoallv, MPI_Gather, MPI_Gatherv, MPI_Sendrecv

  integer, parameter :: active = 0, wall_contact = 1, lid_contact = 2
  ! A migration record holds position, velocity and a 32-bit ID (exact in MPI_REAL8).
  integer, parameter :: particle_fields = 7, id_field = 7
  integer, parameter :: sample_fields = 9, time_field = 8, status_field = 9
  real, parameter :: water_density = 1025.0, air_dynamic_viscosity = 1.8e-5
  integer, allocatable :: x_tile(:), y_tile(:)
  real, allocatable :: owned(:,:), wind_ext(:,:,:,:)
  logical :: have_particles = .false.
  real :: relaxation_time

  integer :: ncid = -1, next_record = 1
  integer :: id_var, step_var, time_var, position_var(3), velocity_var(3), radius_var, status_var

contains

  subroutine droplets_init(step, model_time)
    integer, intent(in) :: step
    real, intent(in) :: model_time
    real :: seeds(particle_fields,particle_count), samples(sample_fields,particle_count), point(3)
    integer :: rank, id, local_count

    allocate(x_tile(nnx), y_tile(nny))
    do rank = 0, numprocs-1, ncpu_s
      x_tile(mx_s(rank):mx_e(rank)) = rank
    end do
    do rank = 0, ncpu_s-1
      y_tile(iy_s(rank):iy_e(rank)) = rank
    end do

    local_count = 0
    do id = 1, particle_count
      point = particle_position(:,id)
      point(1) = wrap(point(1), xl)
      point(2) = wrap(point(2), yl)
      if (horizontal_owner(point) /= myid) cycle
      local_count = local_count + 1
      seeds(:,local_count) = [point, particle_velocity(:,id), real(id)]
    end do
    owned = seeds(:,1:local_count)
    have_particles = .true.
    allocate(wind_ext(nnz,iys:iye+1,mxs:mxe+1,3))

    relaxation_time = 2.0 * water_density * particle_radius**2 / (9.0 * air_dynamic_viscosity)
    if (.not. ieee_is_finite(relaxation_time) .or. relaxation_time <= 0.0) then
      call fail('Particle radius must give a finite, positive Stokes relaxation time')
    end if

    samples(1:particle_fields,1:local_count) = owned
    samples(time_field,1:local_count) = model_time
    samples(status_field,1:local_count) = real(active)
    if (l_root) call open_trajectories
    call write_samples(step, samples(:,1:local_count), particle_count)
  end subroutine droplets_init

  subroutine droplets_step(step, model_time, dt, snapshot)
    integer, intent(in) :: step
    real, intent(in) :: model_time, dt
    logical, intent(in) :: snapshot
    real, allocatable :: sample(:,:)
    integer, allocatable :: destination(:)
    real :: duration
    integer :: local_samples, local_totals(3), totals(3), id, state, ierr

    if (.not. have_particles) return
    if (.not. ieee_is_finite(dt) .or. dt <= 0.0) call fail('Droplet step requires finite, positive dt')
    allocate(sample(sample_fields,size(owned,2)), destination(size(owned,2)))
    call fill_wind_ext
    local_samples = 0
    destination = -1
    do id = 1, size(owned,2)
      call advance_droplet(owned(1:3,id), owned(4:6,id), dt, duration, state)
      if (state == active) destination(id) = horizontal_owner(owned(1:3,id))
      if (snapshot .or. state /= active) then
        local_samples = local_samples + 1
        sample(:,local_samples) = [owned(:,id), model_time + duration, real(state)]
      end if
    end do

    local_totals = [count(destination >= 0), local_samples, count(destination >= 0 .and. destination /= myid)]
    call MPI_Allreduce(local_totals, totals, size(totals), MPI_INTEGER, MPI_SUM, MPI_COMM_WORLD, ierr)
    call mpi_check(ierr, 'active droplet and trajectory counts')
    if (totals(2) > 0) call write_samples(step, sample(:,1:local_samples), totals(2))
    have_particles = totals(1) > 0
    if (.not. have_particles) then
      deallocate(owned, wind_ext)
    else if (totals(3) > 0) then
      call migrate(destination)
    else if (any(destination < 0)) then
      owned = owned(:,pack([(id, id=1,size(destination))], destination == myid))
    end if
  end subroutine droplets_step

  subroutine advance_droplet(position, velocity, dt, duration, state)
    real, intent(inout) :: position(3), velocity(3)
    real, intent(in) :: dt
    real, intent(out) :: duration
    integer, intent(out) :: state
    real :: wind(3), displacement(3), endpoint(3), fraction, denominator

    wind = sample_wind(position)
    ! NTLP-flat's split update uses the old velocity for the position.
    displacement = dt * velocity
    endpoint = position + displacement
    if (.not. all(ieee_is_finite(endpoint))) call fail('Nonfinite droplet position')
    state = active
    fraction = 1.0
    if (endpoint(3) <= particle_radius) then
      state = wall_contact
      fraction = (particle_radius - position(3)) / displacement(3)
    else if (endpoint(3) >= zl - particle_radius) then
      state = lid_contact
      fraction = (zl - particle_radius - position(3)) / displacement(3)
    end if
    fraction = min(1.0, max(0.0, fraction))
    position(1:2) = position(1:2) + fraction * displacement(1:2)
    position(1) = wrap(position(1), xl)
    position(2) = wrap(position(2), yl)
    position(3) = min(zl - particle_radius, max(particle_radius, endpoint(3)))
    duration = fraction * dt

    ! Backward Euler for linear Stokes drag, shortened to contact when needed.
    denominator = relaxation_time + duration
    velocity = (relaxation_time / denominator) * &
      (velocity + duration * [0.0, 0.0, -grav]) + (duration / denominator) * wind
    if (.not. all(ieee_is_finite(velocity))) call fail('Nonfinite droplet velocity')
  end subroutine advance_droplet

  subroutine migrate(destination)
    integer, intent(in) :: destination(:)
    integer :: send_counts(0:numprocs-1), recv_counts(0:numprocs-1)
    integer :: send_offsets(0:numprocs-1), recv_offsets(0:numprocs-1), cursor(0:numprocs-1)
    integer :: id, rank, ierr, kept, slot
    real, allocatable :: send_buffer(:,:), recv_buffer(:,:), next_owned(:,:)

    send_counts = 0
    do id = 1, size(destination)
      rank = destination(id)
      if (rank >= 0 .and. rank /= myid) send_counts(rank) = send_counts(rank) + 1
    end do
    call MPI_Alltoall(send_counts, 1, MPI_INTEGER, recv_counts, 1, MPI_INTEGER, MPI_COMM_WORLD, ierr)
    call mpi_check(ierr, 'droplet migration counts')
    call displacements(send_counts, send_offsets)
    call displacements(recv_counts, recv_offsets)
    allocate(send_buffer(particle_fields,max(1,sum(send_counts))), recv_buffer(particle_fields,max(1,sum(recv_counts))))
    allocate(next_owned(particle_fields,count(destination == myid) + sum(recv_counts)))

    kept = 0
    cursor = send_offsets
    do id = 1, size(destination)
      rank = destination(id)
      if (rank < 0) cycle
      if (rank == myid) then
        kept = kept + 1
        next_owned(:,kept) = owned(:,id)
      else
        slot = cursor(rank) + 1
        send_buffer(:,slot) = owned(:,id)
        cursor(rank) = slot
      end if
    end do
    call MPI_Alltoallv(send_buffer, particle_fields*send_counts, particle_fields*send_offsets, MPI_REAL8, &
                       recv_buffer, particle_fields*recv_counts, particle_fields*recv_offsets, MPI_REAL8, MPI_COMM_WORLD, ierr)
    call mpi_check(ierr, 'droplet migration')
    next_owned(:,kept+1:) = recv_buffer(:,1:sum(recv_counts))
    call move_alloc(next_owned, owned)
  end subroutine migrate

  subroutine displacements(counts, offsets)
    integer, intent(in) :: counts(0:)
    integer, intent(out) :: offsets(0:)
    integer :: rank
    offsets(0) = 0
    do rank = 1, ubound(counts,1)
      offsets(rank) = offsets(rank-1) + counts(rank-1)
    end do
  end subroutine displacements

  integer function horizontal_owner(point)
    real, intent(in) :: point(3)
    horizontal_owner = x_tile(lower_node(point(1), dx, nnx)) + y_tile(lower_node(point(2), dy, nny))
  end function horizontal_owner

  real function wrap(coordinate, period)
    real, intent(in) :: coordinate, period
    wrap = modulo(coordinate, period)
    if (wrap >= period) wrap = 0.0
  end function wrap

  integer function lower_node(coordinate, increment, node_count) result(index)
    real, intent(in) :: coordinate, increment
    integer, intent(in) :: node_count
    index = min(node_count, 1 + int(coordinate/increment))
    ! Match the grid's half-open intervals even if division rounds at a node.
    if (coordinate < real(index-1)*increment) index = index - 1
    if (index < node_count .and. coordinate >= real(index)*increment) index = index + 1
  end function lower_node

  subroutine fill_wind_ext
    real, allocatable :: native(:,:,:), column(:,:,:), send_buffer(:,:,:), recv_buffer(:,:,:)
    integer :: x_block, y_block, prev_x, next_x, prev_y, next_y, nx_tiles, ierr
    integer :: status(MPI_STATUS_SIZE)

    allocate(native(nnx,iys:iye,izs-1:ize+1), column(0:nnz+1,iys:iye,mxs:mxe))
    call fill_component(u, 1)
    call fill_component(v, 2)
    call fill_component(w, 3)
    deallocate(native, column)

    nx_tiles = numprocs/ncpu_s
    x_block = myid/ncpu_s
    y_block = mod(myid,ncpu_s)
    prev_x = modulo(x_block-1,nx_tiles)*ncpu_s + y_block
    next_x = modulo(x_block+1,nx_tiles)*ncpu_s + y_block
    prev_y = x_block*ncpu_s + modulo(y_block-1,ncpu_s)
    next_y = x_block*ncpu_s + modulo(y_block+1,ncpu_s)

    ! The lower stencil node belongs to this tile. Only the upper edges are needed.
    allocate(send_buffer(nnz,iys:iye,3), recv_buffer(nnz,iys:iye,3))
    send_buffer = wind_ext(:,iys:iye,mxs,:)
    call MPI_Sendrecv(send_buffer, size(send_buffer), MPI_REAL8, prev_x, 71, &
                      recv_buffer, size(recv_buffer), MPI_REAL8, next_x, 71, MPI_COMM_WORLD, status, ierr)
    call mpi_check(ierr, 'x velocity halo')
    wind_ext(:,iys:iye,mxe+1,:) = recv_buffer
    deallocate(send_buffer, recv_buffer)

    ! Including the x halo in the y exchange fills the diagonal corner too.
    allocate(send_buffer(nnz,mxs:mxe+1,3), recv_buffer(nnz,mxs:mxe+1,3))
    send_buffer = wind_ext(:,iys,:,:)
    call MPI_Sendrecv(send_buffer, size(send_buffer), MPI_REAL8, prev_y, 72, &
                      recv_buffer, size(recv_buffer), MPI_REAL8, next_y, 72, MPI_COMM_WORLD, status, ierr)
    call mpi_check(ierr, 'y velocity halo')
    wind_ext(:,iye+1,:,:) = recv_buffer
  contains
    subroutine fill_component(field, component)
      real, intent(in) :: field(:,iys:,izs-1:)
      integer, intent(in) :: component
      ! xtoz_trans reads only the interior levels of the native field.
      native(:,:,izs:ize) = field(1:nnx,:,izs:ize)
      call xtoz_trans(native, column, nnx, nnz, mxs, mxe, mx_s, mx_e, iys, iye, izs, ize, iz_s, iz_e, myid, ncpu_s, numprocs)
      wind_ext(:,iys:iye,mxs:mxe,component) = column(1:nnz,:,:)
    end subroutine fill_component
  end subroutine fill_wind_ext

  function sample_wind(point) result(wind)
    real, intent(in) :: point(3)
    real :: wind(3), wx(2), wy(2), wz(2), fraction, height
    integer :: i, j, lower, upper, mid, a, b, c

    i = lower_node(point(1), dx, nnx)
    j = lower_node(point(2), dy, nny)
    fraction = min(1.0, max(0.0, (point(1) - real(i-1)*dx)/dx))
    wx = [1.0-fraction, fraction]
    fraction = min(1.0, max(0.0, (point(2) - real(j-1)*dy)/dy))
    wy = [1.0-fraction, fraction]

    height = min(zz(nnz), max(zz(1), point(3)))
    lower = 1
    upper = nnz
    do while (upper - lower > 1)
      mid = (lower + upper)/2
      if (zz(mid) <= height) then
        lower = mid
      else
        upper = mid
      end if
    end do
    fraction = (height - zz(lower)) / (zz(upper) - zz(lower))
    wz = [1.0-fraction, fraction]
    wind = 0.0
    do c = 1, 2
      do b = 1, 2
        do a = 1, 2
          wind = wind + (wx(a)*wy(b)*wz(c))*wind_ext(lower+c-1,j+b-1,i+a-1,:)
        end do
      end do
    end do
    ! The flat wall is impermeable. Continue tangential velocity from the first center.
    ! At the lid, continue all components from the last center.
    wind(3) = wind(3) * min(1.0, point(3)/zz(1))
  end function sample_wind

  subroutine open_trajectories
    integer :: obs_dim

    call nc_check(nf90_create(trim(path_seed)//'/particles.nc', nf90_clobber, ncid))
    call nc_check(nf90_put_att(ncid, nf90_global, 'integrator', 'Explicit position and backward-Euler Stokes drag'))
    call nc_check(nf90_def_dim(ncid, 'obs', nf90_unlimited, obs_dim))
    call nc_check(nf90_def_var(ncid, 'particle_id', nf90_int, [obs_dim], id_var))
    call nc_check(nf90_def_var(ncid, 'step', nf90_int, [obs_dim], step_var))
    call define_real('time', 's', time_var)
    call define_real('x', 'm', position_var(1))
    call define_real('y', 'm', position_var(2))
    call define_real('z', 'm', position_var(3))
    call define_real('u', 'm s-1', velocity_var(1))
    call define_real('v', 'm s-1', velocity_var(2))
    call define_real('w', 'm s-1', velocity_var(3))
    call define_real('radius', 'm', radius_var)
    call nc_check(nf90_def_var(ncid, 'status', nf90_int, [obs_dim], status_var))
    call nc_check(nf90_put_att(ncid, status_var, 'flag_values', [active, wall_contact, lid_contact]))
    call nc_check(nf90_put_att(ncid, status_var, 'flag_meanings', 'active wall_contact lid_contact'))
    call nc_check(nf90_enddef(ncid))
  contains
    subroutine define_real(name, units, varid)
      character(len=*), intent(in) :: name, units
      integer, intent(out) :: varid
      call nc_check(nf90_def_var(ncid, name, nf90_double, [obs_dim], varid))
      call nc_check(nf90_put_att(ncid, varid, 'units', units))
    end subroutine define_real
  end subroutine open_trajectories

  subroutine write_samples(step, samples, total)
    integer, intent(in) :: step, total
    real, intent(in) :: samples(:,:)
    real, allocatable :: send_buffer(:,:), gathered(:,:)
    integer :: axis, ierr, start(1), counts(0:numprocs-1), offsets(0:numprocs-1)
    integer :: send_count

    send_count = size(samples)
    counts = 0
    call MPI_Gather(send_count, 1, MPI_INTEGER, counts, 1, MPI_INTEGER, i_root, MPI_COMM_WORLD, ierr)
    call mpi_check(ierr, 'trajectory counts')
    call displacements(counts, offsets)
    if (l_root .and. sum(counts) /= sample_fields*total) call fail('Inconsistent droplet trajectory counts')
    allocate(send_buffer(sample_fields,max(1,size(samples,2))))
    send_buffer(:,1:size(samples,2)) = samples
    allocate(gathered(sample_fields,merge(total,1,l_root)))
    call MPI_Gatherv(send_buffer, send_count, MPI_REAL8, gathered, counts, offsets, MPI_REAL8, i_root, MPI_COMM_WORLD, ierr)
    call mpi_check(ierr, 'trajectory gather')
    if (.not. l_root) return

    start = [next_record]
    call nc_check(nf90_put_var(ncid, id_var, int(gathered(id_field,:)), start=start))
    call nc_check(nf90_put_var(ncid, step_var, spread(step, 1, total), start=start))
    call nc_check(nf90_put_var(ncid, time_var, gathered(time_field,:), start=start))
    do axis = 1, 3
      call nc_check(nf90_put_var(ncid, position_var(axis), gathered(axis,:), start=start))
      call nc_check(nf90_put_var(ncid, velocity_var(axis), gathered(axis+3,:), start=start))
    end do
    call nc_check(nf90_put_var(ncid, radius_var, spread(particle_radius, 1, total), start=start))
    call nc_check(nf90_put_var(ncid, status_var, int(gathered(status_field,:)), start=start))
    call nc_check(nf90_sync(ncid))
    next_record = next_record + total
  end subroutine write_samples

  subroutine droplets_close
    if (ncid /= -1) call nc_check(nf90_close(ncid))
  end subroutine droplets_close

  subroutine nc_check(status)
    integer, intent(in) :: status
    if (status /= nf90_noerr) call fail('particles.nc: '//trim(nf90_strerror(status)))
  end subroutine nc_check

  subroutine mpi_check(status, operation)
    integer, intent(in) :: status
    character(len=*), intent(in) :: operation
    if (status /= MPI_SUCCESS) call fail('MPI failure in droplet '//operation)
  end subroutine mpi_check

  subroutine fail(message)
    character(len=*), intent(in) :: message
    integer :: ierr
    write(error_unit, '(a)') message
    call MPI_Abort(MPI_COMM_WORLD, 1, ierr)
  end subroutine fail
end module droplets
