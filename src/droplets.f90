module droplets
  use iso_fortran_env, only: error_unit, int64
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use mpi, only: MPI_Abort, MPI_COMM_WORLD, MPI_COMM_NULL, MPI_INTEGER, MPI_REAL8, MPI_SUM, MPI_SUCCESS, MPI_STATUS_SIZE
  use netcdf
  use pars, only: i_root, l_root, myid, ncpu_s, nnx, nny, nnz, numprocs, &
                  iys, iye, izs, ize, mxs, mxe, iy_s, iy_e, iz_s, iz_e, mx_s, mx_e, path_seed, &
                  iflat, imesh, particle_count, particle_position, particle_velocity, particle_radius, &
                  particle_seed, particle_explicit, particle_evaporation, particle_salinity, surface_pressure, iqv, &
                  spray_enabled, spray_multiplicity, spray_start_time, spray_launch_height, spray_launch_speed, &
                  surface_temperature, roughness
  use con_data, only: dx, dy, grav, xl, yl, zl, t00, ugal
  use con_stats, only: zz
  use fields, only: u, v, w, t, zgrid_u, bndy_t
  use moisture, only: humidity_reference_state, saturation_vapor_pressure, dry_air_heat_capacity, &
                      dry_air_gas_constant, molecular_weight_ratio
  implicit none
  private
  public :: droplets_init, droplets_prepare_step, droplets_step, droplets_close

  ! Intel MPI's mpi module may omit these interfaces. Use the external Fortran bindings.
  external :: MPI_Allreduce, MPI_Alltoall, MPI_Alltoallv, MPI_Gather, MPI_Gatherv, MPI_Sendrecv
  external :: MPI_Allgatherv, MPI_Comm_split, MPI_Comm_free

  integer, parameter :: active = 0, wall_contact = 1, lid_contact = 2
  ! Pack the 32-bit ID exactly in MPI_REAL8 along with the droplet state.
  integer, parameter :: id_field = 7, radius_field = 8, temperature_field = 9, salt_field = 10, birth_field = 11
  integer, parameter :: particle_fields = birth_field
  integer, parameter :: time_field = particle_fields+1, status_field = time_field+1, surface_field = status_field+1
  integer, parameter :: air_fields = 4, evap_fields = 6, sample_fields = surface_field + evap_fields
  integer, parameter :: height_component = 4, theta_component = 5, humidity_component = 6
  integer, parameter :: air_temp = 1, air_pressure = 2, air_qv = 3, air_density = 4
  real, parameter :: salt_density = 2160.0, salt_kappa = 1.2, surface_tension = 0.072
  real, parameter :: latent_heat = 2.45e6, liquid_heat_capacity = 4186.0, prandtl = 0.71, schmidt = 0.60
  real, parameter :: vapor_gas_constant = dry_air_gas_constant / molecular_weight_ratio
  real, parameter :: water_density = 1025.0, air_dynamic_viscosity = 1.8e-5
  real, parameter :: sphere_factor = 4.0*acos(-1.0)/3.0
  real, parameter :: stokes_factor = 2.0*water_density/(9.0*air_dynamic_viscosity)
  real, parameter :: spray_wind_height = 10.0
  integer, parameter :: spray_bins = 100
  real, parameter :: spray_bin_ratio = (500.0/2.0)**(1.0/(spray_bins-1))
  integer, parameter :: seeded = 1, emitted = 2, deposited = 3, lid_exit = 4, airborne = 5
  character(len=10), parameter :: budget_category(5) = [character(len=10) :: &
    'seeded', 'emitted', 'deposited', 'lid_exit', 'airborne']
  character(len=12), parameter :: budget_measure(3) = [character(len=12) :: 'count', 'water_mass', 'salt_mass']
  integer, allocatable :: x_tile(:), y_tile(:)
  real, allocatable :: owned(:,:), wind_ext(:,:,:,:)
  real, allocatable :: surface(:,:,:)
  integer :: surface_comm = MPI_COMM_NULL, surface_before = 1
  integer, public, protected :: active_particle_count = 0
  real :: spray_owed(spray_bins) = 0.0, spray_u10 = nf90_fill_double, spray_number_flux = 0.0
  integer :: last_particle_id = 0, spray_record = 1
  integer, allocatable :: spray_seed_state(:)
  real :: budget(3,5) = 0.0, water_to_air = 0.0

  integer :: ncid = -1, next_record = 1
  integer :: id_var, step_var, time_var, position_var(3), velocity_var(3), radius_var, status_var, surface_var
  integer :: temperature_var, evap_var(evap_fields)
  integer :: salt_var, water_var, birth_var, budget_ncid = -1, budget_time_var, budget_step_var
  integer :: multiplicity_var, budget_var(3,5), water_to_air_var, budget_error_var(3)
  integer :: spray_u10_var, spray_number_flux_var

contains

  subroutine droplets_init(step, model_time)
    integer, intent(in) :: step
    real, intent(in) :: model_time
    real, allocatable :: samples(:,:)
    real :: wall_height, fluid(5), air(air_fields), initial_events(3,2), initial_salt_mass
    integer :: rank, id, local_count, ierr

    if (particle_count > huge(particle_count)/sample_fields) call fail('Particle count exceeds MPI trajectory limits')

    allocate(x_tile(nnx), y_tile(nny))
    do rank = 0, numprocs-1, ncpu_s
      x_tile(mx_s(rank):mx_e(rank)) = rank
    end do
    do rank = 0, ncpu_s-1
      y_tile(iy_s(rank):iy_e(rank)) = rank
    end do
    if (iflat == 2) then
      ! The fluid surface is replicated across vertical slabs. Gather within each slab.
      call MPI_Comm_split(MPI_COMM_WORLD, myid/ncpu_s, myid, surface_comm, ierr)
      call mpi_check(ierr, 'surface communicator')
      allocate(surface(nnx,nny,2))
      call gather_surface(surface_before)
      surface(:,:,3-surface_before) = surface(:,:,surface_before)
    end if

    if (particle_count == 0) then
      allocate(owned(particle_fields,0))
    else if (particle_explicit) then
      call initialize_explicit_seeds
    else
      call initialize_random_seeds
    end if
    active_particle_count = particle_count
    last_particle_id = particle_count
    allocate(wind_ext(nnz,iys:iye+1,mxs:mxe+1,merge(humidity_component,merge(height_component,3,iflat == 2), &
                                                  particle_evaporation)))

    local_count = size(owned,2)
    if (particle_count > 0) then
      if (.not. ieee_is_finite(stokes_factor*particle_radius**2) .or. &
          stokes_factor*particle_radius**2 <= 0.0) call fail('Invalid seeded droplet Stokes relaxation time')
      initial_salt_mass = salt_mass_at_birth(particle_radius)
      if (.not. ieee_is_finite(initial_salt_mass) .or. initial_salt_mass <= 0.0) then
        call fail('Invalid initial droplet salt mass')
      end if
      owned(salt_field,:) = initial_salt_mass
    end if
    owned(birth_field,:) = model_time
    allocate(samples(sample_fields,local_count))
    samples = 0.0
    if (particle_evaporation .and. particle_count > 0) call fill_wind_ext
    samples(time_field,:) = model_time
    samples(status_field,:) = real(active)
    do id = 1, local_count
      wall_height = surface_height(owned(1:3,id), 0.0)
      if (owned(3,id) <= wall_height + particle_radius .or. owned(3,id) >= zl - particle_radius) then
        call fail('Particle seed centers must clear the initial surface and lid by more than one radius')
      end if
      samples(surface_field,id) = wall_height
      if (particle_evaporation) then
        fluid = sample_fluid(owned(1:3,id), 1.0)
        call air_at_height(owned(3,id), fluid(4:5), air)
        owned(temperature_field,id) = air(air_temp)
        samples(surface_field+1:surface_field+air_fields,id) = air
      end if
    end do
    samples(1:particle_fields,:) = owned
    if (l_root) then
      call open_trajectories
      call open_budget
    end if
    if (particle_count > 0) call write_samples(step, samples, particle_count)
    initial_events = 0.0
    call write_budget(step, model_time, 0, [0.0,0.0], initial_events, 0.0)
  end subroutine droplets_init

  subroutine initialize_explicit_seeds
    real :: seeds(particle_fields,particle_count), point(3)
    integer :: id, local_count

    local_count = 0
    do id = 1, particle_count
      point = particle_position(:,id)
      point(1) = wrap(point(1), xl)
      point(2) = wrap(point(2), yl)
      if (horizontal_owner(point) /= myid) cycle
      local_count = local_count + 1
      seeds(:,local_count) = [point, particle_velocity(:,id), real(id), particle_radius, 0.0, 0.0, 0.0]
    end do
    owned = seeds(:,1:local_count)
  end subroutine initialize_explicit_seeds

  subroutine initialize_random_seeds
    integer, parameter :: batch_size = 4096
    integer :: first, n, slot, local_batch, local_count, needed
    integer, allocatable :: destination(:), saved_seed(:)
    real, allocatable :: batch(:,:), incoming(:,:), buffer(:,:), grown(:,:)
    real :: lower, upper, draw(3), point(3)

    lower = particle_radius
    upper = zl - particle_radius
    if (allocated(surface)) lower = lower + minval(surface(:,:,surface_before))
    if (lower >= upper) call fail('No room for random droplet centers between surface and lid')

    if (l_root) then
      ! Generate in ID order on one rank, independently of the tile layout.
      call set_particle_rng(int(particle_seed,int64), saved_seed)
    end if

    allocate(buffer(particle_fields,0))
    local_count = 0
    do first = 1, particle_count, batch_size
      n = min(batch_size, particle_count-first+1)
      local_batch = merge(n,0,l_root)
      allocate(batch(particle_fields,local_batch), destination(local_batch))
      do slot = 1, local_batch
        ! Rejection from a physical box gives uniform volume density over a wave.
        do
          call random_number(draw)
          point = [wrap(xl*draw(1),xl), wrap(yl*draw(2),yl), lower + (upper-lower)*draw(3)]
          if (point(3) > surface_height(point,0.0) + particle_radius .and. point(3) < upper) exit
        end do
        batch(:,slot) = [point, 0.0, 0.0, 0.0, real(first+slot-1), particle_radius, 0.0, 0.0, 0.0]
        destination(slot) = horizontal_owner(point)
      end do
      call route_particles(batch, destination, incoming)
      needed = local_count + size(incoming,2)
      if (needed > size(buffer,2)) then
        allocate(grown(particle_fields,max(needed,2*size(buffer,2))))
        grown(:,1:local_count) = buffer(:,1:local_count)
        call move_alloc(grown, buffer)
      end if
      buffer(:,local_count+1:needed) = incoming
      local_count = needed
      deallocate(batch, destination)
    end do
    if (l_root) call random_seed(put=saved_seed)
    owned = buffer(:,1:local_count)
  end subroutine initialize_random_seeds

  subroutine set_particle_rng(seed, saved_seed)
    integer(int64), intent(in) :: seed
    integer, allocatable, intent(out) :: saved_seed(:)
    integer, allocatable :: seed_values(:)
    integer :: seed_size, slot
    integer(int64) :: seed_state

    call random_seed(size=seed_size)
    allocate(saved_seed(seed_size), seed_values(seed_size))
    call random_seed(get=saved_seed)
    seed_state = seed
    do slot = 1, seed_size
      seed_state = modulo(48271_int64*seed_state, 2147483647_int64)
      seed_values(slot) = int(seed_state)
      seed_state = seed_state + 1_int64
    end do
    call random_seed(put=seed_values)
  end subroutine set_particle_rng

  subroutine inject_spray(step, model_time, dt, births, emitted_mass)
    integer, intent(in) :: step
    real, intent(in) :: model_time, dt
    integer, intent(out) :: births
    real, intent(out) :: emitted_mass(2)
    integer, parameter :: batch_size = 4096
    real :: step_end, source_dt, point(3), draw(4), height, wall_speed, radius, salt_mass
    real :: bin_edges(spray_bins+1), bin_flux(spray_bins), cumulative(spray_bins), total_owed
    integer :: first, n, local_batch, slot, seed_size, bin
    integer, allocatable :: destination(:), saved_seed(:)
    real, allocatable :: batch(:,:), incoming(:,:), samples(:,:), combined(:,:)
    integer :: kept

    births = 0
    emitted_mass = 0.0
    source_dt = spray_source_duration(model_time, dt)
    if (source_dt <= 0.0) return
    step_end = model_time + dt
    call sea_spray_spectrum(spray_u10, bin_edges, bin_flux)
    spray_number_flux = sum(bin_flux)
    spray_owed = spray_owed + bin_flux*(xl*yl/spray_multiplicity)*source_dt
    cumulative(1) = spray_owed(1)
    do bin = 2, spray_bins
      cumulative(bin) = cumulative(bin-1) + spray_owed(bin)
    end do
    total_owed = cumulative(spray_bins)
    if (.not. ieee_is_finite(total_owed) .or. total_owed > real(huge(births)/sample_fields)) then
      call fail('Spray exceeds the MPI trajectory limits. Increase spray_multiplicity.')
    end if
    births = floor(total_owed + 4.0*spacing(total_owed))
    if (births == 0) return
    if (births > huge(last_particle_id)-last_particle_id .or. &
        births > huge(births)/sample_fields-active_particle_count) call fail('Too many spray droplets or IDs')

    if (l_root) then
      if (allocated(spray_seed_state)) then
        allocate(saved_seed(size(spray_seed_state)))
        call random_seed(get=saved_seed)
        call random_seed(put=spray_seed_state)
      else
        call set_particle_rng(int(particle_seed,int64)+104729_int64, saved_seed)
        call random_seed(size=seed_size)
        allocate(spray_seed_state(seed_size))
      end if
    end if

    do first = 1, births, batch_size
      n = min(batch_size,births-first+1)
      local_batch = merge(n,0,l_root)
      allocate(batch(particle_fields,local_batch), destination(local_batch))
      do slot = 1, local_batch
        call random_number(draw)
        bin = min(spray_bins, 1+count(cumulative <= draw(3)*total_owed))
        radius = 1.0e-6*(bin_edges(bin) + draw(4)*(bin_edges(bin+1)-bin_edges(bin)))
        salt_mass = salt_mass_at_birth(radius)
        point = [wrap(xl*draw(1),xl), wrap(yl*draw(2),yl), 0.0]
        height = surface_height(point,1.0)
        wall_speed = (height-surface_height(point,0.0))/dt
        point(3) = height + radius + spray_launch_height
        if (point(3) <= height + radius .or. point(3) >= zl-radius) then
          call fail('Spray launch does not clear the surface and lid')
        end if
        batch(:,slot) = [point, 0.0, 0.0, wall_speed+spray_launch_speed, real(last_particle_id+first-1+slot), &
                         radius, surface_temperature, salt_mass, step_end]
        emitted_mass = emitted_mass + [droplet_water_mass(radius,salt_mass), salt_mass]
        destination(slot) = horizontal_owner(point)
      end do
      call route_particles(batch, destination, incoming)
      allocate(samples(sample_fields,size(incoming,2)))
      samples = 0.0
      samples(1:particle_fields,:) = incoming
      samples(time_field,:) = step_end
      samples(status_field,:) = real(active)
      if (particle_evaporation) samples(surface_field+1:surface_field+air_fields,:) = nf90_fill_double
      do slot = 1, size(incoming,2)
        samples(surface_field,slot) = surface_height(incoming(1:3,slot),1.0)
      end do
      call write_samples(step, samples, n)
      if (size(incoming,2) > 0) then
        kept = size(owned,2)
        allocate(combined(particle_fields,kept+size(incoming,2)))
        combined(:,1:kept) = owned
        combined(:,kept+1:) = incoming
        call move_alloc(combined, owned)
      end if
      deallocate(batch, destination, samples)
    end do
    if (l_root) then
      call random_seed(get=spray_seed_state)
      call random_seed(put=saved_seed)
    end if
    last_particle_id = last_particle_id + births
    active_particle_count = active_particle_count + births
    ! Carry the remaining fractional parcel with its accumulated size distribution.
    spray_owed = spray_owed*(max(0.0,total_owed-real(births))/total_owed)
    emitted_mass = spray_multiplicity*emitted_mass
  end subroutine inject_spray

  real function spray_source_duration(model_time, dt) result(duration)
    real, intent(in) :: model_time, dt
    duration = max(0.0,dt-max(0.0,spray_start_time-model_time))
  end function spray_source_duration

  subroutine sea_spray_spectrum(wind, edges, flux)
    real, intent(in) :: wind
    real, intent(out) :: edges(spray_bins+1), flux(spray_bins)
    real :: u10, u14, drag_coefficient, a1, a2, c1, c2, slope, r0, r80, spectrum
    integer :: bin

    ! CM1LP testcase 15: Andreas (1998), with the Ortiz-Suslow large-drop tail.
    u10 = min(wind,50.0)
    drag_coefficient = 1.2e-3
    if (u10 >= 11.0) drag_coefficient = 1.0e-3*(0.49 + 0.065*u10)
    u14 = u10*(1.0 + sqrt(drag_coefficient)*log(14.0/10.0)/0.4)
    a1 = 10.0**(0.0676*u14 + 2.43)
    a2 = 10.0**(0.959*sqrt(u14) - 1.476)
    c1 = 10.0*smith_spectrum(10.0)
    c2 = c1*37.5**1.8
    slope = 0.0434*u10 - 5.83

    ! CM1LP centers span 2 to 500 micrometers in initial wet radius.
    do bin = 1, spray_bins+1
      edges(bin) = 2.0*spray_bin_ratio**(real(bin)-1.5)
    end do
    do bin = 1, spray_bins
      r0 = sqrt(edges(bin)*edges(bin+1))
      r80 = 0.518*r0**0.976
      if (r80 < 10.0) then
        spectrum = smith_spectrum(r80)
      else if (r80 < 37.5) then
        spectrum = c1/r80
      else if (r80 < 100.0) then
        spectrum = c2*r80**(-2.8)
      else
        spectrum = c2*100.0**(-2.8)*(r80/100.0)**(1.025*slope)
      end if
      flux(bin) = 3.5*spectrum*0.506*r0**(-0.024)*(edges(bin+1)-edges(bin))
    end do
  contains
    real function smith_spectrum(r)
      real, intent(in) :: r
      smith_spectrum = a1*exp(-3.1*log(r/2.1)**2) + a2*exp(-3.3*log(r/9.2)**2)
    end function smith_spectrum
  end subroutine sea_spray_spectrum

  subroutine droplets_prepare_step(model_time, dt)
    real, intent(in) :: model_time, dt
    logical :: source_active

    source_active = spray_enabled .and. spray_source_duration(model_time,dt) > 0.0
    if (active_particle_count > 0 .or. source_active) call fill_wind_ext
    if (source_active) call measure_spray_wind
  end subroutine droplets_prepare_step

  subroutine measure_spray_wind
    real :: wind_sum, global_wind_sum, target, wall, first_height, low_height, high_height, fraction, horizontal(2)
    integer :: i, j, low, high, mid, ierr

    if (allocated(surface)) then
      if (maxval(surface(:,:,surface_before)) + spray_wind_height >= zl) then
        call fail('The spray wind sampling height must lie below the lid')
      end if
    end if
    wind_sum = 0.0
    do i = mxs, mxe
      do j = iys, iye
        wall = 0.0
        if (allocated(surface)) wall = surface(i,j,surface_before)
        target = wall + spray_wind_height
        first_height = level_height(1)
        if (target < first_height) then
          ! Apply the same neutral log-height dependence used at the wall.
          fraction = log(1.0+spray_wind_height/roughness)/log(1.0+(first_height-wall)/roughness)
          horizontal = fraction*(wind_ext(1,j,i,1:2) + [ugal,0.0])
        else
          low = 1
          high = nnz
          do while (high-low > 1)
            mid = (low+high)/2
            if (level_height(mid) <= target) then
              low = mid
            else
              high = mid
            end if
          end do
          low_height = level_height(low)
          high_height = level_height(high)
          fraction = min(1.0,(target-low_height)/(high_height-low_height))
          horizontal = (1.0-fraction)*wind_ext(low,j,i,1:2) + fraction*wind_ext(high,j,i,1:2) + [ugal,0.0]
        end if
        wind_sum = wind_sum + norm2(horizontal)
      end do
    end do
    call MPI_Allreduce(wind_sum, global_wind_sum, 1, MPI_REAL8, MPI_SUM, MPI_COMM_WORLD, ierr)
    call mpi_check(ierr, 'domain mean spray wind speed')
    spray_u10 = global_wind_sum/(real(nnx)*real(nny))
    if (.not. ieee_is_finite(spray_u10)) call fail('Nonfinite spray wind speed')
  contains
    real function level_height(k)
      integer, intent(in) :: k
      level_height = zz(k)
      if (iflat == 2) level_height = wind_ext(k,j,i,height_component)
    end function level_height
  end subroutine measure_spray_wind

  subroutine gather_surface(slot)
    integer, intent(in) :: slot
    integer :: rank, ierr, counts(0:ncpu_s-1), offsets(0:ncpu_s-1)

    do rank = 0, ncpu_s-1
      counts(rank) = nnx * (iy_e(rank) - iy_s(rank) + 1)
      offsets(rank) = nnx * (iy_s(rank) - 1)
    end do
    call MPI_Allgatherv(bndy_t(:,:,2), counts(mod(myid,ncpu_s)), MPI_REAL8, &
                        surface(:,:,slot), counts, offsets, MPI_REAL8, surface_comm, ierr)
    call mpi_check(ierr, 'wave surface gather')
  end subroutine gather_surface

  subroutine droplets_step(step, model_time, dt, snapshot)
    integer, intent(in) :: step
    real, intent(in) :: model_time, dt
    logical, intent(in) :: snapshot
    real, allocatable :: sample(:,:)
    real, allocatable :: next_owned(:,:)
    integer, allocatable :: destination(:)
    real :: duration, wall_height, diagnostics(evap_fields), before_water, after_water
    real :: events(3,2), air_exchange, weight, emitted_mass(2)
    integer :: local_samples, failures, local_totals(4), totals(4), id, state, ierr, births

    if (.not. ieee_is_finite(dt) .or. dt <= 0.0) call fail('Droplet step requires finite, positive dt')
    events = 0.0
    air_exchange = 0.0
    if (active_particle_count == 0 .and. .not. spray_enabled) then
      if (snapshot) call write_budget(step, model_time+dt, 0, [0.0,0.0], events, air_exchange)
      return
    end if
    allocate(sample(sample_fields,size(owned,2)), destination(size(owned,2)))
    if (allocated(surface) .and. imesh == 1) call gather_surface(3-surface_before)
    local_samples = 0
    failures = 0
    destination = -1
    do id = 1, size(owned,2)
      before_water = droplet_water_mass(owned(radius_field,id), owned(salt_field,id))
      call advance_droplet(owned(:,id), dt, duration, state, wall_height, diagnostics)
      after_water = droplet_water_mass(owned(radius_field,id), owned(salt_field,id))
      weight = particle_multiplicity(owned(id_field,id))
      air_exchange = air_exchange + weight*(before_water-after_water)
      if (state /= active) events(:,state) = events(:,state) + [1.0, weight*after_water, weight*owned(salt_field,id)]
      failures = failures + int(diagnostics(evap_fields))
      if (state == active) destination(id) = horizontal_owner(owned(1:3,id))
      if (snapshot .or. state /= active) then
        local_samples = local_samples + 1
        sample(:,local_samples) = [owned(:,id), model_time + duration, real(state), wall_height, diagnostics]
      end if
    end do
    local_totals = [count(destination >= 0), local_samples, count(destination >= 0 .and. destination /= myid), failures]
    call MPI_Allreduce(local_totals, totals, size(totals), MPI_INTEGER, MPI_SUM, MPI_COMM_WORLD, ierr)
    call mpi_check(ierr, 'active droplet and trajectory counts')
    if (l_root .and. totals(4) > 0) then
      write(error_unit,'(a,i0,a,i0)') 'Droplet evaporation failures at step ', step, ': ', totals(4)
    end if
    if (totals(2) > 0) call write_samples(step, sample(:,1:local_samples), totals(2))
    active_particle_count = totals(1)
    if (active_particle_count == 0) then
      if (size(owned,2) > 0) owned = owned(:,1:0)
      if (.not. spray_enabled) then
        if (allocated(wind_ext)) deallocate(wind_ext)
        if (allocated(surface)) deallocate(surface)
      end if
    else if (totals(3) > 0) then
      call route_particles(owned, destination, next_owned)
      call move_alloc(next_owned, owned)
    else if (any(destination < 0)) then
      owned = owned(:,pack([(id, id=1,size(destination))], destination == myid))
    end if
    births = 0
    emitted_mass = 0.0
    if (spray_enabled) call inject_spray(step, model_time, dt, births, emitted_mass)
    if (allocated(surface)) surface_before = 3 - surface_before
    call write_budget(step, model_time+dt, births, emitted_mass, events, air_exchange)
  end subroutine droplets_step

  subroutine advance_droplet(record, dt, duration, state, wall_height, diagnostics)
    real, intent(inout) :: record(particle_fields)
    real, intent(in) :: dt
    real, intent(out) :: duration, wall_height, diagnostics(evap_fields)
    integer, intent(out) :: state
    real :: position(3), velocity(3), fluid(5), displacement(3), endpoint(3), fraction, denominator, wall_fraction
    real :: radius, temperature, drag_time, air(air_fields)
    logical :: converged

    position = record(1:3)
    velocity = record(4:6)
    radius = record(radius_field)
    temperature = record(temperature_field)
    fluid = sample_fluid(position, dt)
    diagnostics = 0.0
    drag_time = stokes_factor*radius**2
    if (particle_evaporation) then
      call air_at_height(position(3), fluid(4:5), air)
      diagnostics(1:air_fields) = air
      drag_time = 2.0 * (water_density + record(salt_field)/(sphere_factor*radius**3))*radius**2 / &
                  (9.0*air_dynamic_viscosity)
    end if

    ! Sweep the old radius along the explicit position segment.
    displacement = dt * velocity
    endpoint = position + displacement
    if (.not. all(ieee_is_finite(endpoint))) call fail('Nonfinite droplet position')
    state = active
    fraction = 1.0
    if (endpoint(3) >= zl - radius) then
      state = lid_contact
      fraction = (zl - radius - position(3)) / displacement(3)
    end if
    fraction = min(1.0, max(0.0, fraction))
    if (allocated(surface)) then
      wall_fraction = first_wave_contact(position, displacement, fraction, radius)
    else
      wall_fraction = -1.0
      if (endpoint(3) <= radius) wall_fraction = (radius - position(3)) / displacement(3)
    end if
    if (wall_fraction >= 0.0 .and. wall_fraction <= fraction) then
      state = wall_contact
      fraction = wall_fraction
    end if
    position = position + fraction * displacement
    position(1) = wrap(position(1), xl)
    position(2) = wrap(position(2), yl)
    wall_height = surface_height(position, fraction)
    if (state == wall_contact) position(3) = wall_height + radius
    if (state == lid_contact) position(3) = zl - radius
    if (state /= active) diagnostics(5) = radius
    duration = fraction * dt

    ! Freeze the updated velocity while solving radius and temperature.
    denominator = drag_time + duration
    velocity = (drag_time / denominator) * &
      (velocity + duration * [0.0, 0.0, -grav]) + (duration / denominator) * fluid(1:3)
    if (.not. all(ieee_is_finite(velocity))) call fail('Nonfinite droplet velocity')
    if (particle_evaporation .and. duration > 0.0) then
      call evaporate_droplet(radius, temperature, record(salt_field), norm2(fluid(1:3)-velocity), air, duration, converged)
      if (.not. converged) diagnostics(evap_fields) = 1.0
      if (state == active) then
        ! Growth can bring a surviving drop into contact at the split step boundary.
        if (position(3) <= wall_height + radius) then
          state = wall_contact
          position(3) = wall_height + radius
        else if (position(3) >= zl - radius) then
          state = lid_contact
          position(3) = zl - radius
        end if
        if (state /= active) diagnostics(5) = radius
      end if
    end if
    record(1:6) = [position, velocity]
    record(radius_field:temperature_field) = [radius, temperature]
  end subroutine advance_droplet

  subroutine air_at_height(height, scalars, air)
    real, intent(in) :: height, scalars(2)
    real, intent(out) :: air(air_fields)
    real :: exner, gas_constant

    if (height >= dry_air_heat_capacity*t00/grav) call fail('Droplet is above the dry-adiabatic reference state')
    call humidity_reference_state(height, surface_pressure, grav, t00, air(air_pressure), exner)
    if (.not. all(ieee_is_finite(scalars))) call fail('Nonfinite air scalars sampled by a droplet')
    air(air_temp) = scalars(1)*exner
    ! The transported scalar can undershoot zero. Use dry air in that limit.
    air(air_qv) = max(0.0,scalars(2))
    if (air(air_temp) <= 273.15-243.04 .or. air(air_qv) >= 1.0) call fail('Invalid droplet air state')
    gas_constant = dry_air_gas_constant*(1.0-air(air_qv)) + vapor_gas_constant*air(air_qv)
    air(air_density) = air(air_pressure)/(gas_constant*air(air_temp))
    if (.not. all(ieee_is_finite(air)) .or. air(air_density) <= 0.0) call fail('Invalid droplet air density')
  end subroutine air_at_height

  subroutine evaporate_droplet(radius, temperature, salt_mass, slip_speed, air, dt, converged)
    real, intent(inout) :: radius, temperature
    real, intent(in) :: salt_mass, slip_speed, air(air_fields), dt
    logical, intent(out) :: converged
    real :: old_radius, old_temperature, lower, upper, candidate, residual, new_temperature
    real :: kinematic_viscosity, dry_density, mixing_ratio, tolerance, saturation_air
    real :: dry_radius
    integer :: iteration

    converged = .false.
    old_radius = radius
    old_temperature = temperature
    dry_radius = (salt_mass/(sphere_factor*salt_density))**(1.0/3.0)
    kinematic_viscosity = air_dynamic_viscosity/air(air_density)
    dry_density = air(air_density)*(1.0-air(air_qv))
    mixing_ratio = air(air_qv)/(1.0-air(air_qv))
    saturation_air = saturation_vapor_pressure(air(air_temp))
    tolerance = 1.0e-10*old_radius

    candidate = old_radius
    call evaluate(candidate, residual, new_temperature)
    if (abs(residual) > tolerance) then
      if (residual > 0.0) then
        lower = dry_radius
        upper = old_radius
        call evaluate(lower, residual, new_temperature)
        ! Salt is conserved. If the root lies below the dry radius, use the dry limit.
        if (residual >= 0.0) then
          candidate = dry_radius
          if (new_temperature > 0.0 .and. ieee_is_finite(new_temperature)) then
            radius = candidate
            temperature = new_temperature
            converged = .true.
          end if
          return
        end if
      else
        lower = old_radius
        upper = min(2.0*old_radius,0.5*zl)
        do iteration = 1, 60
          call evaluate(upper, residual, new_temperature)
          if (residual >= 0.0 .or. upper >= 0.5*zl) exit
          upper = min(2.0*upper,0.5*zl)
        end do
        if (residual < 0.0) return
      end if

      do iteration = 1, 80
        candidate = lower + 0.5*(upper-lower)
        call evaluate(candidate, residual, new_temperature)
        if (abs(residual) <= tolerance) exit
        if (candidate == lower .or. candidate == upper) exit
        if (residual < 0.0) then
          lower = candidate
        else
          upper = candidate
        end if
      end do
    end if

    if (.not. all(ieee_is_finite([residual,new_temperature]))) return
    if (abs(residual) > tolerance .or. new_temperature <= 0.0) return
    radius = candidate
    temperature = new_temperature
    converged = .true.
  contains
    subroutine evaluate(r, residual_value, tp)
      real, intent(in) :: r
      real, intent(out) :: residual_value, tp
      real :: reynolds, nusselt, sherwood, sensible, transfer, surface_mixing_ratio, exponent

      reynolds = 2.0*r*slip_speed/kinematic_viscosity
      nusselt = 2.0 + 0.6*sqrt(reynolds)*prandtl**(1.0/3.0)
      sherwood = 2.0 + 0.6*sqrt(reynolds)*schmidt**(1.0/3.0)
      sensible = 1.5*nusselt*air_dynamic_viscosity*dry_air_heat_capacity / &
                 (water_density*prandtl*liquid_heat_capacity*r**2)
      ! NTLP-flat's implicit heat residual uses the same radius tendency as the mass residual.
      ! Substitute (r-old_radius)/dt to solve that heat equation exactly at each trial radius.
      tp = (old_temperature + dt*sensible*air(air_temp) + &
            3.0*latent_heat*(r-old_radius)/(liquid_heat_capacity*r))/(1.0+dt*sensible)
      surface_mixing_ratio = 0.0
      if (tp > 0.0) then
        exponent = latent_heat/vapor_gas_constant*(1.0/air(air_temp)-1.0/tp) + &
                   2.0*surface_tension/(vapor_gas_constant*water_density*r*tp) - &
                   salt_kappa*(dry_radius/r)**3
        surface_mixing_ratio = saturation_air*exp(exponent)/(vapor_gas_constant*tp*dry_density)
      end if
      transfer = 0.5*sherwood*dry_density*kinematic_viscosity/(schmidt*water_density*r)
      residual_value = r-old_radius - dt*transfer*(mixing_ratio-surface_mixing_ratio)
    end subroutine evaluate
  end subroutine evaporate_droplet

  subroutine route_particles(records, destination, next_owned)
    real, intent(in) :: records(:,:)
    integer, intent(in) :: destination(:)
    real, allocatable, intent(out) :: next_owned(:,:)
    integer :: send_counts(0:numprocs-1), recv_counts(0:numprocs-1)
    integer :: send_offsets(0:numprocs-1), recv_offsets(0:numprocs-1), cursor(0:numprocs-1)
    integer :: id, rank, ierr, kept, slot
    real, allocatable :: send_buffer(:,:), recv_buffer(:,:)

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
        next_owned(:,kept) = records(:,id)
      else
        slot = cursor(rank) + 1
        send_buffer(:,slot) = records(:,id)
        cursor(rank) = slot
      end if
    end do
    call MPI_Alltoallv(send_buffer, particle_fields*send_counts, particle_fields*send_offsets, MPI_REAL8, &
                       recv_buffer, particle_fields*recv_counts, particle_fields*recv_offsets, MPI_REAL8, MPI_COMM_WORLD, ierr)
    call mpi_check(ierr, 'droplet migration')
    next_owned(:,kept+1:) = recv_buffer(:,1:sum(recv_counts))
  end subroutine route_particles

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

  subroutine horizontal_cell(point, i, j, x, y)
    real, intent(in) :: point(3)
    integer, intent(out) :: i, j
    real, intent(out) :: x, y

    i = lower_node(point(1), dx, nnx)
    j = lower_node(point(2), dy, nny)
    x = min(1.0, max(0.0, (point(1) - real(i-1)*dx)/dx))
    y = min(1.0, max(0.0, (point(2) - real(j-1)*dy)/dy))
  end subroutine horizontal_cell

  real function bilinear(corners, x, y) result(value)
    real, intent(in) :: corners(2,2), x, y

    value = (1.0-y)*((1.0-x)*corners(1,1) + x*corners(2,1)) + &
                   y*((1.0-x)*corners(1,2) + x*corners(2,2))
  end function bilinear

  real function surface_height(point, fraction) result(height)
    real, intent(in) :: point(3), fraction
    real :: x, y, start_height, end_height
    integer :: i, j, ix(2), iy(2)

    height = 0.0
    if (.not. allocated(surface)) return
    call horizontal_cell(point, i, j, x, y)
    ix = [i, 1+modulo(i,nnx)]
    iy = [j, 1+modulo(j,nny)]
    start_height = bilinear(surface(ix,iy,surface_before), x, y)
    end_height = bilinear(surface(ix,iy,3-surface_before), x, y)
    height = (1.0-fraction)*start_height + fraction*end_height
  end function surface_height

  real function first_wave_contact(point, displacement, limit, radius) result(hit)
    real, intent(in) :: point(3), displacement(3), limit, radius
    real :: left, right, next_x, next_y, x, y, root, coefficients(0:3)
    integer :: i, j, dir_x, dir_y

    hit = -1.0
    if (point(3) - surface_height(point,0.0) <= radius) then
      hit = 0.0
      return
    end if

    ! Follow the unwrapped segment one horizontal grid cell at a time.
    call horizontal_cell(point, i, j, x, y)
    dir_x = 0
    dir_y = 0
    if (displacement(1) /= 0.0) dir_x = int(sign(1.0,displacement(1)))
    if (displacement(2) /= 0.0) dir_y = int(sign(1.0,displacement(2)))
    left = 0.0
    do while (left < limit)
      next_x = huge(1.0)
      next_y = huge(1.0)
      if (dir_x /= 0) next_x = (real(i-1+max(0,dir_x))*dx - point(1))/displacement(1)
      if (dir_y /= 0) next_y = (real(j-1+max(0,dir_y))*dy - point(2))/displacement(2)
      right = min(next_x,next_y,limit)
      if (right > left) then
        call clearance_polynomial(point, displacement, i, j, left, right, radius, coefficients)
        root = first_polynomial_crossing(coefficients)
        if (root >= 0.0) then
          hit = left + root*(right-left)
          return
        end if
        left = right
      end if
      if (next_x <= right) i = i + dir_x
      if (next_y <= right) j = j + dir_y
    end do
  end function first_wave_contact

  subroutine clearance_polynomial(point, delta, i, j, left, right, radius, coefficients)
    real, intent(in) :: point(3), delta(3), left, right, radius
    integer, intent(in) :: i, j
    real, intent(out) :: coefficients(0:3)
    integer :: ix(2), iy(2)
    real :: x0, y0, x1, y1, sx, sy, span, start(2,2), change(2,2), h0(2,2), h1(2,2)
    real :: hx0, hy0, hxy0, hx1, hy1, hxy1

    ix = [1+modulo(i-1,nnx), 1+modulo(i,nnx)]
    iy = [1+modulo(j-1,nny), 1+modulo(j,nny)]
    x0 = min(1.0,max(0.0,(point(1) + left*delta(1) - real(i-1)*dx)/dx))
    y0 = min(1.0,max(0.0,(point(2) + left*delta(2) - real(j-1)*dy)/dy))
    x1 = min(1.0,max(0.0,(point(1) + right*delta(1) - real(i-1)*dx)/dx))
    y1 = min(1.0,max(0.0,(point(2) + right*delta(2) - real(j-1)*dy)/dy))
    sx = x1-x0
    sy = y1-y0
    span = right-left

    ! Bilinear in x,y and linear in time gives a cubic along the segment.
    start = surface(ix,iy,surface_before)
    change = surface(ix,iy,3-surface_before) - start
    h0 = start + left*change
    h1 = span*change
    hx0 = h0(2,1)-h0(1,1)
    hy0 = h0(1,2)-h0(1,1)
    hxy0 = h0(2,2)-h0(1,2)-hx0
    hx1 = h1(2,1)-h1(1,1)
    hy1 = h1(1,2)-h1(1,1)
    hxy1 = h1(2,2)-h1(1,2)-hx1

    coefficients(0) = point(3) + left*delta(3) - radius - bilinear(h0,x0,y0)
    coefficients(1) = span*delta(3) - bilinear(h1,x0,y0) - sx*(hx0+y0*hxy0) - sy*(hy0+x0*hxy0)
    coefficients(2) = -sx*(hx1+y0*hxy1) - sy*(hy1+x0*hxy1) - sx*sy*hxy0
    coefficients(3) = -sx*sy*hxy1
  end subroutine clearance_polynomial

  real function first_polynomial_crossing(c) result(hit)
    real, intent(in) :: c(0:3)
    real :: a, b, d, scale, discriminant, q, roots(2), cuts(3), lo, hi, mid, tol, end_value
    integer :: n, i, iteration

    hit = -1.0
    tol = 16.0*epsilon(1.0)*max(1.0,maxval(abs(c)))
    if (value(0.0) <= 0.0) then
      hit = 0.0
      return
    end if

    ! Split the cubic at extrema so an interior hit is found even if both ends clear.
    a = 3.0*c(3)
    b = 2.0*c(2)
    d = c(1)
    scale = max(abs(a),abs(b),abs(d))
    roots = -1.0
    if (scale > 0.0) then
      a = a/scale
      b = b/scale
      d = d/scale
      if (abs(a) <= epsilon(1.0)) then
        if (abs(b) > epsilon(1.0)) roots(1) = -d/b
      else
        discriminant = b*b - 4.0*a*d
        if (discriminant >= 0.0) then
          q = -0.5*(b + sign(sqrt(discriminant),b))
          roots(1) = q/a
          if (q /= 0.0) roots(2) = d/q
        end if
      end if
    end if
    roots = [minval(roots),maxval(roots)]
    n = count(roots > 0.0 .and. roots < 1.0)
    cuts(1:n) = pack(roots, roots > 0.0 .and. roots < 1.0)
    cuts(n+1) = 1.0

    lo = 0.0
    do i = 1, n+1
      hi = cuts(i)
      end_value = value(hi)
      if (abs(end_value) <= tol) then
        hit = hi
        return
      else if (end_value < 0.0) then
        do iteration = 1, digits(1.0)
          mid = 0.5*(lo+hi)
          if (mid == lo .or. mid == hi) exit
          if (value(mid) <= 0.0) then
            hi = mid
          else
            lo = mid
          end if
        end do
        hit = hi
        return
      end if
      lo = hi
    end do
  contains
    real function value(s)
      real, intent(in) :: s
      value = ((c(3)*s+c(2))*s+c(1))*s+c(0)
    end function value
  end function first_polynomial_crossing

  subroutine fill_wind_ext
    real, allocatable :: native(:,:,:), column(:,:,:), send_buffer(:,:,:), recv_buffer(:,:,:)
    integer :: x_block, y_block, prev_x, next_x, prev_y, next_y, nx_tiles, ierr, components
    integer :: status(MPI_STATUS_SIZE)

    allocate(native(nnx,iys:iye,izs-1:ize+1), column(0:nnz+1,iys:iye,mxs:mxe))
    call fill_component(u, 1)
    call fill_component(v, 2)
    call fill_component(w, 3)
    if (iflat == 2) call fill_component(zgrid_u, height_component)
    if (particle_evaporation) then
      if (iflat == 0) wind_ext(:,:,:,height_component) = 0.0
      call fill_component(t(:,:,1,izs-1:ize+1), theta_component)
      call fill_component(t(:,:,iqv,izs-1:ize+1), humidity_component)
    end if
    deallocate(native, column)

    nx_tiles = numprocs/ncpu_s
    x_block = myid/ncpu_s
    y_block = mod(myid,ncpu_s)
    prev_x = modulo(x_block-1,nx_tiles)*ncpu_s + y_block
    next_x = modulo(x_block+1,nx_tiles)*ncpu_s + y_block
    prev_y = x_block*ncpu_s + modulo(y_block-1,ncpu_s)
    next_y = x_block*ncpu_s + modulo(y_block+1,ncpu_s)

    ! The lower stencil node belongs to this tile. Only the upper edges are needed.
    components = size(wind_ext,4)
    allocate(send_buffer(nnz,iys:iye,components), recv_buffer(nnz,iys:iye,components))
    send_buffer = wind_ext(:,iys:iye,mxs,:)
    call MPI_Sendrecv(send_buffer, size(send_buffer), MPI_REAL8, prev_x, 71, &
                      recv_buffer, size(recv_buffer), MPI_REAL8, next_x, 71, MPI_COMM_WORLD, status, ierr)
    call mpi_check(ierr, 'x velocity halo')
    wind_ext(:,iys:iye,mxe+1,:) = recv_buffer
    deallocate(send_buffer, recv_buffer)

    ! Including the x halo in the y exchange fills the diagonal corner too.
    allocate(send_buffer(nnz,mxs:mxe+1,components), recv_buffer(nnz,mxs:mxe+1,components))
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

  function sample_fluid(point, dt) result(fluid)
    real, intent(in) :: point(3), dt
    real :: fluid(5), wx(2), wy(2), wz(2), x, y, fraction, height, lower_z, upper_z
    real :: first_center, wall_height, wall_speed, weight
    integer :: i, j, lower, upper, mid, a, b, c

    call horizontal_cell(point, i, j, x, y)
    wx = [1.0-x, x]
    wy = [1.0-y, y]

    first_center = level_height(1)
    height = min(level_height(nnz), max(first_center, point(3)))
    lower = 1
    upper = nnz
    do while (upper - lower > 1)
      mid = (lower + upper)/2
      if (level_height(mid) <= height) then
        lower = mid
      else
        upper = mid
      end if
    end do
    lower_z = level_height(lower)
    upper_z = level_height(upper)
    fraction = (height - lower_z) / (upper_z - lower_z)
    wz = [1.0-fraction, fraction]
    fluid = 0.0
    do c = 1, 2
      do b = 1, 2
        do a = 1, 2
          weight = wx(a)*wy(b)*wz(c)
          fluid(1:3) = fluid(1:3) + weight*wind_ext(lower+c-1,j+b-1,i+a-1,1:3)
          if (particle_evaporation) then
            fluid(4:5) = fluid(4:5) + weight*wind_ext(lower+c-1,j+b-1,i+a-1,theta_component:humidity_component)
          end if
        end do
      end do
    end do
    ! Continue horizontal velocity from the first center and blend w to the wall speed.
    if (point(3) < first_center) then
      wall_height = surface_height(point, 0.0)
      wall_speed = (surface_height(point, 1.0) - wall_height)/dt
      fraction = min(1.0,max(0.0,(point(3)-wall_height)/(first_center-wall_height)))
      fluid(3) = (1.0-fraction)*wall_speed + fraction*fluid(3)
    end if
  contains
    real function level_height(k)
      integer, intent(in) :: k
      level_height = zz(k)
      ! The halo is stored in (height, y, x, component) order.
      if (iflat == 2) level_height = bilinear(wind_ext(k,j:j+1,i:i+1,height_component), y, x)
    end function level_height
  end function sample_fluid

  subroutine open_trajectories
    integer :: obs_dim

    call nc_check(nf90_create(trim(path_seed)//'/particles.nc', nf90_clobber, ncid))
    call nc_check(nf90_put_att(ncid, nf90_global, 'integrator', 'Explicit position and backward-Euler Stokes drag'))
    if (particle_explicit) then
      call nc_check(nf90_put_att(ncid, nf90_global, 'initialization', 'explicit seeds'))
    else
      call nc_check(nf90_put_att(ncid, nf90_global, 'initialization', 'uniform random in physical volume'))
      call nc_check(nf90_put_att(ncid, nf90_global, 'particle_seed', particle_seed))
    end if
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
    call define_real('birth_time', 's', birth_var)
    call define_real('multiplicity', '1', multiplicity_var)
    call nc_check(nf90_put_att(ncid, multiplicity_var, 'long_name', 'Number of physical droplets represented by this parcel'))
    call define_real('salt_mass', 'kg', salt_var)
    call define_real('water_mass', 'kg', water_var)
    call define_real('surface_height', 'm', surface_var)
    if (particle_evaporation) then
      call nc_check(nf90_put_att(ncid, nf90_global, 'particle_salinity', particle_salinity))
      call define_real('droplet_temperature', 'K', temperature_var)
      call define_real('air_temperature', 'K', evap_var(1))
      call define_real('air_pressure', 'Pa', evap_var(2))
      call define_real('air_specific_humidity', 'kg kg-1', evap_var(3))
      call define_real('air_density', 'kg m-3', evap_var(4))
      call define_real('contact_radius', 'm', evap_var(5))
      call nc_check(nf90_def_var(ncid, 'evaporation_failed', nf90_int, [obs_dim], evap_var(6)))
      call nc_check(nf90_put_att(ncid, evap_var(6), 'flag_values', [0,1]))
      call nc_check(nf90_put_att(ncid, evap_var(6), 'flag_meanings', 'no_failure step_failed'))
    end if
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

    if (total > huge(next_record)-next_record) call fail('Droplet trajectory record index overflow')
    start = [next_record]
    call nc_check(nf90_put_var(ncid, id_var, int(gathered(id_field,:)), start=start))
    call nc_check(nf90_put_var(ncid, step_var, spread(step, 1, total), start=start))
    call nc_check(nf90_put_var(ncid, time_var, gathered(time_field,:), start=start))
    do axis = 1, 3
      call nc_check(nf90_put_var(ncid, position_var(axis), gathered(axis,:), start=start))
      call nc_check(nf90_put_var(ncid, velocity_var(axis), gathered(axis+3,:), start=start))
    end do
    call nc_check(nf90_put_var(ncid, radius_var, gathered(radius_field,:), start=start))
    call nc_check(nf90_put_var(ncid, birth_var, gathered(birth_field,:), start=start))
    call nc_check(nf90_put_var(ncid, multiplicity_var, particle_multiplicity(gathered(id_field,:)), start=start))
    call nc_check(nf90_put_var(ncid, salt_var, gathered(salt_field,:), start=start))
    call nc_check(nf90_put_var(ncid, water_var, &
                               droplet_water_mass(gathered(radius_field,:),gathered(salt_field,:)), start=start))
    call nc_check(nf90_put_var(ncid, surface_var, gathered(surface_field,:), start=start))
    call nc_check(nf90_put_var(ncid, status_var, int(gathered(status_field,:)), start=start))
    if (particle_evaporation) then
      call nc_check(nf90_put_var(ncid, temperature_var, gathered(temperature_field,:), start=start))
      do axis = 1, evap_fields-1
        call nc_check(nf90_put_var(ncid, evap_var(axis), gathered(surface_field+axis,:), start=start))
      end do
      call nc_check(nf90_put_var(ncid, evap_var(evap_fields), int(gathered(sample_fields,:)), start=start))
    end if
    call nc_check(nf90_sync(ncid))
    next_record = next_record + total
  end subroutine write_samples

  elemental real function particle_multiplicity(id) result(weight)
    real, intent(in) :: id
    weight = merge(spray_multiplicity,1.0,id > real(particle_count))
  end function particle_multiplicity

  real function salt_mass_at_birth(radius) result(mass)
    real, intent(in) :: radius
    mass = sphere_factor*water_density*particle_salinity*radius**3
  end function salt_mass_at_birth

  elemental real function droplet_water_mass(radius, salt_mass) result(mass)
    real, intent(in) :: radius, salt_mass
    mass = water_density*max(0.0,sphere_factor*radius**3-salt_mass/salt_density)
  end function droplet_water_mass

  subroutine open_budget
    integer :: time_dim, category, measure, xtype

    call nc_check(nf90_create(trim(path_seed)//'/spray_budget.nc', nf90_clobber, budget_ncid))
    call nc_check(nf90_put_att(budget_ncid, nf90_global, 'water_mass_definition', &
                              'Reference liquid density times wet volume minus dry salt volume'))
    call nc_check(nf90_put_att(budget_ncid, nf90_global, 'count_definition', 'Tracked parcels'))
    call nc_check(nf90_put_att(budget_ncid, nf90_global, 'mass_weighting', 'Physical mass summed with parcel multiplicity'))
    if (spray_enabled) then
      call nc_check(nf90_put_att(budget_ncid, nf90_global, 'spray_source', 'Andreas / Ortiz-Suslow (CM1LP testcase 15)'))
      call nc_check(nf90_put_att(budget_ncid, nf90_global, 'spray_multiplicity', spray_multiplicity))
      call nc_check(nf90_put_att(budget_ncid, nf90_global, 'spray_start_time', spray_start_time))
      call nc_check(nf90_put_att(budget_ncid, nf90_global, 'horizontal_area', xl*yl))
    end if
    call nc_check(nf90_def_dim(budget_ncid, 'time', nf90_unlimited, time_dim))
    call nc_check(nf90_def_var(budget_ncid, 'time', nf90_double, [time_dim], budget_time_var))
    call nc_check(nf90_put_att(budget_ncid, budget_time_var, 'units', 's'))
    call nc_check(nf90_def_var(budget_ncid, 'step', nf90_int, [time_dim], budget_step_var))
    if (spray_enabled) then
      call nc_check(nf90_def_var(budget_ncid, 'spray_u10', nf90_double, [time_dim], spray_u10_var))
      call nc_check(nf90_put_att(budget_ncid, spray_u10_var, 'units', 'm s-1'))
      call nc_check(nf90_put_att(budget_ncid, spray_u10_var, 'long_name', 'Domain mean 10 m horizontal wind speed'))
      call nc_check(nf90_def_var(budget_ncid, 'spray_number_flux', nf90_double, [time_dim], spray_number_flux_var))
      call nc_check(nf90_put_att(budget_ncid, spray_number_flux_var, 'units', 'm-2 s-1'))
      call nc_check(nf90_put_att(budget_ncid, spray_number_flux_var, 'long_name', 'Physical droplet ejection number flux'))
    end if
    do measure = 1, 3
      xtype = merge(nf90_int,nf90_double,measure == 1)
      do category = 1, 5
        call nc_check(nf90_def_var(budget_ncid, trim(budget_category(category))//'_'//trim(budget_measure(measure)), &
                                   xtype, [time_dim], budget_var(measure,category)))
        if (measure > 1) call nc_check(nf90_put_att(budget_ncid, budget_var(measure,category), 'units', 'kg'))
      end do
      call nc_check(nf90_def_var(budget_ncid, trim(budget_measure(measure))//'_balance_error', &
                                 xtype, [time_dim], budget_error_var(measure)))
      if (measure > 1) call nc_check(nf90_put_att(budget_ncid, budget_error_var(measure), 'units', 'kg'))
    end do
    call nc_check(nf90_def_var(budget_ncid, 'water_to_air_mass', nf90_double, [time_dim], water_to_air_var))
    call nc_check(nf90_put_att(budget_ncid, water_to_air_var, 'units', 'kg'))
    call nc_check(nf90_put_att(budget_ncid, water_to_air_var, 'long_name', 'Cumulative evaporation minus condensation'))
    call nc_check(nf90_enddef(budget_ncid))
  end subroutine open_budget

  subroutine write_budget(step, model_time, births, emitted_mass, events, air_exchange)
    integer, intent(in) :: step, births
    real, intent(in) :: model_time, emitted_mass(2), events(3,2), air_exchange
    real :: local(10), global(10), balance(3)
    integer :: ierr, category, measure, start(1)

    local(1:6) = reshape(events,[6])
    local(7) = sum(particle_multiplicity(owned(id_field,:))*droplet_water_mass(owned(radius_field,:),owned(salt_field,:)))
    local(8) = sum(particle_multiplicity(owned(id_field,:))*owned(salt_field,:))
    local(9) = size(owned,2)
    local(10) = air_exchange
    call MPI_Allreduce(local, global, size(local), MPI_REAL8, MPI_SUM, MPI_COMM_WORLD, ierr)
    call mpi_check(ierr, 'spray and deposition budget')
    if (.not. l_root) return

    budget(:,airborne) = [global(9),global(7),global(8)]
    if (spray_record == 1) budget(:,seeded) = budget(:,airborne)
    budget(:,emitted) = budget(:,emitted) + [real(births),emitted_mass]
    budget(:,deposited:lid_exit) = budget(:,deposited:lid_exit) + reshape(global(1:6),[3,2])
    water_to_air = water_to_air + global(10)
    balance = budget(:,seeded) + budget(:,emitted) - sum(budget(:,deposited:airborne),dim=2)
    balance(2) = balance(2)-water_to_air
    start = [spray_record]
    call nc_check(nf90_put_var(budget_ncid, budget_step_var, step, start=start))
    call nc_check(nf90_put_var(budget_ncid, budget_time_var, model_time, start=start))
    if (spray_enabled) then
      call nc_check(nf90_put_var(budget_ncid, spray_u10_var, spray_u10, start=start))
      call nc_check(nf90_put_var(budget_ncid, spray_number_flux_var, spray_number_flux, start=start))
    end if
    do category = 1, 5
      call nc_check(nf90_put_var(budget_ncid, budget_var(1,category), nint(budget(1,category)), start=start))
      do measure = 2, 3
        call nc_check(nf90_put_var(budget_ncid, budget_var(measure,category), budget(measure,category), start=start))
      end do
    end do
    call nc_check(nf90_put_var(budget_ncid, budget_error_var(1), nint(balance(1)), start=start))
    do measure = 2, 3
      call nc_check(nf90_put_var(budget_ncid, budget_error_var(measure), balance(measure), start=start))
    end do
    call nc_check(nf90_put_var(budget_ncid, water_to_air_var, water_to_air, start=start))
    call nc_check(nf90_sync(budget_ncid))
    spray_record = spray_record + 1
  end subroutine write_budget

  subroutine droplets_close
    integer :: ierr
    if (ncid /= -1) call nc_check(nf90_close(ncid))
    if (budget_ncid /= -1) call nc_check(nf90_close(budget_ncid))
    if (surface_comm /= MPI_COMM_NULL) then
      call MPI_Comm_free(surface_comm, ierr)
      call mpi_check(ierr, 'freeing surface communicator')
    end if
  end subroutine droplets_close

  subroutine nc_check(status)
    integer, intent(in) :: status
    if (status /= nf90_noerr) call fail('Droplet NetCDF: '//trim(nf90_strerror(status)))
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
