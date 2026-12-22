#define _RC rc=rc); call check(rc, __LINE__
#define _ASSERT(condition, message) call require(condition, message)

! Synthetic test of the production LIS-to-GEOS transfer
! No LIS configuration or input data are needed. From the build directory:
!   make build-tests && ctest -L GEOS-LIS --output-on-failure
! The ctests run 1 PET, 2 PETs, and 2 PETs with `empty` or `shared` destinations
! Each run checks the baseline mapping, one deactivated cell, one moved centre, and two guards
! It then checks four value patterns with one stored route and newly allocated buffers
! Success prints PASS on each PET and exits normally; a failed check aborts the MPI run

program test_lis_to_geos

   use iso_fortran_env, only: real32
   use ESMF
   use GeosLisTransfer, only: create_lis_grid, make_lis_to_geos_route, lis_to_geos
   use GeosLisTransfer, only: check_lis_to_geos_route
   use LIS_coreMod, only: LIS_rc, LIS_domain, LIS_npes, LIS_localPet
   use LIS_coreMod, only: LIS_ews_ind, LIS_ewe_ind, LIS_nss_ind, LIS_nse_ind
   use LIS_coreMod, only: LIS_ews_halo_ind, LIS_ewe_halo_ind, LIS_nss_halo_ind, LIS_nse_halo_ind

   implicit none

   integer, parameter :: NEST = 1

   type(ESMF_VM) :: vm
   type(ESMF_Grid) :: grid
   type(ESMF_DistGrid) :: distgrid
   type(ESMF_LocStream) :: stream
   type(ESMF_RouteHandle) :: route, transpose_route
   real(ESMF_KIND_R8), pointer :: longitude(:), latitude(:)
   integer, allocatable :: tile_ids(:)
   integer :: rc, pet, column, row, global_column, global_row, flat_index
   integer :: local_count, global_count, point, cell_id, owner, lower_width(2)
   integer :: mismatch_counts(4), expected_counts(4)
   character(len=32) :: mode

   call ESMF_Initialize(vm=vm, logkindflag=ESMF_LOGKIND_MULTI, _RC)
   call ESMF_VMGet(vm, localPet=LIS_localPet, petCount=LIS_npes, _RC)

   ! no argument - distribute destinations across PETs
   ! empty - put them all on PET 0 and requires multiple PETs
   call get_command_argument(1, mode)
   _ASSERT(mode == '' .or. mode == 'empty' .or. mode == 'shared', 'unknown test mode')
   _ASSERT(mode /= 'empty' .or. LIS_npes > 1, 'empty mode needs multiple PETs')

   ! Synthetic LIS grid
   ! Each PET owns a rectangle 4 columns x 3 rows within the global nest
   ! Together, all PETs form a global grid of 4 * LIS_npes columns and 3 rows

   ! Populate only the LIS metadata needed by the production Grid and Field wrappers
   allocate(LIS_rc%gnc(NEST), LIS_rc%gnr(NEST), LIS_rc%lnc(NEST), LIS_rc%lnr(NEST))
   allocate(LIS_rc%lnc_red(NEST), LIS_rc%lnr_red(NEST), LIS_domain(NEST))
   allocate(LIS_ews_ind(NEST, LIS_npes), LIS_ewe_ind(NEST, LIS_npes))
   allocate(LIS_nss_ind(NEST, LIS_npes), LIS_nse_ind(NEST, LIS_npes))
   allocate(LIS_ews_halo_ind(NEST, LIS_npes), LIS_ewe_halo_ind(NEST, LIS_npes))
   allocate(LIS_nss_halo_ind(NEST, LIS_npes), LIS_nse_halo_ind(NEST, LIS_npes))

   ! Global dimensions
   LIS_rc%gnc = 4 * LIS_npes
   LIS_rc%gnr = 3
   ! Local dimensions (excluding halos)
   LIS_rc%lnc_red = 4
   LIS_rc%lnr_red = 3
   do pet = 1, LIS_npes
      ! Define each PET’s owned rectangle and its halo-inclusive bounds
      ! Ownership is split along the columns, with each PET owning all 3 rows
      LIS_ews_ind(NEST, pet) = 4 * (pet - 1) + 1
      LIS_ewe_ind(NEST, pet) = 4 * pet
      LIS_nss_ind(NEST, pet) = 1
      LIS_nse_ind(NEST, pet) = 3
      ! Halo widths differ on opposite sides of the owned rectangle
      ! Asymmetric padding, varying by PET, exposes incorrect owned-cell offsets
      LIS_ews_halo_ind(NEST, pet) = LIS_ews_ind(NEST, pet) - 1 - mod(pet, 2)
      LIS_ewe_halo_ind(NEST, pet) = LIS_ewe_ind(NEST, pet) + 1
      LIS_nss_halo_ind(NEST, pet) = 0
      LIS_nse_halo_ind(NEST, pet) = 5
   end do

   ! ESMF PET IDs are zero-based, LIS decomposition arrays are one-based
   pet = LIS_localPet + 1
   ! Local cell counts, including halos
   LIS_rc%lnc = LIS_ewe_halo_ind(NEST, pet) - LIS_ews_halo_ind(NEST, pet) + 1
   LIS_rc%lnr = LIS_nse_halo_ind(NEST, pet) - LIS_nss_halo_ind(NEST, pet) + 1
   ! West and south halo widths offset owned cells within the one-based local buffer
   ! The south width is one because the owned rows start at 1 and the halo rows at 0
   lower_width = [LIS_ews_ind(NEST, pet) - LIS_ews_halo_ind(NEST, pet), 1]

   ! Allocate one longitude and latitude per local cell, including halo padding
   allocate(LIS_domain(NEST)%lon(LIS_rc%lnc(NEST) * LIS_rc%lnr(NEST)))
   allocate(LIS_domain(NEST)%lat(LIS_rc%lnc(NEST) * LIS_rc%lnr(NEST)))

   ! Fill coordinates for the full local buffer, continuing the pattern through halos
   do row = 1, LIS_rc%lnr(NEST)
      ! Convert local row and column indices to global indices using the halo origins
      global_row = LIS_nss_halo_ind(NEST, pet) + row - 1
      do column = 1, LIS_rc%lnc(NEST)
         global_column = LIS_ews_halo_ind(NEST, pet) + column - 1
         ! Flatten the local rectangle with columns varying fastest, as LIS expects
         flat_index = column + (row - 1) * LIS_rc%lnc(NEST)
         ! Assign degree coordinates with one-degree spacing in each direction
         LIS_domain(NEST)%lon(flat_index) = -100.0 + real(global_column)
         LIS_domain(NEST)%lat(flat_index) = 30.0 + real(global_row)
      end do
   end do

   ! Mapping check inputs: one-degree spacing, owned cells active, halo cells inactive
   LIS_rc%lis_map_proj = 'latlon'
   LIS_domain(NEST)%dx = 1.0
   LIS_domain(NEST)%dy = 1.0
   allocate(LIS_domain(NEST)%gindex(LIS_rc%lnc(NEST), LIS_rc%lnr(NEST)), source=-1)
   LIS_domain(NEST)%gindex( &
        lower_width(1) + 1 : lower_width(1) + 4, &
        lower_width(2) + 1 : lower_width(2) + 3) = 1

   ! All of the LIS metadata is now populated, so create the LIS grid
   grid = create_lis_grid(_RC)

   ! Synthetic GEOS destination distribution, represented by ESMF LocStream

   ! Global and local counts
   global_count = LIS_rc%gnc(NEST) * LIS_rc%gnr(NEST)
   local_count = 0
   do cell_id = global_count, 1, -1
      owner = mod(cell_id, LIS_npes)
      if (mode == 'empty') owner = 0
      if (owner == LIS_localPet) local_count = local_count + 1
   end do
   ! Store IDs of local cells in descending order
   allocate(tile_ids(local_count))
   point = 0
   do cell_id = global_count, 1, -1
      owner = mod(cell_id, LIS_npes)
      if (mode == 'empty') owner = 0
      if (owner /= LIS_localPet) cycle
      point = point + 1
      tile_ids(point) = cell_id
      if (mode == 'shared' .and. cell_id == 2) tile_ids(point) = 1
   end do

   ! Create the ESMF LocStream for the local destinations
   stream = ESMF_LocStreamCreate(localCount=local_count, coordSys=ESMF_COORDSYS_SPH_DEG, _RC)
   ! Assign coordinates to the LocStream
   call ESMF_LocStreamAddKey(stream, keyName='ESMF:Lon', keyTypeKind=ESMF_TYPEKIND_R8, _RC)
   call ESMF_LocStreamAddKey(stream, keyName='ESMF:Lat', keyTypeKind=ESMF_TYPEKIND_R8, _RC)
   if (local_count > 0) then
      call ESMF_LocStreamGetKey(stream, keyName='ESMF:Lon', farray=longitude, _RC)
      call ESMF_LocStreamGetKey(stream, keyName='ESMF:Lat', farray=latitude, _RC)
      do point = 1, local_count
         global_column = mod(tile_ids(point) - 1, LIS_rc%gnc(NEST)) + 1
         global_row = (tile_ids(point) - 1) / LIS_rc%gnc(NEST) + 1
         ! A small offset avoids coincident points while keeping the named cell uniquely nearest
         longitude(point) = -100.0_ESMF_KIND_R8 + global_column + 0.01_ESMF_KIND_R8
         latitude(point) = 30.0_ESMF_KIND_R8 + global_row + 0.01_ESMF_KIND_R8
      end do
   end if

   ! Create the route handle for LIS to GEOS transfer
   call make_lis_to_geos_route(grid, stream, route, transpose_route, _RC)

   ! In shared mode, tiles on different PETs choose cell 1 and leave cell 2 unused.
   expected_counts = 0
   if (mode == 'shared') expected_counts = [0, 1, 1, 0]
   call check_lis_to_geos_route(grid, stream, route, transpose_route, mismatch_counts, _RC)
   _ASSERT(all(mismatch_counts == expected_counts), 'unexpected baseline mapping counts')
   ! Deactivating one owned cell on PET 0 must show up as one inactive cell in use
   if (LIS_localPet == 0) LIS_domain(NEST)%gindex(lower_width(1) + 1, lower_width(2) + 1) = -1
   expected_counts(4) = 1
   call check_lis_to_geos_route(grid, stream, route, transpose_route, mismatch_counts, _RC)
   _ASSERT(all(mismatch_counts == expected_counts), 'mapping check misses an inactive cell in use')
   ! The stored route is unchanged when the LIS coordinate array is modified
   if (LIS_localPet == 0) then
      LIS_domain(NEST)%gindex(lower_width(1) + 1, lower_width(2) + 1) = 1
      flat_index = lower_width(1) + 1 + lower_width(2) * LIS_rc%lnc(NEST)
      LIS_domain(NEST)%lon(flat_index) = LIS_domain(NEST)%lon(flat_index) + 1.0
   end if
   expected_counts(4) = 0
   expected_counts(1) = 1
   if (mode == 'shared') expected_counts(1) = 2
   call check_lis_to_geos_route(grid, stream, route, transpose_route, mismatch_counts, _RC)
   _ASSERT(all(mismatch_counts == expected_counts), 'mapping check misses tiles too far from their cell')

   LIS_rc%lis_map_proj = 'lambert'
   call check_lis_to_geos_route(grid, stream, route, transpose_route, mismatch_counts, rc=rc)
   _ASSERT(rc /= ESMF_SUCCESS, 'mapping check accepts a non-latlon grid')
   LIS_rc%lis_map_proj = 'latlon'
   LIS_domain(NEST)%dy = 0.0
   call check_lis_to_geos_route(grid, stream, route, transpose_route, mismatch_counts, rc=rc)
   _ASSERT(rc /= ESMF_SUCCESS, 'mapping check accepts dy = 0')
   LIS_domain(NEST)%dy = 1.0

   ! Run 4 transfers using the same route handle, with different source values
   ! 1: 1.0 - check if every destination receives a value
   ! 2: global cell id - check if nearest cell mapping and destination order is correct
   ! 3: 7.0 - check if reusing the route reads new values
   ! 4: 1000 + global cell id - check if mapping remains correct with another pattern
   call run_case(1)
   call run_case(2)
   call run_case(3)
   call run_case(4)

   ! Clean up and release resources after all test cases have run
   call ESMF_FieldRegridRelease(transpose_route, _RC)
   call ESMF_FieldRegridRelease(route, _RC)
   call ESMF_LocStreamDestroy(stream, _RC)
   call ESMF_GridGet(grid, distgrid=distgrid, _RC)
   call ESMF_GridDestroy(grid, _RC)
   call ESMF_DistGridDestroy(distgrid, _RC)
   deallocate(tile_ids, LIS_domain)
   deallocate(LIS_rc%gnc, LIS_rc%gnr, LIS_rc%lnc, LIS_rc%lnr, LIS_rc%lnc_red, LIS_rc%lnr_red)
   deallocate(LIS_ews_ind, LIS_ewe_ind, LIS_nss_ind, LIS_nse_ind)
   deallocate(LIS_ews_halo_ind, LIS_ewe_halo_ind, LIS_nss_halo_ind, LIS_nse_halo_ind)
   write(*, '(a,i0,a,i0,a)') 'PASS: PET ', LIS_localPet, ', ', local_count, &
      ' destinations, four transfers, three mapping checks, two guard checks'
   call ESMF_Finalize(rc=rc)
   if (rc /= ESMF_SUCCESS) stop 1

contains

   subroutine run_case(case_number)
      integer, intent(in) :: case_number
      real(real32), allocatable, target :: source(:, :), destination(:)
      real(real32), allocatable :: original(:, :), expected(:)
      integer :: owned_column, owned_row, source_column, source_row, owned_id

      ! Local allocatables are released on return, so every case wraps newly allocated buffers
      allocate(source(LIS_rc%lnc(NEST), LIS_rc%lnr(NEST)), destination(local_count), expected(local_count))
      ! Distinct sentinels expose halo reads and destinations left unwritten
      source = -9999.0_real32
      destination = -8888.0_real32
      do owned_row = 1, 3
         do owned_column = 1, 4
            source_column = owned_column + lower_width(1)
            source_row = owned_row + lower_width(2)
            owned_id = LIS_ews_ind(NEST, pet) + owned_column - 1 + (owned_row - 1) * LIS_rc%gnc(NEST)
            source(source_column, source_row) = test_value(case_number, owned_id)
         end do
      end do
      ! Expected values come from destination cell IDs, independently of the stored route
      do point = 1, local_count
         expected(point) = test_value(case_number, tile_ids(point))
      end do
      original = source
      call lis_to_geos(route, grid, source, stream, destination, _RC)
      ! Nearest-neighbor copies these exactly representable integers without interpolation
      _ASSERT(all(destination == expected), 'destination values differ from expected nearest cells')
      ! Field destruction must preserve the caller-owned source, including its halo padding
      _ASSERT(all(source == original), 'source or halo values changed')
   end subroutine run_case

   function test_value(case_number, identifier) result(value)
      integer, intent(in) :: case_number, identifier
      real(real32) :: value

      select case (case_number)
      case (1)
         value = 1.0_real32
      case (2)
         value = real(identifier, real32)
      case (3)
         value = 7.0_real32
      case default
         value = real(1000 + identifier, real32)
      end select
   end function test_value

   subroutine check(return_code, line_number)
      integer, intent(in) :: return_code, line_number

      if (return_code == ESMF_SUCCESS) return
      write(*, '(a,i0,a,i0,a,i0)') 'FAIL: PET ', LIS_localPet, ', line ', line_number, ', rc ', return_code
      call ESMF_Finalize(endflag=ESMF_END_ABORT, rc=rc)
      stop 1
   end subroutine check

   subroutine require(condition, message)
      logical, intent(in) :: condition
      character(len=*), intent(in) :: message

      if (condition) return
      write(*, '(a,i0,2a)') 'FAIL: PET ', LIS_localPet, ': ', message
      call ESMF_Finalize(endflag=ESMF_END_ABORT, rc=rc)
      stop 1
   end subroutine require

end program test_lis_to_geos
