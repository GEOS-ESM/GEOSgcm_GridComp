module LIS_Transfer

   use iso_fortran_env, only: real32
   use ieee_arithmetic, only: ieee_is_finite
   use mpi, only: MPI_COMM_NULL, MPI_Comm_rank, MPI_SUCCESS
   use MAPL_Constants, only: MAPL_RADIUS, MAPL_RADIANS_TO_DEGREES
   use MAPL_LocStreamMod, only: MAPL_LocStream, MAPL_LocStreamGet, MAPL_LocStreamIsAssociated
   use LIS_coreMod, only: LIS_rc, LIS_domain, LIS_localPet, &
      LIS_ews_ind, LIS_ewe_ind, LIS_nss_ind, LIS_nse_ind, &
      LIS_ews_halo_ind, LIS_ewe_halo_ind, LIS_nss_halo_ind, LIS_nse_halo_ind
   use LIS_LMLCMod, only: LIS_LMLC
   use map_utils, only: PROJ_LATLON

   implicit none
   private

   public :: SurfaceTileGeometry, LISGridGeometry, LISTransferState
   public :: setup_transfer, surface_to_lis, lis_to_surface, cleanup_transfer
   public :: LIS_TRANSFER_NOT_IMPLEMENTED, LIS_MAPPING_UNSPECIFIED
   public :: extract_surface_tile_geometry, extract_lis_grid_geometry
   public :: LIS_TRANSFER_SUCCESS, LIS_TRANSFER_INVALID_GEOMETRY
   public :: LIS_AREA_STERADIANS, LIS_AREA_SQUARE_METRES

   integer, parameter :: LIS_TRANSFER_SUCCESS = 0
   integer, parameter :: LIS_TRANSFER_NOT_IMPLEMENTED = 1
   integer, parameter :: LIS_TRANSFER_INVALID_GEOMETRY = 2
   integer, parameter :: LIS_MAPPING_UNSPECIFIED = 0
   integer, parameter :: LIS_AREA_STERADIANS = 1
   integer, parameter :: LIS_AREA_SQUARE_METRES = 2

   type :: SurfaceTileGeometry
      integer, allocatable :: global_tile_id(:)
      integer, allocatable :: original_owner(:)
      integer, allocatable :: original_local_index(:)
      real(real32), allocatable :: longitude_degrees(:)
      real(real32), allocatable :: latitude_degrees(:)
      real(real32), allocatable :: area_m2(:)
      logical, allocatable :: land_mask(:)
   end type SurfaceTileGeometry

   type :: LISGridGeometry
      integer :: owner = -1
      integer :: global_column_bounds(2) = [1, 0]
      integer :: global_row_bounds(2) = [1, 0]
      integer :: owned_column_bounds(2) = [1, 0]
      integer :: owned_row_bounds(2) = [1, 0]
      integer :: buffer_column_bounds(2) = [1, 0]
      integer :: buffer_row_bounds(2) = [1, 0]
      real(real32), allocatable :: longitude_degrees(:)
      real(real32), allocatable :: latitude_degrees(:)
      logical, allocatable :: land_mask(:, :)
      logical, allocatable :: active_mask(:, :)
   end type LISGridGeometry

   type :: LISTransferState
      private
      type(SurfaceTileGeometry) :: surface_geometry
      type(LISGridGeometry) :: lis_geometry
      integer :: mapping_policy = LIS_MAPPING_UNSPECIFIED
      integer :: borrowed_communicator = MPI_COMM_NULL
      logical :: geometry_initialized = .false.
   end type LISTransferState

contains

   subroutine extract_surface_tile_geometry(land_child_stream, communicator, area_convention, geometry, rc)
      type(MAPL_LocStream), intent(in) :: land_child_stream
      integer, intent(in) :: communicator
      integer, intent(in) :: area_convention
      type(SurfaceTileGeometry), intent(out) :: geometry
      integer, intent(out) :: rc
      integer :: tile_count, tile_index, owner, status
      integer, pointer :: tile_ids(:)
      real, pointer :: tile_longitudes(:), tile_latitudes(:), tile_areas(:)
      type(SurfaceTileGeometry) :: extracted

      rc = LIS_TRANSFER_INVALID_GEOMETRY
      if (area_convention /= LIS_AREA_STERADIANS .and. area_convention /= LIS_AREA_SQUARE_METRES) return
      if (communicator == MPI_COMM_NULL) return
      if (.not. MAPL_LocStreamIsAssociated(land_child_stream)) return
      call MPI_Comm_rank(communicator, owner, status)
      if (status /= MPI_SUCCESS) return

      nullify(tile_ids, tile_longitudes, tile_latitudes, tile_areas)
      call MAPL_LocStreamGet(land_child_stream, NT_LOCAL=tile_count, LOCAL_ID=tile_ids, &
         TILELONS=tile_longitudes, TILELATS=tile_latitudes, TILEAREA=tile_areas, RC=status)
      validate_stream: block
         if (status /= 0) exit validate_stream
         if (tile_count < 0) exit validate_stream
         if (.not. associated(tile_ids)) exit validate_stream
         if (.not. associated(tile_longitudes)) exit validate_stream
         if (.not. associated(tile_latitudes)) exit validate_stream
         if (.not. associated(tile_areas)) exit validate_stream
         if (size(tile_ids) /= tile_count) exit validate_stream
         if (size(tile_longitudes) /= tile_count) exit validate_stream
         if (size(tile_latitudes) /= tile_count) exit validate_stream
         if (size(tile_areas) /= tile_count) exit validate_stream
         if (.not. all(ieee_is_finite(tile_longitudes))) exit validate_stream
         if (.not. all(ieee_is_finite(tile_latitudes))) exit validate_stream
         if (.not. all(ieee_is_finite(tile_areas))) exit validate_stream
         if (any(tile_areas <= 0.0)) exit validate_stream

         extracted%global_tile_id = tile_ids
         extracted%original_local_index = [(tile_index, tile_index=1,tile_count)]
         allocate(extracted%original_owner(tile_count), extracted%land_mask(tile_count))
         extracted%original_owner = owner
         extracted%land_mask = .true.
         extracted%longitude_degrees = real(tile_longitudes * MAPL_RADIANS_TO_DEGREES, real32)
         extracted%latitude_degrees = real(tile_latitudes * MAPL_RADIANS_TO_DEGREES, real32)
         select case (area_convention)
         case (LIS_AREA_STERADIANS)
            extracted%area_m2 = real(tile_areas * MAPL_RADIUS**2, real32)
         case (LIS_AREA_SQUARE_METRES)
            extracted%area_m2 = real(tile_areas, real32)
         end select
         if (.not. all(ieee_is_finite(extracted%longitude_degrees))) exit validate_stream
         if (.not. all(ieee_is_finite(extracted%latitude_degrees))) exit validate_stream
         if (.not. all(ieee_is_finite(extracted%area_m2))) exit validate_stream
         if (any(abs(extracted%latitude_degrees) > 90.0_real32)) exit validate_stream
         geometry = extracted
         rc = LIS_TRANSFER_SUCCESS
      end block validate_stream
#ifdef __GFORTRAN__
      if (associated(tile_longitudes)) deallocate(tile_longitudes)
      if (associated(tile_latitudes)) deallocate(tile_latitudes)
#endif
   end subroutine extract_surface_tile_geometry

   subroutine extract_lis_grid_geometry(nest, communicator, geometry, rc)
      integer, intent(in) :: nest
      integer, intent(in) :: communicator
      type(LISGridGeometry), intent(out) :: geometry
      integer, intent(out) :: rc
      integer :: owner, rank_index, status, column_count, row_count, cell_count
      type(LISGridGeometry) :: extracted

      rc = LIS_TRANSFER_INVALID_GEOMETRY
      if (communicator == MPI_COMM_NULL) return
      if (.not. allocated(LIS_domain)) return
      if (.not. allocated(LIS_LMLC)) return
      if (nest < lbound(LIS_domain, 1) .or. nest > ubound(LIS_domain, 1)) return
      if (nest < lbound(LIS_LMLC, 1) .or. nest > ubound(LIS_LMLC, 1)) return
      if (.not. allocated(LIS_rc%gnc) .or. .not. allocated(LIS_rc%gnr)) return
      if (.not. allocated(LIS_rc%lnc) .or. .not. allocated(LIS_rc%lnr)) return
      if (.not. allocated(LIS_rc%lnc_red) .or. .not. allocated(LIS_rc%lnr_red)) return
      if (nest < lbound(LIS_rc%gnc, 1) .or. nest > ubound(LIS_rc%gnc, 1)) return
      if (nest < lbound(LIS_rc%gnr, 1) .or. nest > ubound(LIS_rc%gnr, 1)) return
      if (nest < lbound(LIS_rc%lnc, 1) .or. nest > ubound(LIS_rc%lnc, 1)) return
      if (nest < lbound(LIS_rc%lnr, 1) .or. nest > ubound(LIS_rc%lnr, 1)) return
      if (nest < lbound(LIS_rc%lnc_red, 1) .or. nest > ubound(LIS_rc%lnc_red, 1)) return
      if (nest < lbound(LIS_rc%lnr_red, 1) .or. nest > ubound(LIS_rc%lnr_red, 1)) return
      if (.not. allocated(LIS_domain(nest)%lon)) return
      if (.not. allocated(LIS_domain(nest)%lat)) return
      if (.not. allocated(LIS_domain(nest)%gindex)) return
      if (.not. allocated(LIS_LMLC(nest)%landmask)) return
      if (.not. LIS_domain(nest)%lisproj%init) return
      if (LIS_domain(nest)%lisproj%code /= PROJ_LATLON) return
      if (.not. ieee_is_finite(LIS_domain(nest)%lisproj%dlon)) return
      if (.not. ieee_is_finite(LIS_domain(nest)%lisproj%dlat)) return
      if (LIS_domain(nest)%lisproj%dlon <= 0.0 .or. LIS_domain(nest)%lisproj%dlat <= 0.0) return

      call MPI_Comm_rank(communicator, owner, status)
      if (status /= MPI_SUCCESS) return
      if (owner /= LIS_localPet) return
      rank_index = owner + 1
      extracted%owner = owner
      extracted%global_column_bounds = [1, LIS_rc%gnc(nest)]
      extracted%global_row_bounds = [1, LIS_rc%gnr(nest)]
      if (LIS_rc%gnc(nest) < 1 .or. LIS_rc%gnr(nest) < 1) return
      if (.not. extract_bounds(LIS_ews_ind, LIS_ewe_ind, nest, rank_index, extracted%owned_column_bounds)) return
      if (.not. extract_bounds(LIS_nss_ind, LIS_nse_ind, nest, rank_index, extracted%owned_row_bounds)) return
      if (.not. extract_bounds(LIS_ews_halo_ind, LIS_ewe_halo_ind, nest, rank_index, &
         extracted%buffer_column_bounds)) return
      if (.not. extract_bounds(LIS_nss_halo_ind, LIS_nse_halo_ind, nest, rank_index, &
         extracted%buffer_row_bounds)) return
      if (extracted%buffer_column_bounds(1) < 1 .or. &
         extracted%buffer_column_bounds(2) > LIS_rc%gnc(nest)) return
      if (extracted%buffer_row_bounds(1) < 1 .or. &
         extracted%buffer_row_bounds(2) > LIS_rc%gnr(nest)) return
      if (extracted%owned_column_bounds(1) < extracted%buffer_column_bounds(1) .or. &
         extracted%owned_column_bounds(2) > extracted%buffer_column_bounds(2)) return
      if (extracted%owned_row_bounds(1) < extracted%buffer_row_bounds(1) .or. &
         extracted%owned_row_bounds(2) > extracted%buffer_row_bounds(2)) return
      if (extracted%owned_column_bounds(2) - extracted%owned_column_bounds(1) + 1 /= LIS_rc%lnc_red(nest)) return
      if (extracted%owned_row_bounds(2) - extracted%owned_row_bounds(1) + 1 /= LIS_rc%lnr_red(nest)) return
      column_count = extracted%buffer_column_bounds(2) - extracted%buffer_column_bounds(1) + 1
      row_count = extracted%buffer_row_bounds(2) - extracted%buffer_row_bounds(1) + 1
      if (column_count /= LIS_rc%lnc(nest) .or. row_count /= LIS_rc%lnr(nest)) return
      if (column_count /= LIS_domain(nest)%lisproj%nx .or. row_count /= LIS_domain(nest)%lisproj%ny) return
      if (column_count > huge(cell_count) / row_count) return
      cell_count = column_count * row_count
      if (size(LIS_domain(nest)%lon) /= cell_count .or. size(LIS_domain(nest)%lat) /= cell_count) return
      if (any(shape(LIS_domain(nest)%gindex) /= [column_count, row_count])) return
      if (any(shape(LIS_LMLC(nest)%landmask) /= [column_count, row_count])) return
      if (.not. all(ieee_is_finite(LIS_domain(nest)%lon))) return
      if (.not. all(ieee_is_finite(LIS_domain(nest)%lat))) return
      if (.not. all(ieee_is_finite(LIS_LMLC(nest)%landmask))) return
      if (any(abs(LIS_domain(nest)%lat) > 90.0)) return

      allocate(extracted%longitude_degrees(cell_count), extracted%latitude_degrees(cell_count))
      allocate(extracted%land_mask(column_count, row_count), extracted%active_mask(column_count, row_count))
      extracted%longitude_degrees = real(LIS_domain(nest)%lon, real32)
      extracted%latitude_degrees = real(LIS_domain(nest)%lat, real32)
      extracted%land_mask = LIS_LMLC(nest)%landmask == 1.0
      extracted%active_mask = LIS_domain(nest)%gindex > 0
      if (.not. all(ieee_is_finite(extracted%longitude_degrees))) return
      if (.not. all(ieee_is_finite(extracted%latitude_degrees))) return
      geometry = extracted
      rc = LIS_TRANSFER_SUCCESS
   end subroutine extract_lis_grid_geometry

   logical function extract_bounds(start_indices, end_indices, nest, rank_index, bounds) result(valid)
      integer, allocatable, intent(in) :: start_indices(:, :), end_indices(:, :)
      integer, intent(in) :: nest, rank_index
      integer, intent(out) :: bounds(2)

      valid = .false.
      bounds = [1, 0]
      if (.not. allocated(start_indices) .or. .not. allocated(end_indices)) return
      if (nest < lbound(start_indices, 1) .or. nest > ubound(start_indices, 1)) return
      if (nest < lbound(end_indices, 1) .or. nest > ubound(end_indices, 1)) return
      if (rank_index < lbound(start_indices, 2) .or. rank_index > ubound(start_indices, 2)) return
      if (rank_index < lbound(end_indices, 2) .or. rank_index > ubound(end_indices, 2)) return
      bounds = [start_indices(nest, rank_index), end_indices(nest, rank_index)]
      valid = bounds(1) >= 1 .and. bounds(2) >= bounds(1)
   end function extract_bounds

   subroutine setup_transfer(surface_geometry, lis_geometry, transfer_state, rc)
      type(SurfaceTileGeometry), intent(in) :: surface_geometry
      type(LISGridGeometry), intent(in) :: lis_geometry
      type(LISTransferState), intent(inout) :: transfer_state
      integer, intent(out) :: rc

      rc = LIS_TRANSFER_NOT_IMPLEMENTED
   end subroutine setup_transfer

   subroutine surface_to_lis(transfer_state, source_name, source_tiles, destination_name, destination_buffer, rc)
      type(LISTransferState), intent(inout) :: transfer_state
      character(len=*), intent(in) :: source_name
      real(real32), intent(in) :: source_tiles(:)
      character(len=*), intent(in) :: destination_name
      real(real32), intent(inout) :: destination_buffer(:, :)
      integer, intent(out) :: rc

      rc = LIS_TRANSFER_NOT_IMPLEMENTED
   end subroutine surface_to_lis

   subroutine lis_to_surface(transfer_state, source_name, source_buffer, destination_name, destination_tiles, rc)
      type(LISTransferState), intent(inout) :: transfer_state
      character(len=*), intent(in) :: source_name
      real(real32), intent(in) :: source_buffer(:, :)
      character(len=*), intent(in) :: destination_name
      real(real32), intent(inout) :: destination_tiles(:)
      integer, intent(out) :: rc

      rc = LIS_TRANSFER_NOT_IMPLEMENTED
   end subroutine lis_to_surface

   subroutine cleanup_transfer(transfer_state, rc)
      type(LISTransferState), intent(inout) :: transfer_state
      integer, intent(out) :: rc

      rc = LIS_TRANSFER_NOT_IMPLEMENTED
   end subroutine cleanup_transfer

end module LIS_Transfer