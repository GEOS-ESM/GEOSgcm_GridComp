! Calls pyMLINC.core.run with the 1-degree fields of a geosgcm_prog file,
! as compute_ml_inc in GEOS_mkiauGridComp does on root.

#define _RC rc=rc); call check(rc, __LINE__

program driver

   use mapl_PythonCall_api
   use netcdf

   implicit none

   integer, parameter :: im = 360, jm = 181, lm = 181
   character(*), parameter :: path = &
   character(*), parameter :: path = &
        '/discover/nobackup/jli30/data/geos_prog/REPLAY_M2-100KM-L181-AMIP-GFDL.geosgcm_prog.20021230_1500z.nc4'
   real, allocatable, target :: u(:,:,:), v(:,:,:), t(:,:,:)
   real, allocatable, target :: qv(:,:,:), ql(:,:,:), qi(:,:,:), qr(:,:,:), qs(:,:,:), qg(:,:,:)
   real, allocatable, target :: ps(:,:), dtdt(:,:,:)
   type(MAPL_PythonArgs) :: args
   integer :: rc

   call read_inputs(path, u, v, t, qv, ql, qi, qr, qs, qg, ps)
   allocate(dtdt(im, jm, lm), source=0.0)

   call MAPL_PythonAddArg(args, 'u', u, _RC)
   call MAPL_PythonAddArg(args, 'v', v, _RC)
   call MAPL_PythonAddArg(args, 't', t, _RC)
   call MAPL_PythonAddArg(args, 'qv', qv, _RC)
   call MAPL_PythonAddArg(args, 'ql', ql, _RC)
   call MAPL_PythonAddArg(args, 'qi', qi, _RC)
   call MAPL_PythonAddArg(args, 'qr', qr, _RC)
   call MAPL_PythonAddArg(args, 'qs', qs, _RC)
   call MAPL_PythonAddArg(args, 'qg', qg, _RC)
   call MAPL_PythonAddArg(args, 'ps', ps, _RC)
   call MAPL_PythonAddArg(args, 'dtdt', dtdt, _RC)

   call MAPL_PythonCheck('pyMLINC.core', 'run', args, _RC)
   call MAPL_PythonCall('pyMLINC.core', 'run', args, _RC)
   call MAPL_PythonClearArgs(args)

   print '(a, 3(1x, g0))', '[pyMLINC] Fortran - dtdt (sum, min, max):', sum(real(dtdt, kind=8)), minval(dtdt), maxval(dtdt)

contains

   subroutine read_inputs(path, u, v, t, qv, ql, qi, qr, qs, qg, ps)
      character(*), intent(in) :: path
      real, allocatable, intent(out) :: u(:,:,:), v(:,:,:), t(:,:,:)
      real, allocatable, intent(out) :: qv(:,:,:), ql(:,:,:), qi(:,:,:), qr(:,:,:), qs(:,:,:), qg(:,:,:)
      real, allocatable, intent(out) :: ps(:,:)

      integer :: ncid

      call check(nf90_open(path, NF90_NOWRITE, ncid), __LINE__)
      call read_3d(ncid, 'U', u)
      call read_3d(ncid, 'V', v)
      call read_3d(ncid, 'T', t)
      call read_3d(ncid, 'QV', qv)
      call read_3d(ncid, 'QL', ql)
      call read_3d(ncid, 'QI', qi)
      call read_3d(ncid, 'QR', qr)
      call read_3d(ncid, 'QS', qs)
      call read_3d(ncid, 'QG', qg)
      call read_2d(ncid, 'PS', ps)
      call check(nf90_close(ncid), __LINE__)
   end subroutine read_inputs

   subroutine read_3d(ncid, name, x)
      integer, intent(in) :: ncid
      character(*), intent(in) :: name
      real, allocatable, intent(out) :: x(:,:,:)

      integer :: varid
      integer, allocatable :: count(:)

      allocate(x(im, jm, lm))
      call inquire_var(ncid, name, shape(x), varid, count)
      call check(nf90_get_var(ncid, varid, x, count=count), __LINE__)
   end subroutine read_3d

   subroutine read_2d(ncid, name, x)
      integer, intent(in) :: ncid
      character(*), intent(in) :: name
      real, allocatable, intent(out) :: x(:,:)

      integer :: varid
      integer, allocatable :: count(:)

      allocate(x(im, jm))
      call inquire_var(ncid, name, shape(x), varid, count)
      call check(nf90_get_var(ncid, varid, x, count=count), __LINE__)
   end subroutine read_2d

   ! Checks that the leading dimensions of name are dims and any others (time) have length 1.
   subroutine inquire_var(ncid, name, dims, varid, count)
      integer, intent(in) :: ncid
      character(*), intent(in) :: name
      integer, intent(in) :: dims(:)
      integer, intent(out) :: varid
      integer, allocatable, intent(out) :: count(:)

      integer :: ndims, i
      integer :: dimids(NF90_MAX_VAR_DIMS)

      call check(nf90_inq_varid(ncid, name, varid), __LINE__)
      call check(nf90_inquire_variable(ncid, varid, ndims=ndims, dimids=dimids), __LINE__)
      if (ndims < size(dims)) then
         print *, '[pyMLINC] driver - ', name, ' has ', ndims, ' dimensions, expected at least ', size(dims)
         error stop 1
      end if
      allocate(count(ndims))
      do i = 1, ndims
         call check(nf90_inquire_dimension(ncid, dimids(i), len=count(i)), __LINE__)
      end do
      if (any(count(:size(dims)) /= dims) .or. any(count(size(dims)+1:) /= 1)) then
         print *, '[pyMLINC] driver - ', name, ' has shape ', count, ', expected ', dims, ' (plus dimensions of length 1)'
         error stop 1
      end if
   end subroutine inquire_var

   subroutine check(rc, line)
      integer, intent(in) :: rc
      integer, intent(in) :: line
      if (rc /= 0) then
         print *, '[pyMLINC] driver - failed at line ', line, ' with rc = ', rc
         error stop 1
      end if
   end subroutine check

end program driver
