! GCC-only VMEC2000 NetCDF wout -> TERPSICHORE input generator.
!
! One execution writes:
!   1. fort.18
!   2. terpsichore_input
!
! Target contract: EPFL TERPSICHORE 1.2, EQINVM mixed radial grid.
! R/Z stay on the VMEC full mesh; GMNC and radial profiles stay on the
! VMEC half mesh with element 1 retained as the axis placeholder.
!
! Dependencies: gfortran and NetCDF-Fortran built with GCC.
! No pySTEL, LIBSTELL, Intel compiler, or TERPSICHORE library is used.

module wout2terps_types
   use iso_fortran_env, only: real64
   implicit none

   type :: vmec_data
      integer :: nfp = 0
      integer :: ns = 0
      integer :: mpol = 0
      integer :: ntor = 0
      integer :: mnmax = 0
      integer :: mnmax_nyq = 0
      integer :: itfsq = 0
      integer :: niter = 0
      logical :: lasym = .false.
      real(real64) :: wb = 0.0_real64
      real(real64) :: gamma = 0.0_real64
      real(real64) :: volume_p = 0.0_real64
      real(real64), allocatable :: xm(:), xn(:)
      real(real64), allocatable :: xm_nyq(:), xn_nyq(:)
      real(real64), allocatable :: rmnc(:,:), zmns(:,:), gmnc(:,:)
      real(real64), allocatable :: iotaf(:), iotas(:), mass(:)
      real(real64), allocatable :: pres(:), phips(:), vp(:)
   end type vmec_data

   type :: run_config
      character(len=1024) :: wout_file = ''
      character(len=1024) :: fort18_file = 'fort.18'
      character(len=1024) :: input_file = 'terpsichore_input'
      character(len=8) :: case_name = ''
      integer :: mode_n = 1
      integer :: npertmax = 3
      integer :: mms = 55
      integer :: msmax = -1
   end type run_config
end module wout2terps_types

module command_line_mod
   use wout2terps_types, only: run_config
   implicit none
contains

   subroutine parse_command_line(cfg)
      type(run_config), intent(inout) :: cfg
      integer :: argc, i, ios
      character(len=1024) :: arg, value

      argc = command_argument_count()
      if (argc == 0) then
         call print_usage()
         error stop 2
      end if

      call get_command_argument(1, arg)
      if (trim(arg) == '--help' .or. trim(arg) == '-h') then
         call print_usage()
         stop
      end if
      cfg%wout_file = trim(arg)

      i = 2
      do while (i <= argc)
         call get_command_argument(i, arg)
         select case (trim(arg))
         case ('--mode-n')
            call require_value(i, argc, arg, value)
            read(value, *, iostat=ios) cfg%mode_n
            if (ios /= 0) call bad_value(arg, value)
         case ('--npertmax')
            call require_value(i, argc, arg, value)
            read(value, *, iostat=ios) cfg%npertmax
            if (ios /= 0) call bad_value(arg, value)
         case ('--mms')
            call require_value(i, argc, arg, value)
            read(value, *, iostat=ios) cfg%mms
            if (ios /= 0) call bad_value(arg, value)
         case ('--msmax')
            call require_value(i, argc, arg, value)
            read(value, *, iostat=ios) cfg%msmax
            if (ios /= 0) call bad_value(arg, value)
         case ('--fort18')
            call require_value(i, argc, arg, value)
            cfg%fort18_file = trim(value)
         case ('--input')
            call require_value(i, argc, arg, value)
            cfg%input_file = trim(value)
         case ('--name')
            call require_value(i, argc, arg, value)
            if (len_trim(value) > len(cfg%case_name)) then
               write(*, '(a)') 'ERROR: --name is limited to 8 characters.'
               error stop 2
            end if
            cfg%case_name = trim(value)
         case ('--help', '-h')
            call print_usage()
            stop
         case default
            write(*, '(a)') 'ERROR: unknown option: '//trim(arg)
            call print_usage()
            error stop 2
         end select
         i = i + 1
      end do

      if (cfg%mode_n < 0) then
         write(*, '(a)') 'ERROR: --mode-n must be nonnegative.'
         error stop 2
      end if
      if (cfg%npertmax < 0) then
         write(*, '(a)') 'ERROR: --npertmax must be nonnegative.'
         error stop 2
      end if
      if (cfg%mms < 1 .or. cfg%mms > 55) then
         write(*, '(a)') 'ERROR: --mms must be between 1 and 55.'
         error stop 2
      end if
      if (cfg%msmax > 55 .or. cfg%msmax == 0 .or. cfg%msmax < -1) then
         write(*, '(a)') 'ERROR: --msmax must be between 1 and 55.'
         error stop 2
      end if
      if (cfg%msmax > cfg%mms) then
         write(*, '(a)') 'ERROR: --msmax cannot exceed --mms.'
         error stop 2
      end if
      if (len_trim(cfg%case_name) == 0) then
         cfg%case_name = make_case_name(cfg%wout_file, cfg%mode_n)
      end if
   end subroutine parse_command_line

   subroutine require_value(i, argc, option, value)
      integer, intent(inout) :: i
      integer, intent(in) :: argc
      character(len=*), intent(in) :: option
      character(len=*), intent(out) :: value

      if (i == argc) then
         write(*, '(a)') 'ERROR: missing value after '//trim(option)
         error stop 2
      end if
      i = i + 1
      call get_command_argument(i, value)
   end subroutine require_value

   subroutine bad_value(option, value)
      character(len=*), intent(in) :: option, value
      write(*, '(a)') 'ERROR: invalid value for '//trim(option)//': '//trim(value)
      error stop 2
   end subroutine bad_value

   function make_case_name(path, mode_n) result(name)
      character(len=*), intent(in) :: path
      integer, intent(in) :: mode_n
      character(len=8) :: name
      character(len=1024) :: base
      character(len=16) :: suffix
      integer :: slash, dot, ncopy

      base = trim(path)
      slash = scan(trim(base), '/', back=.true.)
      if (slash > 0) base = base(slash+1:)
      if (index(base, 'wout_') == 1) base = base(6:)
      dot = scan(trim(base), '.', back=.true.)
      if (dot > 1) base = base(:dot-1)

      write(suffix, '("_n",i0)') mode_n
      name = ''
      if (len_trim(suffix) >= len(name)) then
         name = suffix(len_trim(suffix)-len(name)+1:len_trim(suffix))
      else
         ncopy = min(len_trim(base), len(name)-len_trim(suffix))
         if (ncopy > 0) name(1:ncopy) = base(1:ncopy)
         if (ncopy == 0) then
            name = ''
            base = 'vmec'
            ncopy = min(4, len(name)-len_trim(suffix))
            name(1:ncopy) = base(1:ncopy)
         end if
         name(ncopy+1:ncopy+len_trim(suffix)) = trim(suffix)
      end if
   end function make_case_name

   subroutine print_usage()
      write(*, '(a)') 'Usage: wout2terps WOUT_FILE [options]'
      write(*, '(a)') ''
      write(*, '(a)') 'Writes fort.18 and terpsichore_input in the current directory.'
      write(*, '(a)') ''
      write(*, '(a)') 'Options:'
      write(*, '(a)') '  --mode-n N       perturbation mode family (default: 1)'
      write(*, '(a)') '  --npertmax N     sidebands on each side (default: 3)'
      write(*, '(a)') '  --mms N          declared displacement table maximum (default: 55)'
      write(*, '(a)') '  --msmax N        largest active displacement m (default: MMS)'
      write(*, '(a)') '  --fort18 FILE    equilibrium output (default: fort.18)'
      write(*, '(a)') '  --input FILE     control output (default: terpsichore_input)'
      write(*, '(a)') '  --name NAME      TERPSICHORE title, at most 8 characters'
      write(*, '(a)') ''
      write(*, '(a)') 'Example: wout2terps wout_case.nc --mode-n 1'
   end subroutine print_usage
end module command_line_mod

module vmec_netcdf_mod
   use iso_fortran_env, only: real64
   use netcdf
   use wout2terps_types, only: vmec_data
   implicit none
contains

   subroutine read_vmec_wout(filename, vmec)
      character(len=*), intent(in) :: filename
      type(vmec_data), intent(out) :: vmec
      integer :: ncid, status, lasym_i
      logical :: exists

      inquire(file=trim(filename), exist=exists)
      if (.not. exists) then
         write(*, '(a)') 'ERROR: wout file does not exist: '//trim(filename)
         error stop 3
      end if

      status = nf90_open(trim(filename), nf90_nowrite, ncid)
      call nc_check(status, 'opening '//trim(filename))

      call get_int_scalar(ncid, 'nfp', vmec%nfp)
      call get_int_scalar(ncid, 'ns', vmec%ns)
      call get_int_scalar(ncid, 'mpol', vmec%mpol)
      call get_int_scalar(ncid, 'ntor', vmec%ntor)
      call get_int_scalar(ncid, 'mnmax', vmec%mnmax)
      call get_int_scalar(ncid, 'mnmax_nyq', vmec%mnmax_nyq)
      call get_int_scalar(ncid, 'itfsq', vmec%itfsq)
      call get_int_scalar(ncid, 'niter', vmec%niter)
      call get_logical_scalar(ncid, 'lasym', lasym_i)
      vmec%lasym = (lasym_i /= 0)

      call get_real_scalar(ncid, 'wb', vmec%wb)
      call get_real_scalar(ncid, 'gamma', vmec%gamma)
      call get_real_scalar(ncid, 'volume_p', vmec%volume_p)

      call validate_dimensions(vmec)

      allocate(vmec%xm(vmec%mnmax), vmec%xn(vmec%mnmax))
      allocate(vmec%xm_nyq(vmec%mnmax_nyq), vmec%xn_nyq(vmec%mnmax_nyq))
      allocate(vmec%rmnc(vmec%mnmax, vmec%ns))
      allocate(vmec%zmns(vmec%mnmax, vmec%ns))
      allocate(vmec%gmnc(vmec%mnmax_nyq, vmec%ns))
      allocate(vmec%iotaf(vmec%ns), vmec%iotas(vmec%ns))
      allocate(vmec%mass(vmec%ns), vmec%pres(vmec%ns))
      allocate(vmec%phips(vmec%ns), vmec%vp(vmec%ns))

      call get_real_1d(ncid, 'xm', vmec%xm)
      call get_real_1d(ncid, 'xn', vmec%xn)
      call get_real_1d(ncid, 'xm_nyq', vmec%xm_nyq)
      call get_real_1d(ncid, 'xn_nyq', vmec%xn_nyq)
      call get_real_2d(ncid, 'rmnc', vmec%rmnc)
      call get_real_2d(ncid, 'zmns', vmec%zmns)
      call get_real_2d(ncid, 'gmnc', vmec%gmnc)
      call get_real_1d(ncid, 'iotaf', vmec%iotaf)
      call get_real_1d(ncid, 'iotas', vmec%iotas)
      call get_real_1d(ncid, 'mass', vmec%mass)
      call get_real_1d(ncid, 'pres', vmec%pres)
      call get_real_1d(ncid, 'phips', vmec%phips)
      call get_real_1d(ncid, 'vp', vmec%vp)

      status = nf90_close(ncid)
      call nc_check(status, 'closing '//trim(filename))

      if (vmec%lasym) then
         write(*, '(a)') 'ERROR: LASYM=T is not supported by the TERPSICHORE mapping.'
         error stop 4
      end if
   end subroutine read_vmec_wout

   subroutine validate_dimensions(vmec)
      type(vmec_data), intent(in) :: vmec
      if (vmec%nfp <= 0 .or. vmec%ns < 3 .or. vmec%mpol <= 0 .or. &
          vmec%ntor < 0 .or. &
          vmec%mnmax <= 0 .or. vmec%mnmax_nyq <= 0) then
         write(*, '(a)') 'ERROR: invalid VMEC dimensions in the wout file.'
         error stop 3
      end if
   end subroutine validate_dimensions

   subroutine get_int_scalar(ncid, name, value)
      integer, intent(in) :: ncid
      character(len=*), intent(in) :: name
      integer, intent(out) :: value
      integer :: varid, status

      status = nf90_inq_varid(ncid, trim(name), varid)
      call nc_check(status, 'finding variable '//trim(name))
      call check_scalar(ncid, varid, name)
      status = nf90_get_var(ncid, varid, value)
      call nc_check(status, 'reading variable '//trim(name))
   end subroutine get_int_scalar

   subroutine get_logical_scalar(ncid, name, value)
      integer, intent(in) :: ncid
      character(len=*), intent(in) :: name
      integer, intent(out) :: value
      integer :: varid, status

      status = nf90_inq_varid(ncid, trim(name)//'__logical__', varid)
      if (status /= nf90_noerr) then
         status = nf90_inq_varid(ncid, trim(name), varid)
      end if
      call nc_check(status, 'finding logical variable '//trim(name))
      call check_scalar(ncid, varid, name)
      status = nf90_get_var(ncid, varid, value)
      call nc_check(status, 'reading logical variable '//trim(name))
   end subroutine get_logical_scalar

   subroutine get_real_scalar(ncid, name, value)
      integer, intent(in) :: ncid
      character(len=*), intent(in) :: name
      real(real64), intent(out) :: value
      integer :: varid, status

      status = nf90_inq_varid(ncid, trim(name), varid)
      call nc_check(status, 'finding variable '//trim(name))
      call check_scalar(ncid, varid, name)
      status = nf90_get_var(ncid, varid, value)
      call nc_check(status, 'reading variable '//trim(name))
   end subroutine get_real_scalar

   subroutine get_real_1d(ncid, name, value)
      integer, intent(in) :: ncid
      character(len=*), intent(in) :: name
      real(real64), intent(out) :: value(:)
      integer :: varid, status

      status = nf90_inq_varid(ncid, trim(name), varid)
      call nc_check(status, 'finding variable '//trim(name))
      call check_array_shape(ncid, varid, name, shape(value))
      status = nf90_get_var(ncid, varid, value, count=shape(value))
      call nc_check(status, 'reading variable '//trim(name))
   end subroutine get_real_1d

   subroutine get_real_2d(ncid, name, value)
      integer, intent(in) :: ncid
      character(len=*), intent(in) :: name
      real(real64), intent(out) :: value(:,:)
      integer :: varid, status

      status = nf90_inq_varid(ncid, trim(name), varid)
      call nc_check(status, 'finding variable '//trim(name))
      call check_array_shape(ncid, varid, name, shape(value))
      status = nf90_get_var(ncid, varid, value, count=shape(value))
      call nc_check(status, 'reading variable '//trim(name))
   end subroutine get_real_2d

   subroutine check_scalar(ncid, varid, name)
      integer, intent(in) :: ncid, varid
      character(len=*), intent(in) :: name
      integer :: ndims, status

      status = nf90_inquire_variable(ncid, varid, ndims=ndims)
      call nc_check(status, 'inquiring about variable '//trim(name))
      if (ndims /= 0) then
         write(*, '(a)') 'ERROR: NetCDF variable '//trim(name)//' must be scalar.'
         error stop 3
      end if
   end subroutine check_scalar

   subroutine check_array_shape(ncid, varid, name, expected)
      integer, intent(in) :: ncid, varid
      character(len=*), intent(in) :: name
      integer, intent(in) :: expected(:)
      integer :: ndims, status, i
      integer :: dimids(nf90_max_var_dims)
      integer :: actual(nf90_max_var_dims)

      status = nf90_inquire_variable(ncid, varid, ndims=ndims, dimids=dimids)
      call nc_check(status, 'inquiring about variable '//trim(name))
      if (ndims /= size(expected)) then
         write(*, '(a,i0,a,i0)') 'ERROR: NetCDF variable '//trim(name)// &
            ' has rank ', ndims, ', expected ', size(expected)
         error stop 3
      end if

      do i = 1, ndims
         status = nf90_inquire_dimension(ncid, dimids(i), len=actual(i))
         call nc_check(status, 'inquiring about dimensions of '//trim(name))
      end do
      if (any(actual(1:ndims) /= expected)) then
         write(*, '(a)') 'ERROR: unexpected NetCDF shape for variable '//trim(name)
         write(*, '("       file shape:     ",*(i0,1x))') actual(1:ndims)
         write(*, '("       expected shape: ",*(i0,1x))') expected
         error stop 3
      end if
   end subroutine check_array_shape

   subroutine nc_check(status, context)
      integer, intent(in) :: status
      character(len=*), intent(in) :: context
      if (status /= nf90_noerr) then
         write(*, '(a)') 'ERROR: NetCDF failure while '//trim(context)
         write(*, '(a)') '       '//trim(nf90_strerror(status))
         error stop 3
      end if
   end subroutine nc_check
end module vmec_netcdf_mod

module terpsichore_writer_mod
   use iso_fortran_env, only: real64, iostat_end
   use iso_c_binding, only: c_char, c_int, c_null_char
   use ieee_arithmetic, only: ieee_is_finite
   use wout2terps_types, only: vmec_data, run_config
   implicit none
   interface
      function c_rename(old_path, new_path) bind(C, name='rename') result(status)
         import :: c_char, c_int
         character(kind=c_char), intent(in) :: old_path(*), new_path(*)
         integer(c_int) :: status
      end function c_rename
   end interface
contains

   subroutine write_fort18(filename, vmec)
      character(len=*), intent(in) :: filename
      type(vmec_data), intent(in) :: vmec
      integer :: iu, ios, js, imn, inyq, match_index, matches
      integer :: mpol_header, ntor_header
      integer, allocatable :: ordinary_hits(:)
      real(real64) :: sigc, tauc
      real(real64), parameter :: pi = acos(-1.0_real64)
      real(real64), parameter :: mu0 = 4.0_real64*pi*1.0e-7_real64
      real(real64), allocatable :: rmnc_nyq(:,:), zmns_nyq(:,:)
      real(real64), allocatable :: gmnc_out(:,:), vp_out(:)
      character(len=:), allocatable :: temp_filename

      call validate_fort18_source(vmec)
      temp_filename = trim(filename)//'.wout2terps.tmp'

      allocate(rmnc_nyq(vmec%mnmax_nyq, vmec%ns))
      allocate(zmns_nyq(vmec%mnmax_nyq, vmec%ns))
      allocate(gmnc_out(vmec%mnmax_nyq, vmec%ns))
      allocate(vp_out(vmec%ns))
      allocate(ordinary_hits(vmec%mnmax))
      rmnc_nyq = 0.0_real64
      zmns_nyq = 0.0_real64
      ordinary_hits = 0

      ! EQINVM consumes the VMEC half-mesh contract directly: the first
      ! radial entry is an unused axis placeholder and entries 2:NS are the
      ! NS-1 half-mesh values.  This also preserves VMEC's volume_p invariant.
      gmnc_out = vmec%gmnc
      vp_out = vmec%vp

      call validate_volume_contract(vmec, vp_out)

      do inyq = 1, vmec%mnmax_nyq
         matches = 0
         match_index = 0
         do imn = 1, vmec%mnmax
            if (nint(vmec%xm(imn)) == nint(vmec%xm_nyq(inyq)) .and. &
                nint(vmec%xn(imn)) == nint(vmec%xn_nyq(inyq))) then
               matches = matches + 1
               match_index = imn
            end if
         end do
         if (matches > 1) then
            call fort18_source_error('duplicate ordinary VMEC mode pair.')
         end if
         if (matches == 1) then
            ordinary_hits(match_index) = ordinary_hits(match_index) + 1
            rmnc_nyq(inyq, :) = vmec%rmnc(match_index, :)
            zmns_nyq(inyq, :) = vmec%zmns(match_index, :)
         end if
      end do

      if (any(ordinary_hits /= 1)) then
         write(*, '(a,i0,a,i0)') 'ERROR: mapped ', count(ordinary_hits == 1), &
            ' ordinary R/Z modes exactly once; expected ', vmec%mnmax
         call fort18_source_error('ordinary-to-Nyquist mode mapping is incomplete.')
      end if

      ! Preserve the legacy fort.18 header semantics used by the converter
      ! shipped with current TERPSICHORE: these are the VMEC equilibrium
      ! truncations, while MPNT is the number of Nyquist modes.
      mpol_header = vmec%mpol
      ntor_header = vmec%ntor
      if (vmec%mnmax_nyq > 9999 .or. vmec%ns > 9999 .or. &
          mpol_header > 9999 .or. ntor_header > 9999 .or. &
          vmec%mnmax > 9999 .or. &
          vmec%itfsq > 9999 .or. vmec%niter > 9999 .or. &
          vmec%itfsq < -999 .or. vmec%niter < -999) then
         write(*, '(a)') 'ERROR: a fort.18 header integer does not fit the required I4 format.'
         error stop 5
      end if

      open(newunit=iu, file=temp_filename, status='replace', &
         action='write', form='formatted', iostat=ios)
      if (ios /= 0) call file_error('opening', temp_filename, ios)

      write(iu, 840, iostat=ios) vmec%wb, vmec%gamma, &
         1.0_real64/real(vmec%nfp, real64), 0.0_real64, &
         vmec%mnmax_nyq, vmec%ns, mpol_header, ntor_header, &
         vmec%mnmax, 1, vmec%itfsq, vmec%niter, 0
      if (ios /= 0) then
         call fort18_write_error(iu, temp_filename, 'writing header', ios)
      end if

      do js = 1, vmec%ns
         do inyq = 1, vmec%mnmax_nyq
            sigc = 0.0_real64
            tauc = 0.0_real64
            if (nint(vmec%xm_nyq(inyq)) == 0 .and. &
                nint(vmec%xn_nyq(inyq)) == 0) then
               sigc = 1.0_real64
               tauc = 1.0_real64
            end if
            write(iu, 850, iostat=ios) vmec%xm_nyq(inyq), vmec%xn_nyq(inyq), &
               rmnc_nyq(inyq, js), zmns_nyq(inyq, js), &
               gmnc_out(inyq, js)
            if (ios /= 0) then
               call fort18_write_error(iu, temp_filename, &
                  'writing equilibrium row', ios)
            end if
            write(iu, 850, iostat=ios) sigc, tauc, 0.0_real64, 0.0_real64
            if (ios /= 0) then
               call fort18_write_error(iu, temp_filename, &
                  'writing auxiliary row', ios)
            end if
         end do
      end do

      write(iu, 850, iostat=ios) (vmec%iotas(js), vmec%mass(js), &
         vmec%pres(js)*mu0, -vmec%phips(js), vp_out(js), &
         js=1, vmec%ns)
      if (ios /= 0) then
         call fort18_write_error(iu, temp_filename, 'writing profiles', ios)
      end if

      close(iu, iostat=ios)
      if (ios /= 0) then
         call delete_file(temp_filename)
         call file_error('closing', temp_filename, ios)
      end if

      call verify_fort18(temp_filename, vmec, rmnc_nyq, zmns_nyq, &
                         gmnc_out, vp_out, mpol_header, ntor_header, mu0)
      call replace_file(temp_filename, filename)
      write(*, '(a)') 'fort.18 atomic installation: PASS'
      deallocate(rmnc_nyq, zmns_nyq, gmnc_out, vp_out, ordinary_hits)

840   format(1x,1pe22.12,1x,1p3e12.5,8i4,i1)
850   format(1x,1p5e22.14)
   end subroutine write_fort18

   subroutine validate_volume_contract(vmec, vp_out)
      type(vmec_data), intent(in) :: vmec
      real(real64), intent(in) :: vp_out(:)
      real(real64), parameter :: relative_tolerance = 1.0e-5_real64
      real(real64), parameter :: pi = acos(-1.0_real64)
      real(real64) :: volume_from_vp, relative_error

      volume_from_vp = 4.0_real64*pi*pi*sum(vp_out) / &
                       real(vmec%ns-1, real64)
      relative_error = abs(volume_from_vp-vmec%volume_p) / &
                       max(abs(vmec%volume_p), tiny(1.0_real64))

      write(*, '(a,es16.8)') '  VMEC volume_p         = ', vmec%volume_p
      write(*, '(a,es16.8)') '  fort.18 VP volume     = ', volume_from_vp
      write(*, '(a,es12.4)') '  volume relative error = ', relative_error

      if (relative_error > relative_tolerance) then
         call fort18_source_error( &
            'VP does not reproduce VMEC volume_p on the TERPSICHORE half mesh.')
      end if
      write(*, '(a)') '  volume contract       = PASS'
   end subroutine validate_volume_contract

   subroutine validate_fort18_source(vmec)
      type(vmec_data), intent(in) :: vmec
      integer :: i, zero_mode
      real(real64), parameter :: mode_tolerance = 1.0e-10_real64
      real(real64), parameter :: mesh_tolerance = 1.0e-11_real64
      real(real64) :: gmnc_scale, vp_scale, zero_mode_error

      if (vmec%ns < 3) then
         call fort18_source_error('NS must be at least 3 for the half-mesh contract.')
      end if

      if (.not. ieee_is_finite(vmec%wb) .or. &
          .not. ieee_is_finite(vmec%gamma) .or. &
          .not. ieee_is_finite(vmec%volume_p) .or. &
          .not. all(ieee_is_finite(vmec%xm)) .or. &
          .not. all(ieee_is_finite(vmec%xn)) .or. &
          .not. all(ieee_is_finite(vmec%xm_nyq)) .or. &
          .not. all(ieee_is_finite(vmec%xn_nyq)) .or. &
          .not. all(ieee_is_finite(vmec%rmnc)) .or. &
          .not. all(ieee_is_finite(vmec%zmns)) .or. &
          .not. all(ieee_is_finite(vmec%gmnc)) .or. &
          .not. all(ieee_is_finite(vmec%iotaf)) .or. &
          .not. all(ieee_is_finite(vmec%iotas)) .or. &
          .not. all(ieee_is_finite(vmec%mass)) .or. &
          .not. all(ieee_is_finite(vmec%pres)) .or. &
          .not. all(ieee_is_finite(vmec%phips)) .or. &
          .not. all(ieee_is_finite(vmec%vp))) then
         call fort18_source_error('a required VMEC value is NaN or infinite.')
      end if

      if (vmec%volume_p <= 0.0_real64) then
         call fort18_source_error('VMEC volume_p must be positive.')
      end if

      if (any(abs(vmec%xm-real(nint(vmec%xm), real64)) > mode_tolerance) .or. &
          any(abs(vmec%xn-real(nint(vmec%xn), real64)) > mode_tolerance) .or. &
          any(abs(vmec%xm_nyq-real(nint(vmec%xm_nyq), real64)) > mode_tolerance) .or. &
          any(abs(vmec%xn_nyq-real(nint(vmec%xn_nyq), real64)) > mode_tolerance)) then
         call fort18_source_error('VMEC mode numbers are not integral.')
      end if

      if (any(nint(vmec%xm) < 0) .or. any(nint(vmec%xm_nyq) < 0)) then
         call fort18_source_error('negative poloidal mode number found.')
      end if
      if (any(mod(nint(vmec%xn), vmec%nfp) /= 0) .or. &
          any(mod(nint(vmec%xn_nyq), vmec%nfp) /= 0)) then
         call fort18_source_error('a toroidal mode is not an integer multiple of NFP.')
      end if

      do i = 1, vmec%mnmax-1
         if (any(nint(vmec%xm(i+1:)) == nint(vmec%xm(i)) .and. &
                 nint(vmec%xn(i+1:)) == nint(vmec%xn(i)))) then
            call fort18_source_error('duplicate mode pair in xm/xn.')
         end if
      end do
      do i = 1, vmec%mnmax_nyq-1
         if (any(nint(vmec%xm_nyq(i+1:)) == nint(vmec%xm_nyq(i)) .and. &
                 nint(vmec%xn_nyq(i+1:)) == nint(vmec%xn_nyq(i)))) then
            call fort18_source_error('duplicate mode pair in xm_nyq/xn_nyq.')
         end if
      end do

      if (count(nint(vmec%xm) == 0 .and. nint(vmec%xn) == 0) /= 1 .or. &
          count(nint(vmec%xm_nyq) == 0 .and. nint(vmec%xn_nyq) == 0) /= 1) then
         call fort18_source_error('the (m,n)=(0,0) mode must occur exactly once.')
      end if

      zero_mode = 0
      do i = 1, vmec%mnmax_nyq
         if (nint(vmec%xm_nyq(i)) == 0 .and. &
             nint(vmec%xn_nyq(i)) == 0) zero_mode = i
      end do
      vp_scale = max(maxval(abs(vmec%vp)), 1.0_real64)
      gmnc_scale = max(maxval(abs(vmec%gmnc)), 1.0_real64)
      if (abs(vmec%iotas(1)) > &
             mesh_tolerance*max(maxval(abs(vmec%iotas)), 1.0_real64) .or. &
          abs(vmec%mass(1)) > &
             mesh_tolerance*max(maxval(abs(vmec%mass)), 1.0_real64) .or. &
          abs(vmec%pres(1)) > &
             mesh_tolerance*max(maxval(abs(vmec%pres)), 1.0_real64) .or. &
          abs(vmec%phips(1)) > &
             mesh_tolerance*max(maxval(abs(vmec%phips)), 1.0_real64) .or. &
          abs(vmec%vp(1)) > mesh_tolerance*vp_scale .or. &
          maxval(abs(vmec%gmnc(:,1))) > mesh_tolerance*gmnc_scale) then
         call fort18_source_error( &
            'a GMNC/profile axis entry is not a VMEC half-mesh placeholder.')
      end if
      zero_mode_error = maxval(abs(abs(vmec%gmnc(zero_mode,:))-abs(vmec%vp)))
      if (zero_mode_error > mesh_tolerance*max(vp_scale, gmnc_scale)) then
         call fort18_source_error( &
            'the magnitude of GMNC(0,0) is inconsistent with VP.')
      end if

      if (vmec%ns > 997) then
         call fort18_source_error('NS exceeds the current TERPSICHORE EQINVM limit of 997.')
      end if
      if (maxval(nint(vmec%xm_nyq)) > 36) then
         call fort18_source_error('Nyquist m exceeds the current EQINVM limit of 36.')
      end if
      if (maxval(abs(nint(vmec%xn_nyq))) > 30*vmec%nfp) then
         call fort18_source_error('Nyquist |n|/NFP exceeds the current EQINVM limit of 30.')
      end if
      if (maxval(nint(vmec%xn_nyq)) /= maxval(abs(nint(vmec%xn_nyq)))) then
         call fort18_source_error('positive Nyquist n range does not cover |n|max.')
      end if
   end subroutine validate_fort18_source

   subroutine verify_fort18(filename, vmec, rmnc_nyq, zmns_nyq, &
                            gmnc_out, vp_out, mpol_header, ntor_header, mu0)
      character(len=*), intent(in) :: filename
      type(vmec_data), intent(in) :: vmec
      real(real64), intent(in) :: rmnc_nyq(:,:), zmns_nyq(:,:)
      real(real64), intent(in) :: gmnc_out(:,:), vp_out(:)
      integer, intent(in) :: mpol_header, ntor_header
      real(real64), intent(in) :: mu0
      integer :: iu, ios, js, inyq
      integer :: mpnt_r, nrho_r, mpol_r, ntor_r, ntor0_r
      integer :: mn0_r, nit_r, ifsq_r, kpres_r
      integer :: expected_records
      real(real64) :: wb_r, gamma_r, enm1_r, alpha_r
      real(real64) :: xm_r, xn_r, r_r, z_r, g_r
      real(real64) :: sig_r, tau_r, pb_r, pp_r
      real(real64) :: iota_r, mass_r, pres_r, phip_r, vp_r
      real(real64) :: sig_expected, tau_expected
      real(real64) :: max_abs_error, max_relative_error
      character(len=1) :: extra

      max_abs_error = 0.0_real64
      max_relative_error = 0.0_real64
      open(newunit=iu, file=trim(filename), status='old', action='read', &
           form='formatted', iostat=ios)
      if (ios /= 0) then
         call delete_file(filename)
         call file_error('reopening for verification', filename, ios)
      end if

      read(iu, 840, iostat=ios) wb_r, gamma_r, enm1_r, alpha_r, &
         mpnt_r, nrho_r, mpol_r, ntor_r, ntor0_r, mn0_r, nit_r, &
         ifsq_r, kpres_r
      if (ios /= 0) call fort18_verify_error(iu, filename, 'cannot read header.')

      call compare_real(wb_r, vmec%wb, 6.0e-13_real64, 'wb', 0, 0, &
                        iu, filename, max_abs_error, max_relative_error)
      call compare_real(gamma_r, vmec%gamma, 6.0e-6_real64, 'gamma', 0, 0, &
                        iu, filename, max_abs_error, max_relative_error)
      call compare_real(enm1_r, 1.0_real64/real(vmec%nfp, real64), &
                        6.0e-6_real64, '1/NFP', 0, 0, iu, filename, &
                        max_abs_error, max_relative_error)
      call compare_real(alpha_r, 0.0_real64, 0.0_real64, 'alpha', 0, 0, &
                        iu, filename, max_abs_error, max_relative_error)

      if (mpnt_r /= vmec%mnmax_nyq .or. nrho_r /= vmec%ns .or. &
          mpol_r /= mpol_header .or. ntor_r /= ntor_header .or. &
          ntor0_r /= vmec%mnmax .or. mn0_r /= 1 .or. &
          nit_r /= vmec%itfsq .or. &
          ifsq_r /= vmec%niter .or. kpres_r /= 0) then
         call fort18_verify_error(iu, filename, 'header integer mismatch.')
      end if

      do js = 1, vmec%ns
         do inyq = 1, vmec%mnmax_nyq
            read(iu, 850, iostat=ios) xm_r, xn_r, r_r, z_r, g_r
            if (ios /= 0) then
               call fort18_verify_error(iu, filename, &
                  'cannot read an equilibrium row.')
            end if
            read(iu, 851, iostat=ios) sig_r, tau_r, pb_r, pp_r
            if (ios /= 0) then
               call fort18_verify_error(iu, filename, &
                  'cannot read an auxiliary row.')
            end if

            sig_expected = 0.0_real64
            tau_expected = 0.0_real64
            if (nint(vmec%xm_nyq(inyq)) == 0 .and. &
                nint(vmec%xn_nyq(inyq)) == 0) then
               sig_expected = 1.0_real64
               tau_expected = 1.0_real64
            end if

            call compare_real(xm_r, vmec%xm_nyq(inyq), 1.0e-14_real64, &
               'xm_nyq', inyq, js, iu, filename, max_abs_error, max_relative_error)
            call compare_real(xn_r, vmec%xn_nyq(inyq), 1.0e-14_real64, &
               'xn_nyq', inyq, js, iu, filename, max_abs_error, max_relative_error)
            call compare_real(r_r, rmnc_nyq(inyq,js), 1.0e-14_real64, &
               'rmnc', inyq, js, iu, filename, max_abs_error, max_relative_error)
            call compare_real(z_r, zmns_nyq(inyq,js), 1.0e-14_real64, &
               'zmns', inyq, js, iu, filename, max_abs_error, max_relative_error)
            call compare_real(g_r, gmnc_out(inyq,js), 1.0e-14_real64, &
               'gmnc', inyq, js, iu, filename, &
               max_abs_error, max_relative_error)
            call compare_real(sig_r, sig_expected, 0.0_real64, 'sigc', &
               inyq, js, iu, filename, max_abs_error, max_relative_error)
            call compare_real(tau_r, tau_expected, 0.0_real64, 'tauc', &
               inyq, js, iu, filename, max_abs_error, max_relative_error)
            call compare_real(pb_r, 0.0_real64, 0.0_real64, 'pbpc', &
               inyq, js, iu, filename, max_abs_error, max_relative_error)
            call compare_real(pp_r, 0.0_real64, 0.0_real64, 'pppc', &
               inyq, js, iu, filename, max_abs_error, max_relative_error)
         end do
      end do

      do js = 1, vmec%ns
         read(iu, 850, iostat=ios) iota_r, mass_r, pres_r, phip_r, vp_r
         if (ios /= 0) call fort18_verify_error(iu, filename, 'cannot read profiles.')
         call compare_real(iota_r, vmec%iotas(js), 1.0e-14_real64, &
            'iotas', 0, js, iu, filename, max_abs_error, max_relative_error)
         call compare_real(mass_r, vmec%mass(js), 1.0e-14_real64, &
            'mass', 0, js, iu, filename, max_abs_error, max_relative_error)
         call compare_real(pres_r, vmec%pres(js)*mu0, 1.0e-14_real64, &
            'pres*mu0', 0, js, iu, filename, max_abs_error, max_relative_error)
         call compare_real(phip_r, -vmec%phips(js), 1.0e-14_real64, &
            '-phips', 0, js, iu, filename, max_abs_error, max_relative_error)
         call compare_real(vp_r, vp_out(js), 1.0e-14_real64, &
            'vp', 0, js, iu, filename, max_abs_error, max_relative_error)
      end do

      read(iu, '(a)', iostat=ios) extra
      if (ios /= iostat_end) then
         call fort18_verify_error(iu, filename, &
            'unexpected data or I/O error after the final profile.')
      end if
      close(iu, iostat=ios)
      if (ios /= 0) then
         call delete_file(filename)
         call file_error('closing after verification', filename, ios)
      end if

      expected_records = 1 + 2*vmec%mnmax_nyq*vmec%ns + vmec%ns
      write(*, '(a)') 'fort.18 content verification: PASS'
      write(*, '(a,i0)') '  records parsed        = ', expected_records
      write(*, '(a,es12.4)') '  max absolute error    = ', max_abs_error
      write(*, '(a,es12.4)') '  max relative error    = ', max_relative_error

840   format(1x,1pe22.12,1x,1p3e12.5,8i4,i1)
850   format(1x,1p5e22.14)
851   format(1x,1p4e22.14)
   end subroutine verify_fort18

   subroutine compare_real(actual, expected, rtol, field, mode_index, &
                           surface_index, iu, filename, max_abs, max_rel)
      real(real64), intent(in) :: actual, expected, rtol
      character(len=*), intent(in) :: field, filename
      integer, intent(in) :: mode_index, surface_index, iu
      real(real64), intent(inout) :: max_abs, max_rel
      real(real64) :: difference, relative
      logical :: mismatch

      if (.not. ieee_is_finite(actual)) then
         write(*, '(a)') 'ERROR: non-finite value read back for '//trim(field)
         call fort18_verify_error(iu, filename, 'non-finite round-trip value.')
      end if

      difference = abs(actual-expected)
      max_abs = max(max_abs, difference)
      if (expected == 0.0_real64) then
         relative = 0.0_real64
         mismatch = (difference /= 0.0_real64)
      else
         relative = difference/abs(expected)
         max_rel = max(max_rel, relative)
         mismatch = (relative > rtol)
      end if

      if (mismatch) then
         write(*, '(a)') 'ERROR: fort.18 round-trip mismatch in '//trim(field)
         if (mode_index > 0) write(*, '(a,i0)') '       mode index    = ', mode_index
         if (surface_index > 0) write(*, '(a,i0)') '       surface index = ', surface_index
         write(*, '(a,es24.16)') '       expected      = ', expected
         write(*, '(a,es24.16)') '       read back     = ', actual
         write(*, '(a,es12.4)') '       relative error = ', relative
         call fort18_verify_error(iu, filename, 'numeric mismatch.')
      end if
   end subroutine compare_real

   subroutine fort18_source_error(message)
      character(len=*), intent(in) :: message
      write(*, '(a)') 'ERROR: unsafe fort.18 conversion: '//trim(message)
      error stop 5
   end subroutine fort18_source_error

   subroutine fort18_write_error(iu, filename, action, ios)
      integer, intent(in) :: iu, ios
      character(len=*), intent(in) :: filename, action
      integer :: close_status

      close(iu, status='delete', iostat=close_status)
      if (close_status /= 0) call delete_file(filename)
      call file_error(action, filename, ios)
   end subroutine fort18_write_error

   subroutine fort18_verify_error(iu, filename, message)
      integer, intent(in) :: iu
      character(len=*), intent(in) :: filename, message
      integer :: close_status

      close(iu, iostat=close_status)
      call delete_file(filename)
      write(*, '(a)') 'ERROR: fort.18 verification failed: '//trim(message)
      write(*, '(a)') '       The rejected fort.18 file was deleted.'
      error stop 5
   end subroutine fort18_verify_error

   subroutine delete_file(filename)
      character(len=*), intent(in) :: filename
      integer :: iu, ios
      logical :: exists

      inquire(file=trim(filename), exist=exists)
      if (.not. exists) return
      open(newunit=iu, file=trim(filename), status='old', iostat=ios)
      if (ios == 0) close(iu, status='delete', iostat=ios)
   end subroutine delete_file

   subroutine replace_file(source, target)
      character(len=*), intent(in) :: source, target
      character(kind=c_char), allocatable :: source_c(:), target_c(:)
      integer(c_int) :: status

      call make_c_string(source, source_c)
      call make_c_string(target, target_c)
      status = c_rename(source_c, target_c)
      if (status /= 0_c_int) then
         call delete_file(source)
         write(*, '(a)') 'ERROR: verified fort.18 could not replace '//trim(target)
         write(*, '(a)') '       The previous output, if any, was preserved.'
         error stop 5
      end if
   end subroutine replace_file

   subroutine make_c_string(text, c_text)
      character(len=*), intent(in) :: text
      character(kind=c_char), allocatable, intent(out) :: c_text(:)
      integer :: i, n

      n = len_trim(text)
      allocate(c_text(n+1))
      do i = 1, n
         c_text(i) = text(i:i)
      end do
      c_text(n+1) = c_null_char
   end subroutine make_c_string

   subroutine write_terpsichore_input(filename, vmec, cfg)
      character(len=*), intent(in) :: filename
      type(vmec_data), intent(in) :: vmec
      type(run_config), intent(in) :: cfg
      integer, parameter :: mm_table_max = 36
      integer, parameter :: stability_table_max = 55
      integer :: iu, ios, m, n, j, ntemp, m0
      integer :: mm, mms, msmax, nbase, nmin, nmax, nsmin, nsmax
      integer :: nj, nk, ivac, lssl, lssd, mmaxdf, nmaxdf
      integer :: mlmnb, mlmns
      integer, allocatable :: lfrz(:,:), lfrs(:,:)
      real(real64) :: q_on_axis, raxis, wct

      if (maxval(nint(vmec%xm)) > mm_table_max) then
         write(*, '(a,i0,a,i0)') 'ERROR: VMEC maximum m is ', &
            maxval(nint(vmec%xm)), ', but this TERPSICHORE input format supports ', &
            mm_table_max
         error stop 6
      end if

      ! EQINVM only transfers equilibrium coefficients whose (m,n) are
      ! covered by this table.  Include the actual Nyquist range directly
      ! instead of relying only on the usual 2x ordinary-mode relationship.
      mm = next_power_of_two(max(2*maxval(nint(vmec%xm)), &
                                 maxval(nint(vmec%xm_nyq))))
      mm = min(mm, mm_table_max)
      mms = cfg%mms
      msmax = cfg%msmax
      if (msmax < 0) msmax = mms
      nbase = next_power_of_two(max( &
         2*maxval(abs(nint(vmec%xn)))/vmec%nfp, &
         maxval(abs(nint(vmec%xn_nyq)))/vmec%nfp))

      nsmin = -cfg%mode_n - cfg%npertmax*vmec%nfp
      nsmax =  cfg%mode_n + cfg%npertmax*vmec%nfp
      nmin = min(nsmin, -nbase)
      nmax = max(nsmax,  nbase)

      if (mm < maxval(nint(vmec%xm_nyq)) .or. &
          nmin > minval(nint(vmec%xn_nyq))/vmec%nfp .or. &
          nmax < maxval(nint(vmec%xn_nyq))/vmec%nfp) then
         write(*, '(a)') 'ERROR: generated Boozer table does not cover all equilibrium modes.'
         error stop 6
      end if

      if (abs(nmin) > 99 .or. nmax > 999) then
         write(*, '(a)') 'ERROR: generated toroidal range exceeds TERPSICHORE I3 input format.'
         error stop 6
      end if

      nj = max(next_power_of_two(4*max(mm, 1)), 64)
      nk = max(next_power_of_two(4*max(abs(nmin), abs(nmax), 1)), 32)
      ivac = nint(real(vmec%ns, real64)/4.0_real64)

      allocate(lfrz(0:mm_table_max, nmin:nmax))
      allocate(lfrs(0:stability_table_max, nsmin:nsmax))
      lfrz = 0
      lfrs = 0

      do n = nmin, nmax
         if (n < 0) then
            lfrz(1:mm, n) = 1
         else
            lfrz(0:mm, n) = 1
         end if
      end do

      do j = -cfg%npertmax, cfg%npertmax
         ntemp = cfg%mode_n + j*vmec%nfp
         m0 = 1
         if (ntemp > 0) m0 = 0
         lfrs(m0:msmax, ntemp) = 1

         ntemp = -cfg%mode_n + j*vmec%nfp
         m0 = 1
         if (ntemp > 0) m0 = 0
         lfrs(m0:msmax, ntemp) = 1
      end do

      mlmnb = count(lfrz /= 0)
      mlmns = count(lfrs /= 0)
      if (mlmnb < vmec%mnmax_nyq) then
         write(*, '(a)') 'ERROR: Boozer table has fewer slots than the equilibrium mode count.'
         error stop 6
      end if
      lssl = compute_lssl(lfrz, mm, nmin, nmax)
      lssd = compute_lssd(lfrs, mms, nsmin, nsmax, vmec%nfp)
      ! The current reader always consumes 56 stability-table entries
      ! (m=0..55), even when MMS is smaller.
      mmaxdf = max(2*mm, 2*stability_table_max)
      nmaxdf = max(2*max(abs(nmin), abs(nmax)), &
                   2*max(abs(nsmin), abs(nsmax)))

      if (nj > 999 .or. nk > 999) then
         write(*, '(a)') 'ERROR: generated NJ or NK exceeds current TERPSICHORE bounds.'
         error stop 6
      end if

      q_on_axis = 1.0_real64
      if (abs(vmec%iotaf(1)) > tiny(1.0_real64)) then
         q_on_axis = 1.0_real64/vmec%iotaf(1)
      end if
      raxis = axis_r00(vmec)
      wct = axis_second_coefficient(vmec)

      open(newunit=iu, file=trim(filename), status='replace', &
         action='write', form='formatted', iostat=ios)
      if (ios /= 0) call file_error('opening', filename, ios)

      write(iu, '(15x,a)') trim(cfg%case_name)
      write(iu, '(a)') 'C'
      write(iu, '(a)') 'C        MM  NMIN  NMAX   MMS NSMIN NSMAX NPROCS INSOL'
      write(iu, '(5x,8i6)') mm, nmin, nmax, mms, nsmin, nsmax, 1, 0
      write(iu, '(a)') 'C'
      write(iu, '(a)') 'C        NJ    NK  IVAC  LSSL  LSSD MMAXDF NMAXDF'
      write(iu, '(5x,5i6,2i7)') nj, nk, ivac, lssl, lssd, mmaxdf, nmaxdf
      write(iu, '(a)') 'C'
      write(iu, '(a)') 'C     TABLE OF FOURIER COEFFICIENTS FOR BOOZER COORDINATES'
      write(iu, '(a)') 'C     EQUILIBRIUM SETTINGS ARE COMPUTED FROM VMEC'
      write(iu, '(a)') 'C'
      call write_mode_header(iu, mm_table_max)
      do n = nmin, nmax
         call write_mode_row(iu, lfrz(:, n), n)
      end do

      write(iu, '(a)') 'C'
      write(iu, '(a)') '      LLAMPR      LVMTPR      LMETPR      LFOUPR'
      write(iu, '(4i12)') 0, 0, 0, 0
      write(iu, '(a)') '      LLHSPR      LRHSPR      LEIGPR      LEFCPR'
      write(iu, '(4i12)') 9, 9, 1, 1
      write(iu, '(a)') '      LXYZPR      LIOTPL      LDW2PL      LEFCPL'
      write(iu, '(4i12)') 0, 1, 1, 1
      write(iu, '(a)') '      LCURRF      LMESHP      LMESHV      LITERS'
      write(iu, '(4i12)') 1, 1, 3, 1
      write(iu, '(a)') '      LXYZPL      LEFPLS      LEQVPL      LPRESS'
      write(iu, '(4i12)') 1, 1, 0, 2

      write(iu, '(a)') 'C'
      write(iu, '(a)') 'C    PVAC        PARFAC      QONAX        QN         DSVAC       QVAC    NOWALL'
      write(iu, '(1p6e12.4,5x,i2)') 1.0001_real64, 0.0_real64, &
         q_on_axis, 0.0_real64, 1.0_real64, 1.0001_real64, -2
      write(iu, '(a)') 'C'
      write(iu, '(a)') 'C    AWALL       EWALL       DWALL       GWALL       DRWAL       DZWAL   NPWALL'
      write(iu, '(1p6e12.4,5x,i2)') 2.0_real64, 1.0_real64, &
         0.5_real64, raxis, 0.0_real64, 0.0_real64, vmec%nfp
      write(iu, '(a)') 'C'
      write(iu, '(a)') 'C    RPLMIN       XPLO      DELTAJP       WCT      CURFAC'
      write(iu, '(1p5e12.4)') 1.0e-5_real64, 1.0e-6_real64, &
         4.0e-2_real64, wct, 1.0_real64

      write(iu, '(a)') 'C'
      write(iu, '(a,i6)') &
         'C                                                             MODELK = ', 1
      write(iu, '(a)') 'C'
      write(iu, '(a,i6)') &
         'C     NUMBER OF EQUILIBRIUM FIELD PERIODS PER STABILITY PERIOD: NSTA = ', &
         vmec%nfp
      write(iu, '(a)') 'C'
      write(iu, '(a)') 'C     TABLE OF FOURIER COEFFICIENTS FOR STABILITY DISPLACEMENTS'
      write(iu, '(a)') 'C'
      call write_mode_header(iu, stability_table_max)
      do n = nsmin, nsmax
         call write_mode_row(iu, lfrs(:, n), n)
      end do

      write(iu, '(a)') 'C'
      write(iu, '(a)') 'C   NEV NITMAX         AL0     EPSPAM IGREEN MPINIT'
      write(iu, '(2i7,1p2e12.3,2i7)') 1, 1500, &
         -5.0e-3_real64, 1.0e-4_real64, 0, 0
      write(iu, '(a)') 'C'

      close(iu, iostat=ios)
      if (ios /= 0) call file_error('closing', filename, ios)

      write(*, '(a,i0)') '  mode family n         = ', cfg%mode_n
      write(*, '(a,i0,a,i0,a)') '  displacement m       = 0..', msmax, &
         ' (table MMS = ', mms, ')'
      write(*, '(a,i0,a,i0)') '  Boozer modes          = ', mlmnb, &
         ', LSSL = ', lssl
      write(*, '(a,i0,a,i0)') '  stability modes       = ', mlmns, &
         ', LSSD = ', lssd
      write(*, '(a,i0,a,i0)') '  real-space grid       = ', nj, ' x ', nk
      write(*, '(a)') '  input status          = runnable template; physics review required'

      deallocate(lfrz, lfrs)
   end subroutine write_terpsichore_input

   integer function next_power_of_two(value) result(power)
      integer, intent(in) :: value
      power = 1
      do while (power < max(value, 1))
         if (power > huge(power)/2) then
            write(*, '(a)') 'ERROR: integer overflow computing a power of two.'
            error stop 6
         end if
         power = power*2
      end do
   end function next_power_of_two

   integer function compute_lssl(table, mm, nmin, nmax) result(lssl)
      integer, intent(in) :: mm, nmin, nmax
      integer, intent(in) :: table(0:, nmin:)
      integer :: m, n, i, j, nmodes, mdiff, ndiff
      integer, allocatable :: ml(:), nl(:)
      integer :: mmaxdf, nmaxdf
      logical, allocatable :: seen(:,:)

      nmodes = count(table(0:mm, nmin:nmax) /= 0) - 1
      allocate(ml(nmodes), nl(nmodes))
      i = 0
      do m = 0, mm
         do n = nmin, nmax
            if (table(m, n) /= 0 .and. (m /= 0 .or. n /= 0)) then
               i = i + 1
               ml(i) = m
               nl(i) = n
            end if
         end do
      end do

      mmaxdf = 2*mm
      nmaxdf = 2*max(abs(nmin), abs(nmax))
      allocate(seen(-mmaxdf:mmaxdf, -2*nmaxdf:2*nmaxdf))
      seen = .false.
      lssl = 0

      do i = 1, nmodes
         do j = 1, nmodes
            mdiff = ml(i)-ml(j)
            ndiff = nl(i)-nl(j)
            if (.not. seen(mdiff, ndiff)) then
               seen(mdiff, ndiff) = .true.
               lssl = lssl + 1
            end if
         end do
      end do
      do i = 1, nmodes
         do j = 1, nmodes
            mdiff = ml(i)+ml(j)
            ndiff = nl(i)+nl(j)
            if (.not. seen(mdiff, ndiff)) then
               seen(mdiff, ndiff) = .true.
               lssl = lssl + 1
            end if
         end do
      end do
      deallocate(ml, nl, seen)
   end function compute_lssl

   integer function compute_lssd(table, mm, nmin, nmax, nfp) result(lssd)
      integer, intent(in) :: mm, nmin, nmax, nfp
      integer, intent(in) :: table(0:, nmin:)
      integer :: m, n, i, j, nmodes, mdiff, ndiff
      integer, allocatable :: ml(:), nl(:)
      integer :: mmaxdf, nmaxdf
      logical, allocatable :: seen(:,:)

      nmodes = count(table(0:mm, nmin:nmax) /= 0)
      allocate(ml(nmodes), nl(nmodes))
      i = 0
      do n = nmin, nmax
         do m = 0, mm
            if (table(m, n) /= 0) then
               i = i + 1
               ml(i) = m
               nl(i) = n
            end if
         end do
      end do

      mmaxdf = 2*mm
      nmaxdf = 2*max(abs(nmin), abs(nmax))
      allocate(seen(-mmaxdf:mmaxdf, -2*nmaxdf:2*nmaxdf))
      seen = .false.
      lssd = 0

      do i = 1, nmodes
         do j = 1, nmodes
            mdiff = ml(i)-ml(j)
            ndiff = nl(i)-nl(j)
            if (mod(ndiff, nfp) == 0 .and. .not. seen(mdiff, ndiff)) then
               seen(mdiff, ndiff) = .true.
               lssd = lssd + 1
            end if
         end do
      end do
      do i = 1, nmodes
         do j = 1, nmodes
            mdiff = ml(i)+ml(j)
            ndiff = nl(i)+nl(j)
            if (mod(ndiff, nfp) == 0 .and. .not. seen(mdiff, ndiff)) then
               seen(mdiff, ndiff) = .true.
               lssd = lssd + 1
            end if
         end do
      end do
      deallocate(ml, nl, seen)
   end function compute_lssd

   subroutine write_mode_header(iu, mmax)
      integer, intent(in) :: iu, mmax
      integer :: m
      write(iu, '(a)', advance='no') 'C M='
      do m = 0, mmax
         write(iu, '(1x,i1)', advance='no') mod(m, 10)
      end do
      write(iu, '(a)') '  N'
   end subroutine write_mode_header

   subroutine write_mode_row(iu, row, n)
      integer, intent(in) :: iu, row(0:), n
      integer :: m
      write(iu, '(4x)', advance='no')
      do m = 0, ubound(row, 1)
         write(iu, '(i2)', advance='no') row(m)
      end do
      write(iu, '(1x,i0)') n
   end subroutine write_mode_row

   real(real64) function axis_r00(vmec) result(r00)
      type(vmec_data), intent(in) :: vmec
      integer :: imn
      r00 = 0.0_real64
      do imn = 1, vmec%mnmax
         if (nint(vmec%xm(imn)) == 0 .and. nint(vmec%xn(imn)) == 0) then
            r00 = vmec%rmnc(imn, 1)
            return
         end if
      end do
   end function axis_r00

   real(real64) function axis_second_coefficient(vmec) result(value)
      type(vmec_data), intent(in) :: vmec
      value = 0.0_real64
      if (vmec%mnmax >= 2) value = vmec%rmnc(2,1)
   end function axis_second_coefficient

   subroutine file_error(action, filename, ios)
      character(len=*), intent(in) :: action, filename
      integer, intent(in) :: ios
      write(*, '(a)') 'ERROR: failure while '//trim(action)//' '//trim(filename)
      write(*, '(a,i0)') '       iostat = ', ios
      error stop 7
   end subroutine file_error
end module terpsichore_writer_mod

program wout2terps
   use wout2terps_types, only: vmec_data, run_config
   use command_line_mod, only: parse_command_line
   use vmec_netcdf_mod, only: read_vmec_wout
   use terpsichore_writer_mod, only: write_fort18, write_terpsichore_input
   implicit none

   type(run_config) :: cfg
   type(vmec_data) :: vmec

   call parse_command_line(cfg)
   if (trim(cfg%fort18_file) == trim(cfg%input_file) .or. &
       trim(cfg%fort18_file) == trim(cfg%wout_file) .or. &
       trim(cfg%input_file) == trim(cfg%wout_file)) then
      write(*, '(a)') 'ERROR: input and output filenames must all be different.'
      error stop 2
   end if
   call read_vmec_wout(cfg%wout_file, vmec)

   write(*, '(a)') 'VMEC equilibrium:'
   write(*, '(a,i0)') '  field periods         = ', vmec%nfp
   write(*, '(a,i0)') '  radial surfaces       = ', vmec%ns
   write(*, '(a,i0)') '  ordinary modes        = ', vmec%mnmax
   write(*, '(a,i0)') '  Nyquist modes         = ', vmec%mnmax_nyq

   call write_fort18(cfg%fort18_file, vmec)
   call write_terpsichore_input(cfg%input_file, vmec, cfg)

   write(*, '(a)') 'Created:'
   write(*, '(a)') '  '//trim(cfg%fort18_file)
   write(*, '(a)') '  '//trim(cfg%input_file)
   write(*, '(a)') 'Run TERPSICHORE with:'
   write(*, '(a)') '  ./tpr_ap.x < '//trim(cfg%input_file)
end program wout2terps
