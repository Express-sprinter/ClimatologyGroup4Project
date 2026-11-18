module nc_io

    use netcdf
    use iso_fortran_env, only: dp => real64
    use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_quiet_nan
    
    implicit none
    private

    public :: nc_check, nc_read_1d, nc_read_3d

contains
    subroutine nc_check(status, where)
        !! Stop with an error message if the netcdf status is not nf90_noerr or failed
        integer, intent(in) :: status !! return value of an nf90_* function
        character(len=*), intent(in) :: where !! name of the function that called nc_check

        if (status /= nf90_noerr) then
            print '(a)', "NetCDF error while trying to " // trim(where) // ": " // &
                  trim(nf90_strerror(status))
            error stop
        end if
    end subroutine nc_check

    subroutine nc_read_1d(filename, varname, x)
        !! Read a 1D variable from a netcdf file like latitude or longitude
        character(len=*), intent(in) :: filename, varname
        real(dp), allocatable, intent(out) :: x(:)
        integer :: ncid, varid, ndims, dimids(1), n

        ! Open the netcdf file and get the variable ID for the specified variable
        call nc_check(nf90_open(filename, nf90_nowrite, ncid), "open " // filename)
        call nc_check(nf90_inq_varid(ncid, varname, varid), "get varid for " // varname)
        
        ! Check that the variable is 1D and get its dimension size
        call nc_check(nf90_inquire_variable(ncid, varid, ndims=ndims), "inquire variable " // varname)
        if (ndims /= 1) then
            print *, "Error: variable ", trim(varname), " is not 1D"
            error stop
        end if

        ! Get the dimension ID and size for the variable
        call nc_check(nf90_inquire_variable(ncid, varid, dimids=dimids), "inquire variable " // varname)
        call nc_check(nf90_inquire_dimension(ncid, dimids(1), len=n), "inquire dimension for " // varname)
        
        ! Allocate the output array and read the variable data into it
        allocate(x(n))

        ! Read the variable data from the netcdf file into the output array
        call nc_check(nf90_get_var(ncid, varid, x), "read variable " // varname)
        call nc_check(nf90_close(ncid), "close " // filename)
    end subroutine nc_read_1d

    subroutine nc_read_3d(filename, varname, x, j1, nj)
        !! Read a 3D variable from a netcdf file like SST (time, lat, lon) etc
        !! Due to the varying way of storing data between NetCDF files with fortran ordering, 
        !! we need to be careful about the array indexing.
        !! So read the data in a way that is compatible with the Fortran array ordering.
        !! Also, to reduce the memory usage (optional), the code will real only latitudes j1 .. j1+nj-1 (all longitudes, all times)
        character(len=*), intent(in) :: filename, varname
        real(dp), allocatable, intent(out) :: x(:,:,:)
        integer, intent(in), optional :: j1, nj
        integer :: ncid, varid, ndims, dimids(3), n(3), i, st
        integer :: start(3), count(3)
        real(dp) :: scale, offset, fillv, miss_value, nan
        logical :: has_fill, has_miss
        character(len=nf90_max_name) :: attname

        ! Open the netcdf file and get the variable ID for the specified variable
        call nc_check(nf90_open(filename, nf90_nowrite, ncid), "open " // filename)
        call nc_check(nf90_inq_varid(ncid, varname, varid), "get varid for " // varname)

        ! Check that the variable is 3D and get its dimension sizes
        call nc_check(nf90_inquire_variable(ncid, varid, ndims=ndims, dimids=dimids), "inquire variable " // varname)
        if (ndims /= 3) then
            print *, "Error: variable ", trim(varname), " is not 3D"
            error stop
        end if
        call nc_check(nf90_inquire_variable(ncid, varid, dimids=dimids), "inquire variable " // varname)

        ! Get the dimension sizes for the variable
        do i = 1, 3
            call nc_check(nf90_inquire_dimension(ncid, dimids(i), name=attname, len=n(i)), "inquire dimension for " // varname)
            print *, "Dimension ", i, " (", trim(attname), ") has size ", n(i)
        end do

        ! Windowing: If j1 and nj are provided, read only the specified latitudes
        start = 1
        count = n
        if (present(j1) .and. present(nj)) then
            start(2) = j1
            count(2) = nj
        end if

        ! Allocate the output array and read the variable data into it
        allocate(x(count(1), count(2), count(3)))

        ! Read the variable data from the netcdf file into the output array
        call nc_check(nf90_get_var(ncid, varid, x, start=start, count=count), "read variable " // varname)

        ! Packing attributes: Check for scale_factor and add_offset attributes to apply scaling if present
        !! Check for scale_factor and add_offset attributes to apply scaling if present
        st = nf90_get_att(ncid, varid, "scale_factor", scale)
        if (st /= nf90_noerr) scale = 1.0_dp

        st = nf90_get_att(ncid, varid, "add_offset", offset)
        if (st /= nf90_noerr) offset = 0.0_dp

        !! Check for _FillValue and missing_value attributes to handle missing data
        has_fill = (nf90_get_att(ncid, varid, "_FillValue", fillv) == nf90_noerr)
        has_miss = (nf90_get_att(ncid, varid, "missing_value", miss_value) == nf90_noerr)
        call nc_check(nf90_close(ncid), "close " // filename)

        ! Marking missing values in the output array with NaN
        nan = ieee_value(1.0_dp, ieee_quiet_nan)
        if (has_fill) where (x == fillv) x = nan
        if (has_miss) where (x == miss_value) x = nan

        ! Unpacking: Apply scaling and offset to the output array if necessary
        x = x * scale + offset

        print *, "Unpacked with scale_factor=", scale, " and add_offset=", offset
        
    end subroutine nc_read_3d

end module nc_io