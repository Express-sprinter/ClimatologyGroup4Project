program trial_readdata
  
    ! Calling the netcdf library and the iso_fortran_env module
    use netcdf
    use iso_fortran_env, only: dp => real64
    implicit none

    integer :: ncid, varid, dimid, n, rv
    real(dp), allocatable :: lat(:)

    ! Open the netcdf file in read-only mode
    rv = nf90_open("data/msl_monthly.nc", nf90_nowrite, ncid)
    
    ! Check if the file was read successfully or not
    if (rv /= nf90_noerr) then
        print *, "Error opening file"
        stop 1
    end if

    ! Check the dimensions of data/column in the netcdf file
    rv = nf90_inq_dimid(ncid, "latitude", dimid)
    rv = nf90_inquire_dimension(ncid, dimid, len=n)
    print *, "Number of latitude points: ", n
    
    ! Allocate dimension for the latitude array based on the checked dimension above
    allocate(lat(n))

    ! Read the latitude values from the netcdf file
    rv = nf90_inq_varid(ncid, "latitude", varid) ! Get the variable ID for the latitude variable
    rv = nf90_get_var(ncid, varid, lat) ! Read the latitude values into the lat array
    rv = nf90_close(ncid) ! Close the netcdf file after reading the data

    ! Print the latitude values to check if they were read correctly
    print *, "nlat =", n, " first/last latitude values =", lat(1), lat(n)
    
end program trial_readdata