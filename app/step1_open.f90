program step1_open

    ! === Description ===
    ! This program demonstrates how to open a netCDF file and list what is inside
    ! like how ncdump -h

    !! The program uses the netCDF Fortran library to open a netCDF file,
    !! inquire about its contents, and print information about the 
    !! dimensions and variables present in the file.

    ! Call the netcdf library and the iso_fortran_env module for double precision
    use netcdf
    use iso_fortran_env, only: dp => real64
    use config, only: nvar, files, vnames ! Configuration parameters for the netcdf file and variable names
    use nc_io, only: nc_check ! Check for netcdf errors and read 1D and 3D variables from a netcdf file

    implicit none

    integer :: ncid ! NetCDF file ID
    integer :: ndims, nvars, ngatts ! Number of dimensions, variables, and global attributes in the netCDF file
    integer :: i, j, k, f, dimlen, xtype, vndims, natts, attlen, varid
    integer :: dimids(nf90_max_var_dims) ! Array to hold dimension IDs for a variable
    character(len=nf90_max_name) :: name, attname ! Variable and attribute names
    character(len=256) :: atttext, dimlist ! Attribute text and dimension list for a variable
    real(dp) :: attval ! Attribute value for numeric attributes
    integer :: dimlens(3, nvar) ! lon, lat, time dimensions for each variable; to compare

    ! Open the netCDF file in read-only mode and list its dimensions and variables
    dimlens = 0
    do f = 1, nvar
        print '(a)', repeat("=", 70)
        print '(a)', "FILE: " // trim(files(f))

        ! ---- 1. open the file (read-only) ----
        call nc_check(nf90_open(trim(files(f)), nf90_nowrite, ncid), "open " // trim(files(f)))

        ! ---- 2. ask how many dimensions and variables it has ----
        call nc_check(nf90_inquire(ncid, nDimensions=ndims, nVariables=nvars, &
                                    nAttributes=ngatts), "inquire file")

        ! ---- 3. list the dimensions (ids are simply 1, 2, ..., ndims) ----
        print '(a)', "dimensions:"
        do i = 1, ndims
            call nc_check(nf90_inquire_dimension(ncid, i, name=name, len=dimlen), "dimension")
            print '(4x, a, " = ", i0)', trim(name), dimlen
        end do

        ! ---- 4. list the variables, their type, shape and attributes ----
        print '(a)', "variables:"
        do varid = 1, nvars
            call nc_check(nf90_inquire_variable(ncid, varid, name=name, xtype=xtype, &
                        ndims=vndims, dimids=dimids, nAtts=natts), "variable")
            ! build "(time, latitude, longitude)" in ncdump order = reversed Fortran order
            dimlist = ""
            do k = vndims, 1, -1
                call nc_check(nf90_inquire_dimension(ncid, dimids(k), name=attname), "dim name")
                if (k == vndims) then
                    dimlist = trim(attname)
                else
                    dimlist = trim(dimlist) // ", " // trim(attname)
                end if
            end do
            print '(4x, a, 1x, a, "(", a, ")")', type_name(xtype), trim(name), trim(dimlist)

            do j = 1, natts
                call nc_check(nf90_inq_attname(ncid, varid, j, attname), "attribute name")
                call nc_check(nf90_inquire_attribute(ncid, varid, attname, xtype=xtype, &
                                len=attlen), "attribute")
                if (xtype == nf90_char) then
                    atttext = ""
                    call nc_check(nf90_get_att(ncid, varid, attname, atttext), "get text att")
                    print '(8x, a, " = """, a, """")', trim(attname), trim(atttext)
                else if (attlen == 1) then
                    call nc_check(nf90_get_att(ncid, varid, attname, attval), "get number att")
                    print '(8x, a, " = ", g0)', trim(attname), attval
                end if
            end do

            ! remember the shape of the main data variable for the comparison below
            if (trim(name) == trim(vnames(f))) then
                do k = 1, min(vndims, 3)
                    call nc_check(nf90_inquire_dimension(ncid, dimids(k), len=dimlens(k, f)), "len")
                end do
            end if
        end do

        ! ---- 5. close the file ----
        call nc_check(nf90_close(ncid), "close")
    end do

  ! ---- 6. all four data variables must have the same (lon, lat, time) shape ----
  print '(a)', repeat("=", 70)
  do f = 1, nvar
     print '(a8, " shape (lon, lat, time) = ", 3i6)', trim(vnames(f)), dimlens(:, f)
  end do
  if (all(dimlens == spread(dimlens(:, 1), 2, nvar))) then
     print '(a)', "OK: all files have the same grid and number of months."
  else
     print '(a)', "WARNING: the files differ in shape - fix this before step 2."
  end if


contains

  function type_name(t) result(s)
     !! Turn a NetCDF type code into the word ncdump prints.
     integer, intent(in) :: t
     character(len=6) :: s
     select case (t)
     case (nf90_short);  s = "short"
     case (nf90_int);    s = "int"
     case (nf90_float);  s = "float"
     case (nf90_double); s = "double"
     case (nf90_char);   s = "char"
     case default;       s = "other"
     end select
  end function type_name

end program step1_open