program step2_check
! ==== Description
!! STEP 2: read the data and check that it makes physical sense.
!!  a) coordinates: longitude range, latitude order, grid spacing
!!  b) time axis: monthly, no gaps, first and last month
!!  c) each variable: unpacked values, missing values, realistic range
!!  d) two classic points: Darwin and Tahiti pressure (Southern Oscillation)

  use iso_fortran_env, only: dp => real64
  use, intrinsic :: ieee_arithmetic, only: ieee_is_nan
  use config,          only: nvar, files, vnames, lonname, latname, timename, &
                             start_year, start_month
  use nc_io,           only: nc_read_1d, nc_read_3d

  implicit none

  real(dp), allocatable :: lon(:), lat(:), time(:), x(:,:,:)
  logical,  allocatable :: ok(:,:,:)
  integer  :: nt, t, v, nbad, y, m, i_d, j_d, i_t, j_t
  real(dp) :: expected, vmin, vmax, vmean, darwin, tahiti

  ! ================= a) coordinates =================
  call nc_read_1d(files(1), lonname, lon)
  call nc_read_1d(files(1), latname, lat)
  print '(a)', "--- coordinates ---"
  print '(a, i4, a, f8.2, a, f8.2, a, f7.3)', "longitude: n =", size(lon), ", from", lon(1), &
        " to", lon(size(lon)), ", step ", lon(2) - lon(1)
  print '(a, i4, a, f8.2, a, f8.2, a, f7.3)', "latitude : n =", size(lat), ", from", lat(1), &
        " to", lat(size(lat)), ", step ", lat(2) - lat(1)
  if (lat(1) > lat(size(lat))) then
     print '(a)', "latitude runs north -> south (normal for ERA-Interim)"
  else
     print '(a)', "latitude runs south -> north"
  end if

  ! ================= b) time axis =================
  ! time is stored as "days since 1979-01-01". For month t we work out the
  ! expected day number of its first day and compare.
  call nc_read_1d(files(1), timename, time)
  nt = size(time)
  nbad = 0
  do t = 1, nt
     y = start_year + (start_month - 1 + t - 1) / 12          ! integer division
     m = mod(start_month - 1 + t - 1, 12) + 1
     expected = real(days_since_1979(y, m, 1), dp)
     if (abs(time(t) - expected) > 15.0_dp) nbad = nbad + 1   ! allow mid-month stamps
  end do
  print '(a)', "--- time ---"
  print '(a, i4, a, i4, "-", i2.2, a, i4, "-", i2.2)', "months:", nt, ", first: ", &
        start_year, start_month, ", last (if monthly): ", y, m
  print '(a, f9.1, a, f9.1)', "first/last time value (days since 1979-01-01):", time(1), " /", time(nt)
  if (nbad == 0) then
     print '(a)', "OK: one value per month, no gaps."
  else
     print '(a, i4, a)', "WARNING:", nbad, " time steps do not match a continuous monthly series."
  end if

  ! ================= c) each variable =================
  print '(a)', "--- variables (physical units after unpacking) ---"
  do v = 1, nvar
     call nc_read_3d(files(v), vnames(v), x)          ! whole field: (lon, lat, time)
     allocate(ok(size(x,1), size(x,2), size(x,3)))
     ok = .not. ieee_is_nan(x)                         ! .true. where a value exists
     vmin  = minval(x, mask=ok)
     vmax  = maxval(x, mask=ok)
     vmean = sum(x, mask=ok) / count(ok)
     print '(a6, a, es11.4, a, es11.4, a, es11.4)', trim(vnames(v)), ": min", vmin, &
           "  max", vmax, "  mean", vmean
     print '(6x, a, f6.2, a)', "missing values:", 100.0_dp * count(.not. ok) / size(x), " %"

     ! ---- d) station-like checks ----
     if (trim(vnames(v)) == "msl") then
        i_d = nearest_idx(lon, 131.0_dp);  j_d = nearest_idx(lat, -12.5_dp)   ! Darwin
        i_t = nearest_idx(lon, 210.5_dp);  j_t = nearest_idx(lat, -17.5_dp)   ! Tahiti (149.5W)
        darwin = sum(x(i_d, j_d, :)) / nt
        tahiti = sum(x(i_t, j_t, :)) / nt
        print '(6x, a, f8.2, a, f8.2, a)', "mean MSL Darwin:", darwin / 100.0_dp, &
              " hPa,  Tahiti:", tahiti / 100.0_dp, " hPa  (Pa / 100 = hPa)"
     end if
     if (trim(vnames(v)) == "sst") then
        i_d = nearest_idx(lon, 190.0_dp);  j_d = nearest_idx(lat, 0.0_dp)
        print '(6x, a, f7.2, a)', "mean SST at 0N, 170W:", &
              sum(x(i_d, j_d, :)) / nt - 273.15_dp, " degC  (K - 273.15)"
     end if
     deallocate(x, ok)
  end do

contains

  pure function nearest_idx(axis, value) result(i)
     !! Index of the grid value closest to "value".
     real(dp), intent(in) :: axis(:), value
     integer :: i
     i = minloc(abs(axis - value), dim=1)
  end function nearest_idx

  pure function days_since_1979(y, m, d) result(n)
     !! Days from 1979-01-01 to y-m-d (proleptic Gregorian calendar).
     integer, intent(in) :: y, m, d
     integer :: n
     n = civil_day(y, m, d) - civil_day(1979, 1, 1)
  end function days_since_1979

  pure function civil_day(y0, m, d) result(n)
     !! Day number of a date (algorithm of H. Hinnant, "days_from_civil").
     integer, intent(in) :: y0, m, d
     integer :: n, y, era, yoe, doy, doe
     y   = y0 - merge(1, 0, m <= 2)
     era = merge(y, y - 399, y >= 0) / 400
     yoe = y - era * 400
     doy = (153 * (m + merge(-3, 9, m > 2)) + 2) / 5 + d - 1
     doe = yoe * 365 + yoe / 4 - yoe / 100 + doy
     n   = era * 146097 + doe
  end function civil_day

end program step2_check