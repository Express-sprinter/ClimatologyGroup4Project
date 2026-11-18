program step3_nino34
! ==== Description
!! STEP 3: a first, simple ENSO calculation - the Nino-3.4 SST index.
!!  1. average SST over 5S-5N, 170W-120W for every month (area-weighted)
!!  2. monthly climatology over clim_y1..clim_y2 (the "normal" for each calendar month)
!!  3. anomaly = value - climatology of that calendar month
!!  4. 3-month running mean (as in NOAA's Oceanic Nino Index)
!! Output: output/nino34.csv. This index is also used to check the MEI in step 4.

  use iso_fortran_env, only: dp => real64
  use, intrinsic :: ieee_arithmetic, only: ieee_is_nan
  use config,          only: files, vnames, lonname, latname, start_year, &
                             n34_lon_min, n34_lon_max, n34_lat_min, n34_lat_max, clim_start_year, clim_end_year
  use nc_io,           only: nc_read_1d, nc_read_3d

  implicit none

  real(dp), allocatable :: lon(:), lat(:), sst(:,:,:), w(:,:), box(:), anom(:), run3(:)
  real(dp), allocatable :: clim(:)
  integer,  allocatable :: ilon(:)
  integer  :: j1, j2, nt, t, i, j, m, u, n, yr, mo
  real(dp) :: wsum
  real(dp), parameter :: deg2rad = acos(-1.0_dp) / 180.0_dp

  ! ---- 1. which longitudes and latitudes are inside the box? ----
  call nc_read_1d(files(1), lonname, lon)
  call nc_read_1d(files(1), latname, lat)
  ilon = pack([(i, i = 1, size(lon))], modulo(lon, 360.0_dp) >= n34_lon_min .and. &
                                      modulo(lon, 360.0_dp) <= n34_lon_max)
  ! latitudes: first and last index inside the box (lat may run N->S or S->N)
  j1 = minval(pack([(j, j = 1, size(lat))], lat >= n34_lat_min .and. lat <= n34_lat_max))
  j2 = maxval(pack([(j, j = 1, size(lat))], lat >= n34_lat_min .and. lat <= n34_lat_max))
  print '(a, i3, a, i3, a)', "Nino-3.4 box:", size(ilon), " longitudes x", j2 - j1 + 1, " latitudes"

  ! ---- read SST, only the latitude rows of the box ----
  call nc_read_3d(files(1), vnames(1), sst, j1, j2 - j1 + 1)   ! sst(lon, lat_box, time), in K
  nt = size(sst, 3)

  ! ---- area weights: grid cells shrink towards the poles, area ~ cos(latitude) ----
  allocate(w(size(ilon), j2 - j1 + 1))
  do j = 1, j2 - j1 + 1
     w(:, j) = cos(lat(j1 + j - 1) * deg2rad)
  end do

  ! ---- weighted box mean for every month (skip missing points) ----
  allocate(box(nt))
  do t = 1, nt
     wsum   = sum(w, mask=.not. ieee_is_nan(sst(ilon, :, t)))
     box(t) = sum(w * sst(ilon, :, t), mask=.not. ieee_is_nan(sst(ilon, :, t))) / wsum
  end do
  box = box - 273.15_dp                                   ! K -> degC

  ! ---- 2. climatology: mean of each calendar month over the reference years ----
  allocate(clim(12))
  do m = 1, 12
     clim(m) = 0.0_dp;  n = 0
     do t = m, nt, 12                                    ! t = m, m+12, m+24, ... (same month)
        yr = start_year + (t - 1) / 12
        if (yr >= clim_start_year .and. yr <= clim_end_year) then
           clim(m) = clim(m) + box(t);  n = n + 1
        end if
     end do
     clim(m) = clim(m) / n
  end do

  ! ---- 3. anomalies and 4. 3-month running mean ----
  allocate(anom(nt), run3(nt))
  do t = 1, nt
     anom(t) = box(t) - clim(mod(t - 1, 12) + 1)
  end do
  run3 = 0.0_dp
  run3(2:nt-1) = (anom(1:nt-2) + anom(2:nt-1) + anom(3:nt)) / 3.0_dp   ! first/last left 0

  ! ---- write the result ----
  open(newunit=u, file="output/nino34.csv", status="replace", action="write")
  write(u, '(a)') "year,month,sst_degC,anomaly,anomaly_3month"
  do t = 1, nt
     yr = start_year + (t - 1) / 12;  mo = mod(t - 1, 12) + 1
     write(u, '(i4, ",", i2, ",", f7.3, ",", f7.3, ",", f7.3)') yr, mo, box(t), anom(t), run3(t)
  end do
  close(u)

  ! ---- quick look on screen ----
  print '(a, 12f6.2)', "climatology (degC), Jan..Dec:", clim
  print '(a)', "five warmest months (El Nino peaks):"
  call show_extremes(anom, 5, .true.)
  print '(a)', "five coldest months (La Nina):"
  call show_extremes(anom, 5, .false.)
  print '(a)', "written: output/nino34.csv"

contains

  subroutine show_extremes(a, nshow, warm)
     !! Print the nshow largest (warm=.true.) or smallest values with their dates.
     real(dp), intent(in) :: a(:)
     integer,  intent(in) :: nshow
     logical,  intent(in) :: warm
     logical :: used(size(a))
     integer :: k, t
     used = .false.
     do k = 1, nshow
        if (warm) then
           t = maxloc(a, dim=1, mask=.not. used)
        else
           t = minloc(a, dim=1, mask=.not. used)
        end if
        used(t) = .true.
        print '(4x, i4, "-", i2.2, f8.2, a)', start_year + (t - 1) / 12, mod(t - 1, 12) + 1, &
              a(t), " degC"
     end do
  end subroutine show_extremes

end program step3_nino34