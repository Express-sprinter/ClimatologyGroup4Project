program step4_mei
! ==== Description
!! STEP 4: EOF analysis with fsml_eof and the Multivariate ENSO Index (MEI).
!! For each of the 12 two-month seasons (DJ, JF, ..., ND):
!!   X(nd, nv) = [ SST | MSL | U10 | V10 ] season means, one row per year
!!   fsml_eof(opt=1, wt=cos(lat)) -> standardised, area-weighted EOF analysis
!!   PC 1 (sign-fixed, scaled to unit variance) = MEI for that season
!! Check: the MEI is correlated with the Nino-3.4 SST anomaly of the same season.
!! Outputs: output/mei_index.csv, output/eof1_correlation.csv

  use iso_fortran_env, only: dp => real64
  use, intrinsic :: ieee_arithmetic, only: ieee_is_nan
  use fsml,     only: fsml_eof
  use config,   only: nvar, files, vnames, lonname, latname, start_year, &
                      lon_min, lon_max, lat_min, lat_max, n34_lon_min, n34_lon_max, n34_lat_min, n34_lat_max, stride
  use nc_io,    only: nc_read_1d, nc_read_3d
  use mei_prep, only: select_points, season_mean, season_years, nino34_sign, season_label

  implicit none

  real(dp), allocatable :: lon(:), lat(:), fld(:,:,:,:), tmp3(:,:,:), smean(:,:)
  real(dp), allocatable :: x(:,:), wt(:), pc(:,:), eof(:,:), ew(:), r2(:), mei(:), n34(:)
  real(dp), allocatable :: plon(:), plat(:)
  integer,  allocatable :: ilon(:), jlat(:), iy(:), pi(:), pj(:)
  logical,  allocatable :: ocean(:,:), in34(:)
  integer  :: j1, j2, nlatw, ntime, v, i, j, p, s, k, nd, npts, nv, u1, u2
  real(dp) :: sgn, sd, mem_gb
  real(dp), parameter :: deg2rad = acos(-1.0_dp) / 180.0_dp

  ! ================= 1. coordinates: keep only the 30S-30N rows =================
  call nc_read_1d(files(1), lonname, lon)
  call nc_read_1d(files(1), latname, lat)
  j1 = minval(pack([(j, j = 1, size(lat))], lat >= lat_min .and. lat <= lat_max))
  j2 = maxval(pack([(j, j = 1, size(lat))], lat >= lat_min .and. lat <= lat_max))
  lat   = lat(j1:j2)                      ! from now on lat holds only the band
  nlatw = j2 - j1 + 1

  ! ================= 2. read the four variables =================
  do v = 1, nvar
     print '(a)', "> reading " // trim(vnames(v))
     call nc_read_3d(files(v), vnames(v), tmp3, j1, nlatw)
     if (v == 1) then
        ntime = size(tmp3, 3)
        allocate(fld(size(tmp3,1), nlatw, ntime, nvar))   ! (lon, lat, time, variable)
     end if
     if (any(shape(tmp3) /= shape(fld(:,:,:,1)))) then
        print *, "All files must have the same grid and time axis."; error stop
     end if
     fld(:,:,:,v) = tmp3
  end do
  deallocate(tmp3)

  ! ================= 3. grid points: box, thinning, ocean only =================
  call select_points(lon, lat, lon_min, lon_max, lat_min, lat_max, stride, ilon, jlat)
  allocate(ocean(size(ilon), size(jlat)))
  do j = 1, size(jlat)
     do i = 1, size(ilon)
        ! a point is used only if no variable is ever missing there (land has no SST)
        ocean(i,j) = .not. any(ieee_is_nan(fld(ilon(i), jlat(j), :, :)))
     end do
  end do
  ! TODO (group decision): MEI.v2 also leaves out the Atlantic/Caribbean part of the box.

  npts = count(ocean)
  nv   = nvar * npts
  allocate(pi(npts), pj(npts), plon(npts), plat(npts), in34(npts))
  p = 0
  do j = 1, size(jlat)
     do i = 1, size(ilon)
        if (ocean(i,j)) then
           p = p + 1
           pi(p) = ilon(i);  pj(p) = jlat(j)
           plon(p) = modulo(lon(ilon(i)), 360.0_dp);  plat(p) = lat(jlat(j))
        end if
     end do
  end do
  in34 = plon >= n34_lon_min .and. plon <= n34_lon_max .and. plat >= n34_lat_min .and. plat <= n34_lat_max
  mem_gb = 5.0_dp * real(nv, dp)**2 * 8.0_dp / 1.0e9_dp
  print '(a, i6, a, i6, a, f6.2, a)', "> ", npts, " ocean points, nv =", nv, &
        " columns, EOF memory ~", mem_gb, " GB"

  ! column weights cos(lat): same for the 4 variables at one point
  allocate(wt(nv))
  do v = 1, nvar
     wt((v-1)*npts + 1 : v*npts) = cos(plat * deg2rad)
  end do

  ! ================= 4. EOF for each two-month season =================
  open(newunit=u1, file="output/mei_index.csv", status="replace", action="write")
  write(u1, '(a)') "year,season,label,mei,r2_eof1,r2_eof2,r2_eof3"
  open(newunit=u2, file="output/eof1_correlation.csv", status="replace", action="write")
  write(u2, '(a)') "season,label,variable,lon,lat,corr_with_mei"

  do s = 1, 12
     call season_years(ntime, s, iy)          ! years that have both months of season s
     nd = size(iy)

     ! ---- data matrix: row k = year iy(k), columns = all points of all variables ----
     allocate(x(nd, nv))
     do k = 1, nd
        do v = 1, nvar
           smean = season_mean(fld(:,:,:,v), s, iy(k))
           do p = 1, npts
              x(k, (v-1)*npts + p) = smean(pi(p), pj(p))
           end do
        end do
     end do

     ! ---- the EOF analysis ----
     allocate(pc(nd, nv), eof(nv, nv), ew(nv), r2(nv))
     call fsml_eof(x, nd, nv, pc=pc, eof=eof, ew=ew, opt=1, wt=wt, r2=r2)

     ! ---- MEI: sign rule (warm Nino-3.4 = positive) and unit variance ----
     call nino34_sign(eof(1:npts, 1), plon, plat, sgn)
     mei = sgn * pc(:, 1)
     sd  = sqrt(sum((mei - sum(mei)/nd)**2) / real(nd - 1, dp))
     mei = mei / sd

     ! ---- check: Nino-3.4 SST (season mean, box average) vs MEI ----
     n34 = [(sum(x(k, 1:npts), mask=in34) / count(in34), k = 1, nd)]

     do k = 1, nd
        write(u1, '(i4, ",", i2, ",", a, ",", f8.4, 3(",", f7.4))') start_year + iy(k) - 1, s, &
              season_label(s), mei(k), r2(1:3)
     end do
     do v = 1, nvar
        do p = 1, npts
           write(u2, '(i2, ",", a, ",", a, ",", f8.2, ",", f7.2, ",", f7.4)') s, &
                 season_label(s), trim(vnames(v)), plon(p), plat(p), &
                 corr(x(:, (v-1)*npts + p), mei)
        end do
     end do
     print '(a, a2, a, i3, a, f6.3, a, f6.3)', "> season ", season_label(s), ": years =", nd, &
           ", EOF1 explains", r2(1), ", corr(MEI, Nino3.4) =", corr(mei, n34)

     deallocate(x, pc, eof, ew, r2)
  end do
  close(u1);  close(u2)
  print '(a)', "> done: output/mei_index.csv, output/eof1_correlation.csv"

contains

  pure function corr(a, b) result(r)
     !! Pearson correlation of two series of equal length.
     real(dp), intent(in) :: a(:), b(:)
     real(dp) :: r, da(size(a)), db(size(b))
     da = a - sum(a) / size(a)
     db = b - sum(b) / size(b)
     r  = sum(da * db) / sqrt(sum(da**2) * sum(db**2))
  end function corr

end program step4_mei