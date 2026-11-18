module mei_prep
! ==== Description
!! Pre-processing steps for a Multivariate ENSO Index (MEI) style EOF analysis:
!!  1. choose grid points inside the MEI box (30S-30N, 100E-70W), optionally thinned
!!  2. build two-month ("bi-monthly") season means, e.g. DJ = mean(Dec of year-1, Jan of year)
!!  3. stack all variables side by side into one data matrix X(nd, nv)
!!  4. fix the arbitrary sign of EOF 1 so that positive = El Nino

  use iso_fortran_env, only: dp => real64
  use, intrinsic :: ieee_arithmetic, only: ieee_is_nan

  implicit none
  private

  public :: select_points, season_mean, season_years, nino34_sign
  public :: season_label

  character(len=2), parameter :: season_label(12) = &
       ["DJ", "JF", "FM", "MA", "AM", "MJ", "JJ", "JA", "AS", "SO", "ON", "ND"]

contains

! -------------------------------------------------------------------- !
pure function lon360(lon) result(l)
  !! Map any longitude convention (-180..180 or 0..360) onto 0..360.
  real(dp), intent(in) :: lon
  real(dp) :: l
  l = modulo(lon, 360.0_dp)
end function lon360

! -------------------------------------------------------------------- !
subroutine select_points(lon, lat, lon_w, lon_e, lat_s, lat_n, stride, ilon, jlat)
  !! Return index lists of longitudes and latitudes inside the box.
  !! lon_w, lon_e in 0..360 (100E -> 100, 70W -> 290). stride = keep every n-th point.
  real(dp), intent(in)  :: lon(:), lat(:)
  real(dp), intent(in)  :: lon_w, lon_e, lat_s, lat_n
  integer,  intent(in)  :: stride
  integer, allocatable, intent(out) :: ilon(:), jlat(:)
  integer :: i, k
  integer :: tmp(max(size(lon), size(lat)))

  k = 0
  do i = 1, size(lon)
     if (lon360(lon(i)) >= lon_w .and. lon360(lon(i)) <= lon_e) then
        k = k + 1; tmp(k) = i
     end if
  end do
  ilon = tmp(1:k:stride)

  k = 0
  do i = 1, size(lat)
     if (lat(i) >= lat_s .and. lat(i) <= lat_n) then
        k = k + 1; tmp(k) = i
     end if
  end do
  jlat = tmp(1:k:stride)
end subroutine select_points

! -------------------------------------------------------------------- !
subroutine season_years(ntime, s, iy)
  !! Which years (1 = first year in file) have both months of season s?
  !! s = 1 (DJ) ... 12 (ND). The season is labelled with the year of its 2nd month.
  !! Assumes the file starts in January and is monthly without gaps.
  integer, intent(in)               :: ntime, s
  integer, allocatable, intent(out) :: iy(:)
  integer :: nyears, y, t2, k
  integer, allocatable :: tmp(:)

  nyears = (ntime + 11) / 12
  allocate(tmp(nyears))
  k = 0
  do y = 1, nyears
     t2 = (y - 1) * 12 + s           ! time index of the 2nd month (Jan for DJ, ..., Dec for ND)
     if (t2 - 1 >= 1 .and. t2 <= ntime) then
        k = k + 1; tmp(k) = y
     end if
  end do
  iy = tmp(1:k)
end subroutine season_years

! -------------------------------------------------------------------- !
pure function season_mean(x, s, y) result(m)
  !! Two-month mean field for season s of year y: mean of months t2-1 and t2.
  real(dp), intent(in) :: x(:,:,:)       !! (lon, lat, time), monthly from January
  integer,  intent(in) :: s, y
  real(dp) :: m(size(x,1), size(x,2))
  integer  :: t2
  t2 = (y - 1) * 12 + s
  m  = 0.5_dp * (x(:,:,t2-1) + x(:,:,t2))
end function season_mean

! -------------------------------------------------------------------- !
subroutine nino34_sign(eof1_sst, plon, plat, sgn)
  !! EOF signs are arbitrary (v and -v are equally valid eigenvectors).
  !! Convention: MEI > 0 = El Nino, i.e. SST loading positive in Nino-3.4 (5S-5N, 170W-120W).
  real(dp), intent(in)  :: eof1_sst(:)     !! SST part of EOF 1 (one value per grid point)
  real(dp), intent(in)  :: plon(:), plat(:)!! coordinates of those points
  real(dp), intent(out) :: sgn             !! +1 or -1
  real(dp) :: s
  integer  :: p
  s = 0.0_dp
  do p = 1, size(eof1_sst)
     if (abs(plat(p)) <= 5.0_dp .and. lon360(plon(p)) >= 190.0_dp &
         .and. lon360(plon(p)) <= 240.0_dp) s = s + eof1_sst(p)
  end do
  sgn = merge(-1.0_dp, 1.0_dp, s < 0.0_dp)
end subroutine nino34_sign

end module mei_prep