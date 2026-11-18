module config

! This module is used to store configuration parameters for 
! the netcdf file and variable names used in the project.

  use iso_fortran_env, only: dp => real64
  implicit none
  public

  ! ---- Input Files Configuration ----
  integer, parameter :: nvar = 4 ! Number of variables in the netcdf file
  character(len=64), parameter :: files(nvar)  = [character(len=64) :: &
       "data/sst_monthly.nc", & ! SST data defines the ocean mask and fixes the sign of the MEI from SST
       "data/msl_monthly.nc", &
       "data/u10_monthly.nc", &
       "data/v10_monthly.nc" ]
  character(len=64), parameter :: vnames(nvar) = [character(len=16) :: &
       "sst", &
       "msl", &
       "u10", &
       "v10" ]
  
  ! ---- Coordinate Variables Configuration, as in the file ----
  character(len=16), parameter :: latname = "latitude"
  character(len=16), parameter :: lonname = "longitude"
  character(len=16), parameter :: timename = "time"

  ! ---- Time Configuration ----
  integer, parameter :: start_year = 1979   ! Based on the data information
  integer, parameter :: start_month = 1     ! Based on the data information and for season code

  ! ---- Area of Interest Configuration (Based on the Assignment Document) ----
  real(dp), parameter :: lon_min = 100.0_dp, lon_max = 290.0_dp
  real(dp), parameter :: lat_min = -30.0_dp, lat_max = 30.0_dp 
  
  ! ---- Nino-3.4 Region Configuration ----
  !! primary area of the equatorial Pacific Ocean (5°N–5°S, 170°W–120°W) 
  !! used to monitor and define the El Niño–Southern Oscillation (ENSO) cycle
  !! including El Niño, La Niña, and neutral conditions
  real(dp), parameter :: n34_lon_min = 190.0_dp, n34_lon_max = 240.0_dp
  real(dp), parameter :: n34_lat_min = -5.0_dp, n34_lat_max = 5.0_dp

  ! ---- Climatology Reference Period Configuration (Based on WMO) ----
  integer, parameter :: clim_start_year = 1981, clim_end_year = 2010

  ! ---- Grid Thinning Configuration ----
  !! The grid thinning is used to reduce the number of grid points in the analysis
  !! by considering only every nth grid point in the latitude and longitude directions.
  integer, parameter :: stride = 8 ! 8 is used to reduce the number of grid points in the analysis 
                    !by considering only every 8th grid point in the latitude and longitude directions.

end module config