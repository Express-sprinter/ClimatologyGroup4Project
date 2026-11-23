!====================================================================
! MAIN PROGRAM: main_mei
! This is the main program for the MEI (Multivariate ENSO Index) calculation.
! It sets up the 12 overlapping bi-monthly seasons, reads the output data, and
! writes their column headers, then loops over all 12 seasons.
! The program calls the mei_module subroutines, writes the season's output to CSV
! files, and prints the season's output to the screen.
! 
! NOTES: The program still generates ENSO-like dataset
! (marked with a REPLACE THIS BLOCK banner so please check and change with
! the exact data)
!====================================================================

program main_mei                                               ! Begin main executable program
    use iso_fortran_env, only: wp => real64, i4 => int32       ! Use 64-bit real (wp) and 32-bit int (i4)
    use mei_module, only: compute_mei_eof, &                   ! Import core EOF/MEI subroutine
                          compute_corr_with_mei, &             ! Import correlation map subroutine
                          compute_nino34_index, &              ! Import Nino 3.4 subroutine
                          write_mei_csv, &                     ! Import MEI CSV writer
                          write_eof_corr_csv, &                ! Import correlation CSV writer
                          write_nino34_csv                     ! Import Nino 3.4 CSV writer
    implicit none                                              ! Require explicit declarations

    ! --- Dimensions for the synthetic test (this needs to be updated with real ERA-Interim grid later) ---
    integer(i4), parameter :: nd      = 38                     ! 38 years (e.g., 1980 to 2017)
    integer(i4), parameter :: n_pts   = 5                      ! 5 dummy grid points per variable
    integer(i4), parameter :: n_sst   = n_pts                  ! First 5 columns are SST
    integer(i4), parameter :: nv      = 4 * n_pts              ! Total columns = 4 variables * 5 points = 20
    integer(i4), parameter :: n_modes = 3                      ! Retain top 3 modes (MEI, PC2, PC3)
    real(wp),    parameter :: PI      = acos(-1.0_wp)          ! Mathematical constant pi

    ! 12 overlapping bi-monthly seasons required by Group 4 brief
    character(len=2), parameter :: season_labels(12) = &       ! Array of 12 two-letter season codes
        ["DJ", "JF", "FM", "MA", "AM", "MJ", &                 ! Seasons 1 to 6
         "JJ", "JA", "AS", "SO", "ON", "ND"]                   ! Seasons 7 to 12

    ! --- Data arrays ---
    integer(i4)      :: years(nd)                              ! Calendar years (1980..2017)
    real(wp)         :: x(nd, nv)                              ! Anomaly matrix for one season
    real(wp)         :: lat_deg(nv)                            ! Latitude (deg) of every column in x
    real(wp)         :: lon_deg(nv)                            ! Longitude (deg) of every column in x
    character(len=3) :: var_names(nv)                          ! Variable name ("sst","msl","u10","v10") per col

    ! --- Output arrays returned by mei_module ---
    real(wp) :: pc_out(nd, n_modes)                            ! Standardised PC1 (MEI), PC2, PC3
    real(wp) :: eof_out(nv, n_modes)                           ! Unweighted EOF1, EOF2, EOF3
    real(wp) :: r2_out(n_modes)                                ! Explained variance fractions
    real(wp) :: corr_out(nv)                                   ! Spatial correlation with MEI
    real(wp) :: nino34_out(nd)                                 ! Nino 3.4 SST anomaly time series

    ! --- Synthetic test helpers & file units ---
    real(wp)    :: true_enso(nd)                               ! Synthetic 4-year ENSO wave (for testing)
    real(wp)    :: noise(nd, nv)                               ! Small random noise (for testing)
    real(wp)    :: base_lats(n_pts), base_lons(n_pts)          ! Coordinates of the 5 dummy grid points
    integer(i4) :: s, t, j, p                                  ! Loop counters: season, year, column, point
    integer(i4) :: u_mei, u_eof, u_n34                         ! File unit numbers for the 3 CSV files

    ! --- 1. Initialise calendar years (1980..2017) ---
    do t = 1, nd                                               ! Loop over all 38 years
        years(t) = 1979_i4 + t                                 ! Fill 1980, 1981, ..., 2017
    end do                                                     ! End year setup

    ! --- 2. Set up dummy coordinates (3 of the 5 points sit inside Nino 3.4: 5S-5N, 190E-240E) ---
    base_lats = [-18.0_wp,  -2.0_wp,   0.0_wp,   2.0_wp,  18.0_wp] ! Latitudes spanning tropical Pacific
    base_lons = [140.0_wp, 200.0_wp, 215.0_wp, 230.0_wp, 270.0_wp] ! Longitudes (140E to 90W)

    do p = 1, n_pts                                            ! Assign coordinates & labels for all 4 variables
        ! Columns 1..5 = SST
        lat_deg(p)             = base_lats(p)                  ! SST latitude
        lon_deg(p)             = base_lons(p)                  ! SST longitude
        var_names(p)           = "sst"                         ! SST variable tag

        ! Columns 6..10 = MSL (Sea Level Pressure)
        lat_deg(n_pts + p)     = base_lats(p)                  ! MSL latitude
        lon_deg(n_pts + p)     = base_lons(p)                  ! MSL longitude
        var_names(n_pts + p)   = "msl"                         ! MSL variable tag

        ! Columns 11..15 = U10 (Zonal wind)
        lat_deg(2*n_pts + p)   = base_lats(p)                  ! U10 latitude
        lon_deg(2*n_pts + p)   = base_lons(p)                  ! U10 longitude
        var_names(2*n_pts + p) = "u10"                         ! U10 variable tag

        ! Columns 16..20 = V10 (Meridional wind)
        lat_deg(3*n_pts + p)   = base_lats(p)                  ! V10 latitude
        lon_deg(3*n_pts + p)   = base_lons(p)                  ! V10 longitude
        var_names(3*n_pts + p) = "v10"                         ! V10 variable tag
    end do                                                     ! End coordinate setup

    ! --- 3. Open the three output CSV files and write their header rows ---
    open(newunit=u_mei, file="mei_index.csv", status="replace", action="write")        ! Open MEI CSV
    write(u_mei, '(A)') "year,season,label,mei,pc2,pc3,r2_eof1,r2_eof2,r2_eof3"        ! Write MEI header

    open(newunit=u_eof, file="eof1_correlation.csv", status="replace", action="write") ! Open EOF map CSV
    write(u_eof, '(A)') "season,label,variable,lon,lat,corr_with_mei"                  ! Write EOF header

    open(newunit=u_n34, file="nino34.csv", status="replace", action="write")           ! Open Nino 3.4 CSV
    write(u_n34, '(A)') "year,season,label,nino34_anom"                                ! Write Nino 3.4 header

    call random_seed()                                         ! Initialise random generator for test noise

    ! --- 4. Main loop over all 12 overlapping bi-monthly seasons ---
    print '(A)', "Running MEI EOF pipeline across 12 bi-monthly seasons..." ! Status message
    do s = 1, 12                                               ! Loop from season 1 (DJ) to season 12 (ND)

        ! ======================================================================
        ! BEGIN SYNTHETIC TEST DATA (REPLACE THIS BLOCK WITH REAL DATA LOADER)
        ! ======================================================================
        call random_number(noise)                              ! Draw uniform random numbers in [0, 1]
        noise = (noise - 0.5_wp) * 0.4_wp                      ! Centre noise around 0

        do t = 1, nd                                           ! Build synthetic 4-year ENSO signal
            true_enso(t) = sin(2.0_wp * PI * (real(t, wp) + real(s, wp)/12.0_wp) / 4.0_wp)
        end do                                                 ! End signal loop

        do j = 1, nv                                           ! Fill each variable with realistic unit scales
            if (var_names(j) == "sst") then                    ! SST: warms during El Nino (+1.5 K)
                x(:, j) =  1.5_wp * true_enso(:) + noise(:, j)
            else if (var_names(j) == "msl") then               ! MSL: drops in eastern Pacific (-200 Pa)
                x(:, j) = -200.0_wp * true_enso(:) + 30.0_wp * noise(:, j)
            else if (var_names(j) == "u10") then               ! U10: westerly wind anomaly (+3.0 m/s)
                x(:, j) =  3.0_wp * true_enso(:) + 0.6_wp * noise(:, j)
            else                                               ! V10: meridional wind anomaly (-1.5 m/s)
                x(:, j) = -1.5_wp * true_enso(:) + 0.6_wp * noise(:, j)
            end if                                             ! End variable fill
        end do                                                 ! End column loop
        ! ======================================================================
        ! END SYNTHETIC TEST DATA
        ! ======================================================================

        ! Step A: Compute EOFs, MEI (PC1), PC2, PC3, and explained variance (r2)
        call compute_mei_eof(x, lat_deg, lon_deg, n_sst, n_modes, & ! Inputs
                             pc_out, eof_out, r2_out)               ! Outputs

        ! Step B: Compute spatial correlation map between each column of x and MEI
        call compute_corr_with_mei(x, pc_out(:, 1), corr_out)       ! Output: corr_out(nv)

        ! Step C: Compute independent Nino 3.4 SST anomaly index for validation
        call compute_nino34_index(x, lat_deg, lon_deg, n_sst, nino34_out) ! Output: nino34_out(nd)

        ! Step D: Append this season's results to all three CSV files
        call write_mei_csv(u_mei, years, s, season_labels(s), pc_out, r2_out)
        call write_eof_corr_csv(u_eof, s, season_labels(s), var_names, lon_deg, lat_deg, corr_out)
        call write_nino34_csv(u_n34, years, s, season_labels(s), nino34_out)

        ! Print quick terminal summary for this season
        print '(A,I2,A,A,A,F6.2,A)', "  Season ", s, " (", season_labels(s), & ! Season ID and label
              ") done | EOF1 explains ", r2_out(1) * 100.0_wp, "% of variance" ! Variance %
    end do                                                     ! End 12-season loop

    ! --- 5. Close all CSV files cleanly ---
    close(u_mei)                                               ! Close mei_index.csv
    close(u_eof)                                               ! Close eof1_correlation.csv
    close(u_n34)                                               ! Close nino34.csv

    print '(A)', "All done! Generated: mei_index.csv, eof1_correlation.csv, nino34.csv" ! Final message
end program main_mei                                           ! End of main_mei program