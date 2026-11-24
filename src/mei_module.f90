! =================================================================
! The MEI Calculation Module
! This module is used for performing the core multivariate EOF analysis
! for one bi-monthly season. The process, generally, includes standardising
! each column, weighting by sqrt(cos(lat)), calling fsml_eof, extracting the
! top modes, scaling PCs to unit variance, and enforcing the El Nino = positive
! sign convention using Nino 3.4 SST points. The remaining subroutines compute
! the spatial correlation map, compute the Nino 3.4 SST anomaly index, and writ
! the result into CSV files
! ==================================================================

module mei_module
    use iso_fortran_env, only: wp => real64, i4 => int32     ! Using 64-bit real (wp) based on fsml_eof doc and 32-bit int (i4)
    use fsml, only: fsml_eof                                ! Importing the EOF subroutine from the fsml library
    implicit none
    private                                                 ! Keeping internal constants/helpers private by default

    ! Six subroutines that external programs can call to perform
    public :: compute_mei_eof                               ! Core EOF/MEI calculation for one season
    public :: compute_corr_with_mei                         ! Spatial Perason correlation map with MEI
    public :: compute_nino34_index                          ! Spatial mean SST anomlay in Nino 3.4 region
    public :: write_mei_csv                                 ! Export MEI/PCs/r2 to CSV
    public :: write_eof_corr_csv                            ! Eport correlation map to CSV
    public :: write_nino34_csv                              ! Export Nino 3.4 index to CSV

    real(wp), parameter :: DEG2RAD = acos(-1.0_wp) / 180.0_wp ! Constant converting degrees to radians

contains

    !======================================================================
    ! SUBROUTINE 1: compute_mei_eof
    ! Computes the leading EOFs, standardised PCS (PC1 = MEI), and explained
    ! variance (r2) for ONE bi-monthly season of SST, SLP, U10, V10
    !======================================================================

    subroutine compute_mei_eof(x, lat_deg, lon_deg, n_sst, n_modes, pc_out, eof_out, r2_out)

        real(wp), intent(in) :: x(:,:)          ! Input anomaly data matrix (years (nd) x columns (nv))
        real(wp), intent(in) :: lat_deg(:)      ! Latitude values in degrees for each column (nv)
        real(wp), intent(in) :: lon_deg(:)      ! Longitude values in degrees for each column (nv)
        integer(i4), intent(in) :: n_sst        ! Number of SST columns based on start of x
        integer(i4), intent(in) :: n_modes      ! Number of EOF modes to compute (i.e., 3)
        real(wp), intent(out) :: pc_out(:,:)    ! Output PC time series (years (nd) x modes (n_modes))
        real(wp), intent(out) :: eof_out(:,:)   ! Output EOF spatial patterns (columns (nv) x modes (n_modes))
        real(wp), intent(out) :: r2_out(:)      ! Output explained variance for each mode (n_modes)

        integer(i4) :: nd, nv, k, j             ! Time steps & valid spatial*variable columns, loop counters
        integer(i4) :: idx, nino34_cnt          ! Source column index, Nino 3.4 SST column count
        real(wp) :: mu                          ! Temporary mean of each column
        real(wp) :: sd                          ! Temporary standard deviation of each column
        real(wp) :: w                           ! Weighting factor for each column based on latitude
        real(wp) :: lon360                      ! Temporary longitude in 0-360 degrees
        real(wp) :: nino34_sum                  ! Sum of EOF1 loading inside Nino 3.4 area

        real(wp), allocatable :: x_work(:,:)    ! Working copy of x for standardisation and weighting
        real(wp), allocatable :: pc_full(:,:)   ! Full PC matrix required by fsml_eof
        real(wp), allocatable :: eof_full(:,:)  ! Full EOF matrix required by fsml_eof
        real(wp), allocatable :: ew_full(:)     ! Full eigenvalue vector from fsml_eof
        real(wp), allocatable :: r2_full(:)     ! Full explained variance vector from fsml_eof

        nd = size(x, 1, kind=i4)  ! Number of time steps/years (rows) from data (x)
        nv = size(x, 2, kind=i4)  ! Number of valid spatial*variable columns (columns) from data (x)

        if (n_modes < 1 .or. n_modes > min(nd, nv)) then    ! Checking for invalid number of modes request
            error stop "compute_mei_eof: invalid n_modes."  ! Stop message
        end if

        allocate(x_work(nd, nv))        ! Allocate working copy of x for standardisation and weighting
        allocate(pc_full(nd, nv))       ! Allocate full pc array on heap
        allocate(eof_full(nv, nv))      ! Allocate full eof array on heap
        allocate(ew_full(nv))           ! Allocate full eigenvalue array on heap
        allocate(r2_full(nv))           ! Allocate full explained variance array on heap

        ! === STEP 1 & 2: Standardise each colum (z-score), then apply weighting ===
        do j = 1, nv                                        ! Loop over grid point & variable column
            mu = sum(x(:,j)/real(nd,wp))                    ! Compute mean of column j accross all years
            sd = sqrt(sum((x(:,j)-mu)**2)/real(nd-1,wp))    ! Compute sample standard deviation of column j accross all years
            w = sqrt(max(0.0_wp, cos(lat_deg(j)*DEG2RAD)))  ! Compute weighting factor based on latitude; clamp negative values to 0.0 to avoid NaN for latitudes > 90 degrees

            ! Check if column has non-zero variance
            if (sd > 1.0e-12_wp) then
                x_work(:,j) = ((x(:,j) - mu) / sd) * w      ! Standardise first, then multiply by area weigth
            else
                x_work(:,j) = 0.0_wp                        ! If column has zero variance, set to zero to avoid NaN
            end if
        end do
        
        ! === STEP 3: Call fsml_eof to compute EOFs, PCs, and explained variance ===
        call fsml_eof(x_work, nd, nv, pc_full, eof_full, ew_full, opt = 0_i4, r2 = r2_full) ! opt=0 keeps the weighting

        ! === STEP 4: Extract top n_modes safely regardless of eigenvalue sort order ===
        
        ! Case A: if the first eigenvalue is greater than or equal to the last eigenvalue, assuming descending order
        if (ew_full(1) >= ew_full(nv)) then
            do k = 1, n_modes
                pc_out(:,k) = pc_full(:,k)          ! Extract the k-th PC time series
                eof_out(:,k) = eof_full(:,k)        ! Extract the k-th EOF spatial pattern
                r2_out(k) = r2_full(k)              ! Extract the k-th explained variance
            end do
        
        ! Case B: if the first eigenvalue is less than the last eigenvalue, assuming ascending order (nv = largest)
        else
            do k = 1, n_modes
                idx = nv - k + 1                       ! Pick the index from the end for ascending order
                pc_out(:,k) = pc_full(:,idx)           ! Copy leading PC from column idx
                eof_out(:,k) = eof_full(:,idx)         ! Copy leading EOF from column idx
                r2_out(k) = r2_full(idx)               ! Copy leading explained variance from index idx
            end do
        end if

        ! === STEP 5: Standardise every returned PC to mean 0 and std dev 1 ===
        do k = 1, n_modes
            mu = sum(pc_out(:,k)/real(nd,wp))                    ! Compute mean of PC k
            sd = sqrt(sum((pc_out(:,k)-mu)**2)/real(nd-1,wp))    ! Compute sample standard deviation of PC k
            if (sd > 1.0e-12_wp) then
                pc_out(:,k) = (pc_out(:,k) - mu) / sd             ! Standardise PC k to mean 0 and std dev 1
            else
                pc_out(:,k) = 0.0_wp                               ! If PC has zero variance, set to zero to avoid NaN
            end if
        end do

        ! === STEP 6a: Remove weights from EOFs to get the actual spatial patterns ===
        do j = 1, nv
            w = sqrt(max(cos(lat_deg(j) * DEG2RAD), 0.0_wp))    ! Recompute same area weight for column j; clamp negative values to 0.0 to avoid NaN for latitudes > 90 degrees
            if (w > 1.0e-12_wp) then
                eof_out(j,:) = eof_out(j,:)/ w                  ! Divide out area weight across all kept modes
            end if
        end do

        ! === STEP 6b: Enforce El Nino = positive sign convention for EOF1 ===
        nino34_cnt = 0_i4
        nino34_sum = 0.0_wp
        do j = 1, n_sst                                         ! Loop only onver SST columns
            lon360 = modulo(lon_deg(j), 360.0_wp)                  ! Convert longitude to 0-360 degrees
            if (lat_deg(j) >= -5.0_wp .and. lat_deg(j) <= 5.0_wp .and. lon360 >= 190.0_wp .and. lon360 <= 240.0_wp) then
                nino34_sum = nino34_sum + eof_out(j,1)           ! Sum EOF1 loading inside Nino 3.4 area
                nino34_cnt = nino34_cnt + 1_i4                    ! Count number of SST columns inside Nino 3.4 area
            end if
        end do

        ! If the sum of EOF1 loadings in the Nino 3.4 region is negative, flip the sign of EOF1 and PC1
        if (nino34_cnt > 0_i4 .and. nino34_sum < 0.0_wp) then
            eof_out(:,1) = -eof_out(:,1)                         ! Flip the sign of EOF1 so Nino 3.4 warming is positive
            pc_out(:,1) = -pc_out(:,1)                           ! Flip the sign of PC1 to keep PC1 * EOF1 consistent
        end if

        ! === STEP 7: Deallocate working arrays to free memory ===
        deallocate(x_work, pc_full, eof_full, ew_full, r2_full)  ! Deallocate working arrays to free memory
    end subroutine compute_mei_eof

    ! ======================================================================
    ! SUBROUTINE 2: compute_corr_with_mei
    ! Computes the spatial Pearson correlation map between the MEI (PC1) and
    ! each column of the input data matrix x. The correlation is computed as:
    ! r = cov(x, PC1) / (std(x) * std(PC1)), where cov is the covariance and std is the standard deviation.
    ! Produces value in [-1, 1] for clean multi-variable spatial maps.
    ! ======================================================================

    subroutine compute_corr_with_mei(x, mei, corr_out)
        
        real(wp), intent(in) :: x(:,:)          ! Input anomaly data matrix (years (nd) x columns (nv))
        real(wp), intent(in) :: mei(:)          ! Seasonal MEI time series = pc_out(:,1) (nd)
        real(wp), intent(out) :: corr_out(:)    ! Output correlation map (columns (nv))

        integer(i4) :: nd, nv, j                ! Time steps & valid spatial*variable columns, loop counter
        real(wp) :: mu_x, mu_m                  ! Temporary means for x and MEI
        real(wp) :: num, den_x, den_m           ! Numerator and denominators of Pearson r

        nd = size(x, 1, kind=i4)                ! Number of time steps/years (rows) from data (x)
        nv = size(x, 2, kind=i4)                ! Number of valid spatial*variable columns (columns) from data (x)

        mu_m = sum(mei / real(nd, wp))          ! Compute mean of MEI time series
        den_m = sqrt(sum((mei - mu_m)**2))      ! Compute L2 norm of centred MEI

        do j = 1, nv                            ! Loop over grid point & variable
            mu_x = sum(x(:,j) / real(nd, wp))   ! Compute mean of column j accross all years
            den_x = sqrt(sum((x(:,j) - mu_x)**2)) ! Compute L2 norm of centred column j

            ! Safety check for zero variance to avoid division by zero
            if (den_x > 1.0e-12_wp .and. den_m > 1.0e-12_wp) then
                num = sum((x(:,j) - mu_x) * (mei - mu_m)) ! Compute covariance between column j and MEI
                corr_out(j) = num / (den_x * den_m)       ! Compute Pearson correlation coefficient
            else
                corr_out(j) = 0.0_wp                      ! If either has zero variance, set correlation to 0
            end if
        end do
    
    end subroutine compute_corr_with_mei

    !======================================================================
    ! SUBROUTINE 3: compute_nino34_index
    ! Computes the spatial mean SST anomaly in the Nino 3.4 region (5N-5S, 190E-240E) for each time step.
    !======================================================================

    subroutine compute_nino34_index(x, lat_deg, lon_deg, n_sst, nino34_out)

        real(wp), intent(in) :: x(:,:)          ! Input anomaly data matrix (years (nd) x columns (nv))
        real(wp), intent(in) :: lat_deg(:)      ! Latitude values in degrees for each column (nv)
        real(wp), intent(in) :: lon_deg(:)      ! Longitude values in degrees for each column (nv)
        integer(i4), intent(in) :: n_sst        ! Number of SST columns based on start of x (1..n_sst)
        real(wp), intent(out) :: nino34_out(:)  ! Output Nino 3.4 index time series (years (nd))

        integer(i4) :: j                ! Loop counter for columns
        integer(i4) :: cnt              ! Number of SST points inside Nino 3.4
        real(wp) :: lon360              ! Temporary longitude in 0-360 degrees

        nino34_out = 0.0_wp               ! Initialize output array to zero
        cnt = 0_i4                        ! Initialize counter for Nino 3.4 points

        do j = 1, n_sst                   ! Loop only over SST columns
            lon360 = modulo(lon_deg(j), 360.0_wp)  ! Convert longitude to 0-360 degrees
            if (lat_deg(j) >= -5.0_wp .and. lat_deg(j) <= 5.0_wp .and. lon360 >= 190.0_wp .and. lon360 <= 240.0_wp) then
                nino34_out = nino34_out + x(:,j)   ! Accumulate SST anomalies in Nino 3.4 region
                cnt = cnt + 1_i4                   ! Increment counter for Nino 3.4 points
            end if
        end do

        if (cnt > 0_i4) then ! Avoid dividing by zero if box was empty
            nino34_out = nino34_out / real(cnt, wp)  ! Compute spatial mean of Nino 3.4 index
        end if

    end subroutine compute_nino34_index

    !======================================================================
    ! SUBROUTINE 4: write_mei_csv
    ! Make the one bi-monthly season of MEI, PC2, PC3, and r2 to csv file
    !======================================================================

    subroutine write_mei_csv(unit_id, years, season_id, season_label, pc_out, r2_out)

        integer(i4), intent(in) :: unit_id          ! File unit number for writing the CSV file
        integer(i4), intent(in) :: years(:)         ! Array of years corresponding to the PC time series (nd)
        integer(i4), intent(in) :: season_id        ! Integer representing the bi-monthly season (1..12)
        character(len=*), intent(in) :: season_label ! String label for the bi-monthly season (e.g., "DJ", "JF", etc.)
        real(wp), intent(in) :: pc_out(:,:)         ! PCs (nd x >=3): col 1=MEI, 2=PC2, 3=PC3
        real(wp), intent(in) :: r2_out(:)           ! Explained variance for each mode (>=3)

        integer(i4) :: nd, t                        ! Number of time steps/years (rows) and loop counter

        nd = size(years, kind=i4)  ! Number of time steps/years (rows) from years array
        do t = 1, nd
            write(unit_id, '(I0,",",I0,",",A,",",6(F8.4,:,","))') & ! Format: int,int,str,6 floats
                years(t), season_id, trim(season_label), &     ! Year, season number, season label
                pc_out(t, 1), pc_out(t, 2), pc_out(t, 3), &    ! MEI (PC1), PC2, PC3
                r2_out(1), r2_out(2), r2_out(3)                ! r2 for EOF1, EOF2, EOF3
        end do                                                 ! End year loop
    
    end subroutine write_mei_csv

    !======================================================================
    ! SUBROUTINE 5: write_eof_corr_csv
    ! Make one bi-monthly season of spatial correlations to eof1_correlation.csv
    !======================================================================
    
    subroutine write_eof_corr_csv(unit_id, season_id, season_label, var_names, lon_deg, lat_deg, corr_out)

        integer(i4), intent(in) :: unit_id          ! File unit number for writing the CSV file
        integer(i4), intent(in) :: season_id        ! Integer representing the bi-monthly season (1..12)
        character(len=*), intent(in) :: season_label ! String label for the bi-monthly season (e.g., "DJ", "JF", etc.)
        character(len=*), intent(in) :: var_names(:) ! Array of variable names corresponding to each column ("sst", "slp", "u10", "v10"))
        real(wp), intent(in) :: lon_deg(:)          ! Longitude values in degrees for each column (nv)
        real(wp), intent(in) :: lat_deg(:)          ! Latitude values in degrees for each column (nv)
        real(wp), intent(in) :: corr_out(:)         ! Output correlation with MEI map (columns (nv))

        integer(i4) :: nv, j                        ! Number of valid spatial*variable columns, loop counter

        nv = size(corr_out, kind=i4)  ! Number of valid spatial*variable columns (columns)

        do j = 1, nv
            write(unit_id, '(I0,",",A,",",A,",",F8.2,",",F8.2,",",F8.4)') & ! Format: int,int,str,float,float,float
                season_id, trim(season_label), trim(var_names(j)), &          ! Season number, season label, variable name
                lon_deg(j), lat_deg(j), corr_out(j)                           ! Longitude, latitude, correlation value
        end do

    end subroutine write_eof_corr_csv

    !======================================================================
    ! SUBROUTINE 6: write_nino34_csv
    ! Make one bi-monthly season of Nino 3.4 index to nino34_index.csv
    !======================================================================

    subroutine write_nino34_csv(unit_id, years, season_id, season_label, nino34_out)

        integer(i4), intent(in) :: unit_id          ! File unit number for writing the CSV file
        integer(i4), intent(in) :: years(:)         ! Array of years corresponding to the Nino 3.4 index time series (nd)
        integer(i4), intent(in) :: season_id        ! Integer representing the bi-monthly season (1..12)
        character(len=*), intent(in) :: season_label ! String label for the bi-monthly season (e.g., "DJ", "JF", etc.)
        real(wp), intent(in) :: nino34_out(:)       ! Output Nino 3.4 index time series (years (nd))

        integer(i4) :: nd, t                        ! Number of time steps/years (rows) and loop counter

        nd = size(years, kind=i4)  ! Number of time steps/years (rows) from years array
        do t = 1, nd
            write(unit_id, '(I0,",",I0,",",A,",",F8.4)') & ! Format: int,int,str,float
                years(t), season_id, trim(season_label), nino34_out(t)  ! Year, season number, season label, Nino 3.4 index value
        end do                                                 ! End year loop
    
    end subroutine write_nino34_csv

end module mei_module