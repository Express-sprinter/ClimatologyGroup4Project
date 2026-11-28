!====================================================================
! MAIN PROGRAM: main_csv
! Same MEI pipeline as main_mei, but the data comes from CSV files
! instead of the synthetic block.
!
! Usage: main_csv <data.csv> <coords.csv> <outdir>
!
!   data.csv   : header, then one row per (year, season):
!                year,season,c1,...,cNV   (season = 1..12, columns ordered
!                [SST | MSL | U10 | V10], no NaN)
!   coords.csv : header, then one row per data column:
!                col,variable,lon,lat     (variable = sst/msl/u10/v10)
!   outdir     : existing folder; receives mei_index.csv,
!                eof1_correlation.csv and nino34.csv
!====================================================================

program main_csv
    use iso_fortran_env, only: wp => real64, i4 => int32
    use mei_module, only: compute_mei_eof, compute_corr_with_mei, &
                          compute_nino34_index, write_mei_csv, &
                          write_eof_corr_csv, write_nino34_csv
    implicit none

    integer(i4), parameter :: n_modes = 3                       ! MEI (PC1), PC2, PC3
    character(len=2), parameter :: season_labels(12) = &
        ["DJ", "JF", "FM", "MA", "AM", "MJ", "JJ", "JA", "AS", "SO", "ON", "ND"]

    character(len=512)  :: f_data, f_coords, outdir
    character(len=8192) :: line
    integer(i4) :: u, ios, nv, n_sst, nrow, nd, s, i, j, ncol_id
    integer(i4) :: u_mei, u_eof, u_n34

    character(len=3), allocatable :: var_names(:)
    real(wp), allocatable :: lat_deg(:), lon_deg(:)               ! coordinates per column
    real(wp), allocatable :: all_x(:,:)                           ! every CSV row (nrow x nv)
    integer(i4), allocatable :: yr_all(:), sn_all(:), idx(:), years(:)
    real(wp), allocatable :: x(:,:), pc_out(:,:), eof_out(:,:), r2_out(:)
    real(wp), allocatable :: corr_out(:), nino34_out(:)

    ! --- 1. Command-line arguments ---
    if (command_argument_count() < 3) then
        print '(A)', "Usage: main_csv <data.csv> <coords.csv> <outdir>"
        error stop 1
    end if
    call get_command_argument(1, f_data)
    call get_command_argument(2, f_coords)
    call get_command_argument(3, outdir)

    ! --- 2. Read coords.csv: one row per data column ---
    nv = count_lines(f_coords)
    allocate(var_names(nv), lat_deg(nv), lon_deg(nv))
    open(newunit=u, file=trim(f_coords), status="old", action="read", iostat=ios)
    if (ios /= 0) error stop "main_csv: cannot open coords file"
    read(u, '(A)') line                                          ! skip header
    do j = 1, nv
        read(u, *) ncol_id, var_names(j), lon_deg(j), lat_deg(j)
    end do
    close(u)

    n_sst = count(var_names == "sst")
    if (n_sst == 0 .or. any(var_names(1:n_sst) /= "sst")) &
        error stop "main_csv: SST columns must come first in coords.csv"

    ! --- 3. Read data.csv: all rows, all seasons ---
    nrow = count_lines(f_data)
    allocate(all_x(nrow, nv), yr_all(nrow), sn_all(nrow))
    open(newunit=u, file=trim(f_data), status="old", action="read", iostat=ios)
    if (ios /= 0) error stop "main_csv: cannot open data file"
    read(u, '(A)') line                                          ! skip header
    do i = 1, nrow
        read(u, *, iostat=ios) yr_all(i), sn_all(i), all_x(i, :)
        if (ios /= 0) error stop "main_csv: bad row/column count in data file"
    end do
    close(u)
    print '(A,I0,A,I0,A)', "Read ", nrow, " rows x ", nv, " columns"

    allocate(eof_out(nv, n_modes), r2_out(n_modes), corr_out(nv))

    ! --- 4. Open output CSVs and write headers ---
    open(newunit=u_mei, file=trim(outdir)//"/mei_index.csv", status="replace", action="write")
    write(u_mei, '(A)') "year,season,label,mei,pc2,pc3,r2_eof1,r2_eof2,r2_eof3"
    open(newunit=u_eof, file=trim(outdir)//"/eof1_correlation.csv", status="replace", action="write")
    write(u_eof, '(A)') "season,label,variable,lon,lat,corr_with_mei"
    open(newunit=u_n34, file=trim(outdir)//"/nino34.csv", status="replace", action="write")
    write(u_n34, '(A)') "year,season,label,nino34_anom"

    ! --- 5. Loop over the 12 bi-monthly seasons ---
    do s = 1, 12
        idx = pack([(i, i = 1, nrow)], sn_all == s)              ! rows of this season
        nd  = size(idx)                                          ! years in this season (may differ per season)
        if (nd < n_modes + 1) error stop "main_csv: a season has too few years"
        x     = all_x(idx, :)                                    ! auto-(re)allocated to (nd, nv)
        years = yr_all(idx)
        if (allocated(pc_out)) deallocate(pc_out, nino34_out)
        allocate(pc_out(nd, n_modes), nino34_out(nd))

        call compute_mei_eof(x, lat_deg, lon_deg, n_sst, n_modes, pc_out, eof_out, r2_out)
        call compute_corr_with_mei(x, pc_out(:, 1), corr_out)
        call compute_nino34_index(x, lat_deg, lon_deg, n_sst, nino34_out)

        call write_mei_csv(u_mei, years, s, season_labels(s), pc_out, r2_out)
        call write_eof_corr_csv(u_eof, s, season_labels(s), var_names, lon_deg, lat_deg, corr_out)
        call write_nino34_csv(u_n34, years, s, season_labels(s), nino34_out)

        print '(A,I2,A,A,A,F6.2,A)', "  Season ", s, " (", season_labels(s), &
              ") done | EOF1 explains ", r2_out(1) * 100.0_wp, "% of variance"
    end do

    close(u_mei); close(u_eof); close(u_n34)
    print '(A)', "All done: mei_index.csv, eof1_correlation.csv, nino34.csv written to " // trim(outdir)

contains

    function count_lines(fname) result(n)
        !! Number of non-empty data lines in a CSV (header excluded).
        character(len=*), intent(in) :: fname
        integer(i4) :: n, uu, st
        character(len=8192) :: ln
        n = -1                                                   ! -1 so the header is not counted
        open(newunit=uu, file=trim(fname), status="old", action="read", iostat=st)
        if (st /= 0) then
            print '(A)', "main_csv: cannot open " // trim(fname)
            error stop 1
        end if
        do
            read(uu, '(A)', iostat=st) ln
            if (st /= 0) exit
            if (len_trim(ln) > 0) n = n + 1
        end do
        close(uu)
        n = max(n, 0)
    end function count_lines

end program main_csv
