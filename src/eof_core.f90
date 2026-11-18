! eof_core.f90 - heavy computation for EOF (called from Python via f2py)
! X = anomaly matrix (nt times x ns spatial points), already clean and standardized.

! Temporal covariance matrix C = X X^T / (nt-1), size nt x nt.
! Trick nt << ns: eigendecomposing C (small) is equivalent to EOF of X^T X (huge).
subroutine covariance(x, nt, ns, c)
    implicit none
    integer, intent(in) :: nt, ns
    real(8), intent(in) :: x(nt, ns)
    real(8), intent(out) :: c(nt, nt)
    integer :: i, j, s
    c = 0.0d0
    do s = 1, ns                      ! outermost loop over columns -> contiguous memory access
        do j = 1, nt
            do i = j, nt              ! lower triangle only (C is symmetric)
                c(i, j) = c(i, j) + x(i, s) * x(j, s)
            end do
        end do
    end do
    do j = 1, nt                      ! copy to upper triangle + normalize
        do i = j, nt
            c(i, j) = c(i, j) / dble(nt - 1)
            c(j, i) = c(i, j)
        end do
    end do
end subroutine covariance

! Loading pattern = regression of data onto standardized PCs: L = X^T P / (nt-1).
! Result: change at each point (in std units) per 1 std of the index.
subroutine loadings(x, p, nt, ns, k, l)
    implicit none
    integer, intent(in) :: nt, ns, k
    real(8), intent(in) :: x(nt, ns), p(nt, k)
    real(8), intent(out) :: l(ns, k)
    integer :: s, m
    do m = 1, k
        do s = 1, ns
            l(s, m) = dot_product(x(:, s), p(:, m)) / dble(nt - 1)
        end do
    end do
end subroutine loadings
