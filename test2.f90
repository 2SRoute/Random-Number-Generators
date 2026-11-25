program test ! compile with gfortran -g -O0 -Wall -fcheck=all -fmax-errors=1 -std=f2008 rng.o test2.f90
    use rng
    implicit none
    real(kind = srk), parameter :: A = 1570, B = 2864, C = 7069, M = 2**32 - 1
    real(kind = srk) :: X = 2007
    integer, parameter :: N = 10000
    integer :: i
    real(kind = srk), dimension(:), allocatable :: Xvals, Xstats

    allocate(Xvals(N))
    do i = 1, N
        X = quad_cong(X, A, B, C, M)
        Xvals(i) = X/M
    end do

    allocate(Xstats(3))
    Xstats = stats(Xvals, N)

    print*, "Mean: ", Xstats(1)
    print*, "Variance: ", Xstats(2)
    print*, "Standard Error: ", Xstats(3)
end program