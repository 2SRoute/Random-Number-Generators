program test ! compile with gfortran -g -O0 -Wall -fcheck=all -fmax-errors=1 -std=f2008 rng.o test2.f90
    use rng
    implicit none
    real(kind = srk), parameter :: A = 1570, B = 2864, C = 7069, M = 2**32 - 1
    real(kind = srk) :: X = 2007
    integer, parameter :: N = 1000000
    integer :: i, unit = 50, label, bins = 100
    real(kind = srk), dimension(:), allocatable :: Xvals, Xstats, uniform
    real(kind = srk) :: min, max, width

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

    min = Xstats(1) - 3.0_srk*Xstats(2)
    max = Xstats(1) + 3.0_srk*Xstats(2)
    width = (max - min)/real(bins, kind = srk)

    allocate(uniform(bins))
    uniform = 0
    do i = 1, N
        label = int((Xvals(i) - min)/width) + 1
        if ((label >= 1) .and. (label <= bins)) then
            uniform(label) = uniform(label) + 1
        end if
    end do

    open(unit, file = 'uniform_distribution.txt', status = 'replace', position = 'rewind', action = 'write')
    do i = 0, bins - 1
        write(unit, fmt = *) (min + (i - 0.5_srk)*width), ", ", uniform(i + 1)/(real(N, kind = srk)*width)
    end do
    close(unit)

    open(unit, file = 'uniform_correlation.txt', status = 'replace', position = 'rewind', action = 'write')
    do i = 1, N - 1
        write(unit, fmt = *) Xvals(i), ", ", Xvals(i + 1)
    end do
    close(unit)
end program