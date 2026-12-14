program test ! compile using gfortran -g -O0 -Wall -fcheck=all -fmax-errors=1 -std=f2008 rng.o test.f90
    use rng
    implicit none
    real(kind = srk), parameter :: A = 1570, B = 2864, M = 714025 ! rng parameters
    real(kind = srk) :: X = 2007 ! seeds
    integer, parameter :: N = 1000000 ! total number of numbers to generate
    integer :: i, unit = 50
    integer, dimension(:), allocatable :: Xvals
    real(kind = srk), dimension(:), allocatable :: Xvals_N, Xstats ! storage arrays for holding numbers
    real(kind = srk) :: min, max, width ! parameters for binning data
    integer :: label, bins = 100
    integer(kind = srk), dimension(:), allocatable :: uniform, normal ! bins for uniformly- and normally-distributed numbers

    allocate(Xvals(N)) ! holds generated numbers
    allocate(Xvals_N(N)) ! holds normalised numbers
    do i = 1, N ! iterates up to N, generating two numbers to be stored in an array for later
        X = lin_cong(X, A, B, M)
        Xvals(i) = int(X) ! stores numbers in corresponding arrays
        Xvals_N(i) = X/M
    end do

    allocate(Xstats(3)) ! calculates stats of the generated numbers, prints to screen
    Xstats = stats(Xvals_N)
    print*, "Linear-congruential Algorithm:"
    print*, "Mean: ", Xstats(1)
    print*, "Variance: ", Xstats(2)
    print*, "Standard Error: ", Xstats(3)

    min = Xstats(1) - 3.0_srk*sqrt(Xstats(2)) ! minimum, within 3 deviations of the mean
    max = Xstats(1) + 3.0_srk*sqrt(Xstats(2)) ! maximum, within same deviations of mean
    width = (max - min)/real(bins, kind = srk) ! bin width

    allocate(uniform(N))
    uniform = 0
    do i = 1, N
        label = int((Xvals_N(i) - min)/width) + 1 ! bins values, incrementing the bin counter by 1
        if ((label >= 1) .and. (label <= bins)) then
            uniform(label) = uniform(label) + 1 ! whenever a value falls into the corresponding bin
        end if
    end do

    open(unit, file = 'uniform_distribution.txt', status = 'replace', position = 'rewind', action = 'write')
    do i = 0, bins - 1 ! writes binned data to a .txt file
        write(unit, fmt = *) (min + (i - 0.5_srk)*width), ", ", uniform(i + 1)/(real(N, kind = srk)*width)
    end do
    close(unit)

    open(unit, file = 'uniform_correlation.txt', status = 'replace', position = 'rewind', action = 'write')
    do i = 1, N - 1
        write(unit, fmt = *) Xvals(i), ", ", Xvals(i + 1) ! writes a pair of numbers together for a first-return plot
    end do

    Xvals_N = box_muller(Xvals_N, N, Xstats(1), sqrt(Xstats(2))) ! uses the box-muller method to generate numbers
    Xstats = stats(Xvals_N) ! calculates stats, prints to screen
    print*, " "
    print*, "Box-Muller Algorithm:"
    print*, "Mean: ", Xstats(1)
    print*, "Variance: ", Xstats(2)
    print*, "Standard Error: ", Xstats(3)

    min = Xstats(1) - 3.0_srk*sqrt(Xstats(2)) ! same process for binning below, but for the box-muller numbers
    max = Xstats(1) + 3.0_srk*sqrt(Xstats(2))
    width = (max - min)/real(bins, kind = srk)

    allocate(normal(N))
    normal = 0
    do i = 1, N
        label = int((Xvals(i) - min)/width) + 1
        if ((label >= 1) .and. (label <= bins)) then
            normal(label) = normal(label) + 1
        end if
    end do

    open(unit, file = 'normal_distribution.txt', status = 'replace', position = 'rewind', action = 'write')
    do i = 0, bins - 1
        write(unit, fmt = *) (min + (i - 0.5_srk)*width), ", ", normal(i + 1)/(real(N, kind = srk)*width)
    end do
    close(unit)
end program