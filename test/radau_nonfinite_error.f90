program radau_nonfinite_error
    use, intrinsic :: iso_fortran_env, only: real64, error_unit
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite, ieee_quiet_nan, ieee_positive_inf, ieee_value
    implicit none

    real(real64), parameter :: zero = 0.0_real64, quarter = 0.25_real64, two = 2.0_real64
    real(real64), parameter :: floor = 1.0e-10_real64, rejection = huge(zero)
    real(real64) :: nan, inf
    integer :: estimator
    logical :: failed

    nan = ieee_value(zero, ieee_quiet_nan)
    inf = ieee_value(zero, ieee_positive_inf)
    failed = .false.
    do estimator = 1, 2
        call check('primary floor', zero, nan, .true., .false., floor, 0)
        call check('primary finite rejection', two, nan, .false., .false., two, 0)
        call check('start-point NaN', nan, quarter, .true., .false., floor, 0)
        call check('start-point and stage NaN', nan, quarter, .true., .false., rejection, 0, nan)
        call check('start-point NaN, infinite stage', nan, quarter, .true., .false., rejection, 0, inf)
        call check('primary NaN', two, quarter, .true., .false., rejection, 0, nan)
        call check('primary infinity', inf, quarter, .false., .true., rejection, 0)
        call check('retry NaN', two, nan, .true., .false., rejection, 1)
        call check('retry infinity', two, inf, .false., .true., rejection, 1)
        call check('retry finite', two, quarter, .false., .true., quarter, 1)
        call check('retry floor', two, zero, .true., .false., floor, 1)
    end do
    if (failed) stop 1
    print '(a,i0,a)', 'ESTRAD and ESTRAV passed (', bit_size(0), '-bit default integers)'

contains

    subroutine check(label, initial_rhs, retry_value, first, reject, expected, expected_calls, stage)
        character(*), intent(in) :: label
        real(real64), intent(in) :: initial_rhs, retry_value, expected
        logical, intent(in) :: first, reject
        integer, intent(in) :: expected_calls
        real(real64), intent(in), optional :: stage
        integer, parameter :: n = 1, ns = 5, nns = n * ns
        real(real64), parameter :: one = 1.0_real64
        real(real64) :: fjac(n,n), fmas(n,n), e1(n,n), y0(n), y(n), dd(ns), zz(n,ns), ff(nns)
        real(real64) :: cont(nns+n), scal(n), rpar(1), err
        integer :: ip1(n), iphes(n), ipar(1), nfcn
        character(len=6) :: name
        external :: estrad, estrav, retry_rhs

        ! IJOB=1 uses a full Jacobian and an identity mass matrix. E1 is the factored 1-by-1 identity.
        fjac = zero
        fmas = one
        e1 = one
        ip1 = 1
        iphes = 0
        ipar = 0
        y = zero
        y0 = initial_rhs
        dd = one
        zz = zero
        ! Only the last stage, so that every stage array has to be inspected.
        if (present(stage)) zz(n, merge(3, ns, estimator == 1)) = stage
        scal = one
        rpar = retry_value
        nfcn = 0
        err = -one

        if (estimator == 1) then
            name = 'ESTRAD'
            call estrad(n, fjac, n, 0, 0, fmas, n, 0, 0, one, dd(1), dd(2), dd(3), &
                        retry_rhs, nfcn, y0, y, 1, zero, 0, n, n, e1, n, zz(:,1), zz(:,2), zz(:,3), &
                        cont, ff(1:n), ff(n+1:2*n), ip1, iphes, scal, err, first, reject, one, rpar, ipar)
        else
            name = 'ESTRAV'
            call estrav(n, fjac, n, 0, 0, fmas, n, 0, 0, one, dd, retry_rhs, nfcn, y0, y, 1, zero, &
                        0, n, n, ns, nns, e1, n, zz, cont, ff, ip1, iphes, scal, err, first, reject, one, rpar, ipar)
        end if

        if (.not. ieee_is_finite(err) .or. err /= expected .or. nfcn /= expected_calls) then
            write(error_unit, '(2a,2(a,es24.16e3),2(a,i0))') name // ' ', label, &
                ' ERR=', err, ' expected=', expected, ' NFCN=', nfcn, ' expected=', expected_calls
            failed = .true.
        end if
    end subroutine check
end program radau_nonfinite_error

subroutine retry_rhs(n, x, y, f, rpar, ipar)
    use, intrinsic :: iso_fortran_env, only: real64
    implicit none
    integer, intent(in) :: n, ipar(1)
    real(real64), intent(in) :: x, y(n), rpar(1)
    real(real64), intent(out) :: f(n)

    f = rpar(1)
end subroutine retry_rhs
