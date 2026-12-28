! Optimal error d_n(1/2)^2 (Subsection 4.3 of the paper) for 2 <= n <= nmax from exact Gram
! data in closed form, and s_n(1/2) from the same Gram matrix, as a check of riemann_traj.
!
! With rho_k(x) = {1/(kx)} on (0, inf), Vasyunin's formula gives, for gcd(h,k) = 1,
!
!     <rho_h, rho_k> = (log(2 pi) - gamma)/2 (1/h + 1/k) + (k-h)/(2hk) log(h/k)
!                      - pi/(2hk) (V(h,k) + V(k,h)),
!     V(h,k) = sum_{m=1}^{k-1} {mh/k} cot(pi m/k),
!
! and <rho_{gh}, rho_{gk}> = <rho_h, rho_k>/g.  Since G_k corresponds to -(rho_k - rho_1/k),
!     <G_j, G_k>_{1/2} = <rho_j - rho_1/j, rho_k - rho_1/k>,   <E, G_k>_{1/2} = -log(k)/k.
! No quadrature is involved.  The cost is O(nmax^3), against O(nmax^4) in riemann_gram_exact.
!
! Checks: (1) the Gram entries against the period sums of riemann_gram_exact;
! (2) for the n in n_check, the optimal coefficients c are inserted in the series of
! Proposition 4.1, sum_m |1 + sum_k c_k (m mod k)/k|^2 / (m(m+1)), which does not use the
! Gram matrix; the terms m <= M alone are printed as well as the sum with the mean-value tail.
! The unconstrained distance of BBLS (span of rho_1, ..., rho_n) is also computed.
!
! Usage:  ./riemann_vasyunin [file.nml]     (namelist &params)

program riemann_vasyunin
    use riemann_lib
    use, intrinsic :: iso_fortran_env, only: int64
    !$ use omp_lib, only: omp_set_num_threads
    implicit none

    external :: dpotrf, dtrsv

    real(dp), parameter :: gam = 0.57721566490153286061_dp

    integer        :: nmax, nthreads, n_check(8)
    integer(int64) :: M
    character(len=256) :: out_file, nml_file
    namelist /params/ nmax, nthreads, n_check, M, out_file

    real(dp), allocatable :: V(:,:), R(:,:), A(:,:), d2(:), dbbls(:), y(:), c(:), sg(:)
    integer,  allocatable :: mu(:), spf(:)
    integer  :: j, k, n, u, i, nok, nokb
    integer(int64) :: clock0, clock1, rate
    real(dp) :: err, ex, head, tail, acc
    character(len=:), allocatable :: line

    nmax     = 5120
    nthreads = 20
    n_check  = [640, 1280, 2560, 5120, 0, 0, 0, 0]
    M        = 1000000000_int64
    out_file = "dn_vasyunin.txt"

    if (command_argument_count() >= 1) then
        call get_command_argument(1, nml_file)
        open(newunit=u, file=trim(nml_file), status="old", action="read")
        read(u, nml=params)
        close(u)
    end if
    !$ if (nthreads > 0) call omp_set_num_threads(nthreads)
    call system_clock(clock0, rate)

    ! ---- R(h,k) = <rho_h, rho_k>, h <= k ----
    allocate(V(0:nmax-1, nmax), R(nmax, nmax))
    call cotangent_sums(nmax, V)
    R = 0.0_dp
    !$omp parallel do schedule(dynamic, 16) private(j)
    do k = 1, nmax
        do j = 1, k
            R(j, k) = rho_product(j, k)
        end do
    end do
    !$omp end parallel do
    deallocate(V)

    ! ---- constrained problem: basis rho_k - rho_1/k, k = 2..nmax (that of the paper) ----
    allocate(A(nmax - 1, nmax - 1), y(nmax - 1), d2(nmax))
    A = 0.0_dp
    !$omp parallel do schedule(dynamic, 16) private(j)
    do k = 2, nmax
        do j = 2, k
            A(j-1, k-1) = R(j, k) - R(1, k) / real(j, dp) - R(1, j) / real(k, dp) &
                        + R(1, 1) / (real(j, dp) * real(k, dp))
        end do
    end do
    !$omp end parallel do

    err = 0.0_dp
    do k = 2, min(nmax, 60)
        do j = 2, k
            ex  = period_sum(j, k) / (real(j, dp) * real(k, dp))
            err = max(err, abs(A(j-1, k-1) / ex - 1.0_dp))
        end do
    end do
    print '(a,es9.2)', "Gram entries, closed formula vs period sums (j,k <= 60): max rel. diff ", err

    y = [(-log(real(k, dp)) / real(k, dp), k = 2, nmax)]

    ! ---- s_n(1/2) = mu^T A mu - 2 mu^T b + 1 from the same Gram matrix ----
    allocate(mu(nmax), spf(nmax), sg(nmax))
    call sieve(nmax, mu, spf)
    sg(1) = 1.0_dp
    do n = 2, nmax
        sg(n) = sg(n - 1)
        if (mu(n) /= 0) then
            acc = real(mu(n), dp) * A(n - 1, n - 1)
            do k = 2, n - 1
                if (mu(k) /= 0) acc = acc + 2.0_dp * real(mu(k), dp) * A(k - 1, n - 1)
            end do
            sg(n) = sg(n) + real(mu(n), dp) * acc - 2.0_dp * real(mu(n), dp) * y(n - 1)
        end if
    end do

    call distances(nmax - 1, A, y, d2(2:nmax), nok)
    d2(1) = 1.0_dp
    print '(a,i0)', "constrained problem:   Cholesky stable up to n = ", nok + 1

    ! ---- check of the optimal coefficients in the series of Proposition 4.1 ----
    do i = 1, size(n_check)
        n = n_check(i)
        if (n < 2 .or. n > nok + 1) cycle
        allocate(c(n))
        c(1) = 0.0_dp
        c(2:n) = y(1:n-1)
        call dtrsv("U", "N", "N", n - 1, A, nmax - 1, c(2:n), 1)
        call series(n, c, M, head, tail)
        print '(a,i5,3(a,es20.13))', "n = ", n, "  Gram ", d2(n), "  series ", head + tail, &
            "  terms m <= M ", head
        deallocate(c)
    end do
    deallocate(A, y)

    ! ---- unconstrained problem of BBLS: basis rho_1, ..., rho_nmax ----
    allocate(y(nmax), dbbls(nmax))
    y = [((log(real(k, dp)) + 1.0_dp - gam) / real(k, dp), k = 1, nmax)]
    call distances(nmax, R, y, dbbls, nokb)
    print '(a,i0)', "unconstrained problem: Cholesky stable up to n = ", nokb

    call system_clock(clock1)
    open(newunit=u, file=trim(out_file), status="replace", action="write")
    write(u, '(a)') "# d_n(1/2)^2 and s_n(1/2) from Vasyunin's closed formulas (no quadrature)"
    write(u, '(a,i0,a,f10.2,a)') "# nmax = ", nmax, ", wall time = ", &
        real(clock1 - clock0, dp) / real(rate, dp), " s"
    write(u, '(a)') "# n d_n^2 s_n d_n^2(BBLS, unconstrained)"
    do n = 2, min(nok + 1, nokb)
        line = inum(n) // " " // num(d2(n), '(es23.15)') // " " // num(sg(n), '(es23.15)') &
            // " " // num(dbbls(n), '(es23.15)')
        write(u, '(a)') line
    end do
    close(u)
    print '(a,f8.2,a,a)', "wall time ", real(clock1 - clock0, dp) / real(rate, dp), " s  ->  ", &
        trim(out_file)

contains

    ! V(h,k) = sum_{m=1}^{k-1} {mh/k} cot(pi m/k), 0 <= h < k; the terms m and k-m are paired
    subroutine cotangent_sums(nmax, V)
        integer,  intent(in)  :: nmax
        real(dp), intent(out) :: V(0:nmax-1, nmax)

        integer  :: h, k, m, rem
        real(dp) :: acc
        real(dp), allocatable :: ct(:)

        V = 0.0_dp
        !$omp parallel private(h, m, rem, acc, ct)
        allocate(ct(nmax))
        !$omp do schedule(dynamic, 8)
        do k = 3, nmax
            do m = 1, (k - 1) / 2
                ct(m) = 1.0_dp / tan(pi * real(m, dp) / real(k, dp))
            end do
            do h = 1, k - 1
                rem = 0
                acc = 0.0_dp
                do m = 1, (k - 1) / 2
                    rem = rem + h
                    if (rem >= k) rem = rem - k
                    if (rem /= 0) acc = acc + real(2 * rem - k, dp) * ct(m)
                end do
                V(h, k) = acc / real(k, dp)
            end do
        end do
        !$omp end do
        deallocate(ct)
        !$omp end parallel
    end subroutine cotangent_sums

    ! <rho_j, rho_k> in L^2(0, inf)
    real(dp) function rho_product(j, k) result(p)
        integer, intent(in) :: j, k

        integer  :: g, h, l
        real(dp) :: rh, rl

        g  = igcd(j, k)
        h  = j / g
        l  = k / g
        rh = real(h, dp)
        rl = real(l, dp)
        p = 0.5_dp * (log(2.0_dp * pi) - gam) * (1.0_dp / rh + 1.0_dp / rl) &
          + (rl - rh) / (2.0_dp * rh * rl) * log(rh / rl) &
          - pi / (2.0_dp * rh * rl) * (V(mod(h, l), l) + V(mod(l, h), h))
        p = p / real(g, dp)
    end function rho_product

    integer function igcd(j, k) result(a)
        integer, intent(in) :: j, k
        integer :: b, t

        a = j
        b = k
        do while (b /= 0)
            t = mod(a, b)
            a = b
            b = t
        end do
    end function igcd

    ! Cholesky A = U^T U (in place), y <- U^{-T} y, d2(i) = 1 - sum_{l<=i} y_l^2
    subroutine distances(nk, A, y, d2, nok)
        integer,  intent(in)    :: nk
        real(dp), intent(inout) :: A(nk, nk), y(nk)
        real(dp), intent(out)   :: d2(nk)
        integer,  intent(out)   :: nok

        integer  :: i, info
        real(dp) :: acc

        call dpotrf("U", nk, A, nk, info)
        nok = nk
        if (info > 0) nok = info - 1
        call dtrsv("U", "T", "N", nok, A, nk, y, 1)
        d2  = 0.0_dp
        acc = 1.0_dp
        do i = 1, nok
            acc   = acc - y(i)**2
            d2(i) = acc
        end do
    end subroutine distances

    ! sum_m Q(m)^2/(m(m+1)), Q(m) = 1 + sum_{k=2}^n c_k (m mod k)/k, from
    ! Q(m) = Q(m-1) + sum_k c_k/k - sum_{k | m} c_k; tail m > M with the mean of Q^2
    subroutine series(n, c, M, head, tail)
        integer,        intent(in)  :: n
        real(dp),       intent(in)  :: c(n)
        integer(int64), intent(in)  :: M
        real(dp),       intent(out) :: head, tail

        integer, parameter :: tile = 65536
        integer(int64) :: it, m0, mm
        integer  :: k, i, len, d
        real(dp) :: slope, q, acc, mean, s, j2(n), delta(tile)

        slope = 0.0_dp
        do k = 2, n
            slope = slope + c(k) / real(k, dp)
        end do

        head = 0.0_dp
        !$omp parallel do schedule(static) private(m0, len, q, k, mm, i, acc, delta) reduction(+:head)
        do it = 0, (M - 1) / tile
            m0  = it * tile                         ! the tile holds m0+1, ..., m0+len
            len = int(min(int(tile, int64), M - m0))
            q = 1.0_dp
            do k = 2, n
                q = q + c(k) * real(mod(m0, int(k, int64)), dp) / real(k, dp)
            end do
            delta = slope
            do k = 2, n
                do i = k - int(mod(m0, int(k, int64))), len, k
                    delta(i) = delta(i) - c(k)
                end do
            end do
            acc = 0.0_dp
            do i = 1, len
                q   = q + delta(i)
                mm  = m0 + i
                acc = acc + q * q / (real(mm, dp) * real(mm + 1, dp))
            end do
            head = head + acc
        end do
        !$omp end parallel do

        ! mean of Q^2 over a period, with Jordan's totient J_2
        j2 = [(real(k, dp)**2, k = 1, n)]
        do d = 1, n
            do k = 2 * d, n, d
                j2(k) = j2(k) - j2(d)
            end do
        end do
        mean = 1.0_dp
        do k = 2, n
            mean = mean + c(k) * real(k - 1, dp) / (2.0_dp * real(k, dp))
        end do
        mean = mean**2
        do d = 2, n
            s = 0.0_dp
            do k = d, n, d
                s = s + c(k) / real(k, dp)
            end do
            mean = mean + j2(d) * s**2 / 12.0_dp
        end do
        tail = mean / real(M + 1, dp)
    end subroutine series

    ! sum_{m>=1} (m mod j)(m mod k)/(m(m+1)) over one period (as in riemann_gram_exact)
    real(dp) function period_sum(j, k) result(ssum)
        integer, intent(in) :: j, k

        integer  :: L, r
        real(dp) :: psi0, psi1, rL

        L  = (j / igcd(j, k)) * k
        rL = real(L, dp)
        ssum = 0.0_dp
        psi0 = digamma(1.0_dp / rL)
        do r = 1, L - 1
            psi1 = digamma(real(r + 1, dp) / rL)
            ssum = ssum + real(mod(r, j), dp) * real(mod(r, k), dp) * (psi1 - psi0)
            psi0 = psi1
        end do
        ssum = ssum / rL
    end function period_sum

end program riemann_vasyunin
