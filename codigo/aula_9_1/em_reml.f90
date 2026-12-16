! Aula 9.1 - EM-REML no modelo animal da Aula 5.3 (2 rebanhos, 6 animais)
!   sa2 <- [a'A^-1 a + se2 tr(A^-1 Caa)] / q
!   se2 <- [y'y - s'b] / (n - posto(X))
! A inversa das MME (para tr(A^-1 Caa)) e o log|C| vem da fatoracao de Cholesky (LAPACK).
! uso: ./em_reml [rodadas]         (padrao: 200)
! LIGAR: -llapack -lblas
program em_reml
  implicit none
  integer, parameter :: r8 = selected_real_kind(15), nreb = 2, q = 6, neq = 8
  real(r8) :: ainv(q, q), c(neq, neq), cinv(neq, neq), b(neq), s(neq), y(q), yy
  real(r8) :: sa2, se2, sa2n, se2n, logdet_a, logl, tr
  integer :: n, rodada, total, i, reb(q), pai(q), mae(q), k
  character(len=10) :: arg
  total = 200
  if (command_argument_count() > 0) then
     call get_command_argument(1, arg); read(arg, *) total
  end if
  open(10, file='pesos.txt', status='old')
  do k = 1, q
     read(10, *) i, reb(k), i, y(k)
  end do
  close(10)
  open(10, file='pedigree.txt', status='old')
  do k = 1, q
     read(10, *) i, pai(k), mae(k)
  end do
  close(10)
  n = q; yy = sum(y**2)
  ainv = 0
  do k = 1, q
     call pacote(k, pai(k), mae(k))
  end do
  logdet_a = -logdet(ainv, q)                       ! log|A| = -log|A^-1|
  sa2 = 100; se2 = 300
  print '(a)', 'rodada      sa2       se2     h2    logL(REML)'
  print '(i5,2f10.2,f7.3)', 0, sa2, se2, sa2 / (sa2 + se2)
  do rodada = 1, total
     call mme(se2 / sa2)                            ! remontar com alfa = se2 / sa2
     s = b; cinv = c
     call resolver(cinv, s)                         ! s = C^-1 b  e  cinv = C^-1
     logl = log_veross(sa2, se2)
     tr = sum(ainv * cinv(nreb+1:, nreb+1:))        ! tr(A^-1 Caa) (ambas simetricas)
     sa2n = (dot_product(s(nreb+1:), matmul(ainv, s(nreb+1:))) + se2 * tr) / q
     se2n = (yy - dot_product(s, b)) / (n - nreb)
     if (rodada <= 3 .or. any(rodada == [10, 20, 50, 100, 200, 500, 1000])) &
        print '(i5,2f10.2,f7.3,f12.4)', rodada, sa2n, se2n, sa2n / (sa2n + se2n), logl
     sa2 = sa2n; se2 = se2n
  end do
  print '(a)', '(logL calculada com as variancias do inicio da rodada)'
contains
  subroutine pacote(i, p, m)
    integer, intent(in) :: i, p, m
    integer :: ind(3), cc, k1, k2
    real(r8) :: v(3), d
    cc = 1; ind(1) = i; v(1) = 1; d = 1
    if (p > 0) then; cc = cc + 1; ind(cc) = p; v(cc) = -0.5_r8; d = d - 0.25_r8; end if
    if (m > 0) then; cc = cc + 1; ind(cc) = m; v(cc) = -0.5_r8; d = d - 0.25_r8; end if
    do k1 = 1, cc
       do k2 = 1, cc
          ainv(ind(k1), ind(k2)) = ainv(ind(k1), ind(k2)) + v(k1) * v(k2) / d
       end do
    end do
  end subroutine
  subroutine mme(alfa)
    real(r8), intent(in) :: alfa
    integer :: k
    c = 0; b = 0
    do k = 1, q
       c(reb(k), reb(k)) = c(reb(k), reb(k)) + 1; c(reb(k), nreb + k) = 1
       c(nreb + k, reb(k)) = 1; c(nreb + k, nreb + k) = 1
       b(reb(k)) = b(reb(k)) + y(k); b(nreb + k) = y(k)
    end do
    c(nreb+1:, nreb+1:) = c(nreb+1:, nreb+1:) + alfa * ainv
  end subroutine
  subroutine resolver(a, x)                         ! a <- a^-1, x <- a^-1 x
    real(r8), intent(inout) :: a(:,:), x(:)
    integer :: info
    call dpotrf('L', neq, a, neq, info)
    call dpotrs('L', neq, 1, a, neq, x, neq, info)
    call dpotri('L', neq, a, neq, info)
    do i = 1, neq                                   ! completar o triangulo superior
       a(i, i+1:) = a(i+1:, i)
    end do
  end subroutine
  real(r8) function logdet(m, k)                    ! log|M| pela diagonal de Cholesky
    integer, intent(in) :: k
    real(r8), intent(in) :: m(k, k)
    real(r8) :: f(k, k)
    integer :: info, j
    f = m
    call dpotrf('L', k, f, k, info)
    logdet = 0
    do j = 1, k
       logdet = logdet + 2 * log(f(j, j))
    end do
  end function
  real(r8) function log_veross(sa2, se2)            ! logL REML (sem a constante)
    real(r8), intent(in) :: sa2, se2
    real(r8) :: ldc
    ldc = logdet(c, neq) - neq * log(se2)           ! |C| com R^-1 = I/se2
    log_veross = -0.5_r8 * (n * log(se2) + q * log(sa2) + logdet_a + ldc + (yy - dot_product(s, b)) / se2)
  end function
end program em_reml
