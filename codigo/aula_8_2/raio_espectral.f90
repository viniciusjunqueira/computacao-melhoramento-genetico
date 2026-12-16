! Aula 8.2 - matriz de iteracao, raio espectral e omega otimo para as MME da Aula 5.3
! Jacobi: T = -D^-1 (L + U);  SOR(omega): T = (D + omega L)^-1 ((1 - omega) D - omega U)
! (omega = 1 e Gauss-Seidel). Autovalores pela LAPACK (dgeev).
! LIGAR: -llapack -lblas
program raio_espectral
  implicit none
  integer, parameter :: r8 = selected_real_kind(15)
  real(r8), allocatable :: m(:,:), b(:)
  real(r8) :: t(8, 8), wr(8), wi(8), rho_j, rho_gs, rho, omega, ordem(8), x(8), velho(8)
  real(r8) :: crit, crit_ant, taxa
  integer :: n, i, j, k, rodada
  call montar_mme(m, b); n = size(b)
  ! ---- Jacobi
  do i = 1, n
     do j = 1, n
        t(i, j) = 0
        if (j /= i) t(i, j) = -m(i, j) / m(i, i)
     end do
  end do
  call autovalores(t, wr, wi)
  ordem = sqrt(wr**2 + wi**2); rho_j = maxval(ordem)
  print '(a)', 'autovalores da matriz de iteracao de Jacobi (do maior ao menor modulo):'
  do k = 1, n
     i = maxloc(ordem, 1); print '(f9.4)', wr(i); ordem(i) = -1
  end do
  print '(a,f7.4)', 'raio espectral de Jacobi:        ', rho_j
  call matriz_sor(1.0_r8, t); call autovalores(t, wr, wi)
  rho_gs = maxval(sqrt(wr**2 + wi**2))
  print '(a,f7.4)', 'raio espectral de Gauss-Seidel:  ', rho_gs
  print '(a)', ''
  print '(a)', ' omega    raio   rodadas por digito'
  do k = 0, 9
     omega = 1 + 0.1_r8 * k
     call matriz_sor(omega, t); call autovalores(t, wr, wi)
     rho = maxval(sqrt(wr**2 + wi**2))
     print '(f6.1,f8.4,f12.1)', omega, rho, -1 / log10(rho)
  end do
  print '(a)', ''
  print '(a,f6.3)', 'omega otimo pela teoria, 2/(1 + raiz(1 - rho_J^2)):', 2 / (1 + sqrt(1 - rho_j**2))
  ! ---- taxa observada: rodar Gauss-Seidel e medir quanto a mudanca encolhe por rodada
  x = 0; crit_ant = 0; taxa = 0
  do rodada = 1, 18
     velho = x
     do i = 1, n
        x(i) = (b(i) - dot_product(m(i, :), x) + m(i, i) * x(i)) / m(i, i)
     end do
     crit = sqrt(sum((x - velho)**2))
     if (rodada > 1) taxa = crit / crit_ant
     crit_ant = crit
  end do
  print '(a,f6.3)', 'taxa observada em Gauss-Seidel (rodada 18):        ', taxa
  print '(a,f6.3)', 'omega estimado com rho_J^2 ~ taxa:                 ', 2 / (1 + sqrt(1 - taxa))
contains
  subroutine matriz_sor(omega, t)
    real(r8), intent(in) :: omega
    real(r8), intent(out) :: t(:,:)
    real(r8) :: dir(8, 8)
    integer :: i, j, c
    do i = 1, n                                   ! lado direito: (1 - omega) D - omega U
       do j = 1, n
          dir(i, j) = 0
          if (j == i) dir(i, j) = (1 - omega) * m(i, i)
          if (j > i) dir(i, j) = -omega * m(i, j)
       end do
    end do
    do c = 1, n                                   ! (D + omega L) t = dir, substituicao para frente
       do i = 1, n
          t(i, c) = (dir(i, c) - omega * dot_product(m(i, 1:i-1), t(1:i-1, c))) / m(i, i)
       end do
    end do
  end subroutine
  subroutine autovalores(t, wr, wi)
    real(r8), intent(in) :: t(:,:)
    real(r8), intent(out) :: wr(:), wi(:)
    real(r8) :: a(8, 8), vl(1, 1), vr(1, 1), work(64)
    integer :: info
    a = t
    call dgeev('N', 'N', n, a, n, wr, wi, vl, 1, vr, 1, work, 64, info)
  end subroutine
  subroutine montar_mme(m, b)       ! MME do modelo animal (Aulas 5.3 e 6.1), alfa = 3
    real(r8), allocatable, intent(out) :: m(:,:), b(:)
    integer :: animal, reb, sexo, status, pai(6), mae(6), k
    real(r8) :: y
    allocate(m(8, 8), b(8)); m = 0; b = 0
    open(10, file='pesos.txt', status='old')
    do
       read(10, *, iostat=status) animal, reb, sexo, y
       if (status /= 0) exit
       k = 2 + animal
       m(reb, reb) = m(reb, reb) + 1; m(reb, k) = m(reb, k) + 1
       m(k, reb) = m(k, reb) + 1;     m(k, k) = m(k, k) + 1
       b(reb) = b(reb) + y;           b(k) = b(k) + y
    end do
    close(10)
    open(10, file='pedigree.txt', status='old')
    do k = 1, 6
       read(10, *) animal, pai(k), mae(k)
    end do
    close(10)
    do k = 1, 6
       call pacote(m, k, pai(k), mae(k))
    end do
  end subroutine
  subroutine pacote(m, i, p, q)
    real(r8), intent(inout) :: m(:,:)
    integer, intent(in) :: i, p, q
    integer :: ind(3), c, k1, k2
    real(r8) :: v(3), d
    c = 1; ind(1) = 2 + i; v(1) = 1; d = 1
    if (p > 0) then; c = c + 1; ind(c) = 2 + p; v(c) = -0.5_r8; d = d - 0.25_r8; end if
    if (q > 0) then; c = c + 1; ind(c) = 2 + q; v(c) = -0.5_r8; d = d - 0.25_r8; end if
    do k1 = 1, c
       do k2 = 1, c
          m(ind(k1), ind(k2)) = m(ind(k1), ind(k2)) + 3 / d * v(k1) * v(k2)
       end do
    end do
  end subroutine
end program raio_espectral
