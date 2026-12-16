! Aula 8.2 - gradiente conjugado pre-condicionado (PCG) nas MME da Aula 5.3
! A matriz so aparece no produto M p (IJA com linhas inteiras); pre-condicionador = diagonal.
! uso: ./pcg          (pre-condicionador diagonal)
!      ./pcg sem      (gradiente conjugado puro)
program pcg
  implicit none
  integer, parameter :: r8 = selected_real_kind(15)
  real(r8), allocatable :: m(:,:), b(:), a(:), precond(:), x(:), r(:), z(:), p(:), q(:)
  integer, allocatable :: ia(:), ja(:)
  real(r8) :: alfa, beta, rz, rz_novo, normb, relres
  integer :: n, i, j, k, rodada, nnz
  character(len=10) :: arg
  call get_command_argument(1, arg)
  call montar_mme(m, b); n = size(b)
  nnz = count(m /= 0)
  allocate(ia(n + 1), ja(nnz), a(nnz), precond(n), x(n), r(n), z(n), p(n), q(n))
  k = 0; ia(1) = 1
  do i = 1, n
     do j = 1, n
        if (m(i, j) /= 0) then
           k = k + 1; ja(k) = j; a(k) = m(i, j)
        end if
     end do
     ia(i + 1) = k + 1
  end do
  do i = 1, n                                    ! pre-condicionador: 1 / diagonal
     precond(i) = 1 / m(i, i)
  end do
  if (arg == 'sem') precond = 1
  x = 0; r = b; normb = sqrt(sum(b**2))          ! x = 0  ->  r = b - M x = b
  z = precond * r; p = z; rz = dot_product(r, z)
  print '(a)', 'rodada     alfa      beta   |r|/|b|        h1       h2       a1'
  do rodada = 1, 2 * n
     call produto(p, q)                          ! q = M p: o unico uso da matriz
     alfa = rz / dot_product(p, q)               ! passo ao longo de p
     x = x + alfa * p
     r = r - alfa * q
     relres = sqrt(sum(r**2)) / normb
     if (relres < 1e-10_r8) then
        print '(i4,f10.4,a10,a10,3f9.3)', rodada, alfa, '-', '< 1E-10', x(1), x(2), x(3)
        exit
     end if
     z = precond * r
     rz_novo = dot_product(r, z)
     beta = rz_novo / rz; rz = rz_novo           ! quanto da direcao anterior manter
     p = z + beta * p
     print '(i4,2f10.4,es10.2,3f9.3)', rodada, alfa, beta, relres, x(1), x(2), x(3)
  end do
  print '(a,i3,a)', 'convergiu em ', rodada, ' rodadas'
  print '(a)', 'solucao:'
  print '(8f8.2)', x
contains
  subroutine produto(v, w)                       ! w = M v percorrendo IJA
    real(r8), intent(in) :: v(:)
    real(r8), intent(out) :: w(:)
    integer :: i, k
    do i = 1, n
       w(i) = 0
       do k = ia(i), ia(i + 1) - 1
          w(i) = w(i) + a(k) * v(ja(k))
       end do
    end do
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
end program pcg
