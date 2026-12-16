! Aula 7.2 - resposta do exercicio 7.1: fatoracao LDL' das MME e comparacao com Cholesky
! L com uns na diagonal, D diagonal; L de Cholesky = L * sqrt(D)
! uso: ./ldl
program ldl
  implicit none
  integer, parameter :: r8 = selected_real_kind(15)
  real(r8), allocatable :: m(:,:), b(:), l(:,:), d(:), z(:), x(:)
  integer :: n, i, j, k
  call montar_mme(m, b); n = size(b)
  allocate(l(n, n), d(n), z(n), x(n)); l = 0
  do j = 1, n
     d(j) = m(j, j) - sum(l(j, 1:j-1)**2 * d(1:j-1))
     l(j, j) = 1
     do i = j + 1, n
        l(i, j) = (m(i, j) - sum(l(i, 1:j-1) * l(j, 1:j-1) * d(1:j-1))) / d(j)
     end do
  end do
  do i = 1, n                                   ! L z = b
     z(i) = b(i) - sum(l(i, 1:i-1) * z(1:i-1))
  end do
  z = z / d                                     ! D
  do i = n, 1, -1                               ! L' x = z
     x(i) = z(i) - sum(l(i+1:n, i) * x(i+1:n))
  end do
  print '(a)', 'D (pivos):'
  print '(8f8.4)', d
  print '(a)', 'sqrt(D) = diagonal de L de Cholesky:'
  print '(8f8.4)', sqrt(d)
  print '(a)', 'x ='
  print '(8f8.2)', x
  print '(a,f9.4)', 'log |M| = soma de log(d):', sum(log(d))
  print '(a,i3)', 'nao nulos em L (abaixo da diagonal):', count(abs([((l(i, k), i = k + 1, n), k = 1, n)]) > 1e-12_r8)
contains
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
end program ldl
