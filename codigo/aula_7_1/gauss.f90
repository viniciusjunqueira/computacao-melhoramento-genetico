! Aula 7.1 - eliminacao de Gauss passo a passo e substituicao regressiva
! os multiplicadores formam L (com 1 na diagonal) e o que sobra e U: M = L U
! uso: ./gauss
program gauss
  implicit none
  integer, parameter :: r8 = selected_real_kind(15), n = 3
  real(r8) :: m(n, n), b(n), l(n, n), x(n), mult
  integer :: i, j, k
  m = reshape([4, 2, -2,  2, 10, 2,  -2, 2, 6], [n, n])
  b = [6, 24, 8]
  l = 0
  do i = 1, n; l(i, i) = 1; end do
  do k = 1, n - 1                       ! coluna k: zerar abaixo da diagonal
     do i = k + 1, n
        mult = m(i, k) / m(k, k)
        l(i, k) = mult
        m(i, k:n) = m(i, k:n) - mult * m(k, k:n)
        b(i) = b(i) - mult * b(k)
        print '(a,i1,a,i1,a,f7.4,a,i1,a,i1)', 'linha ', i, ' <- linha ', i, ' - (', mult, ') x linha ', k, '   pivo ', k
     end do
     print '(a,i1,a)', 'depois da coluna ', k, ':  [M | b]'
     do i = 1, n
        print '(3f8.2,a,f8.2)', m(i, :), '  |', b(i)
     end do
  end do
  do i = n, 1, -1                       ! substituicao regressiva
     x(i) = (b(i) - sum(m(i, i+1:n) * x(i+1:n))) / m(i, i)
  end do
  print '(a)', 'L (multiplicadores):'
  print '(3f8.4)', (l(i, :), i = 1, n)
  print '(a,3f8.2)', 'diagonal de U (pivos):', (m(i, i), i = 1, n)
  print '(a,3f8.2)', 'x =', x
end program gauss
