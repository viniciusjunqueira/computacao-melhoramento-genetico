! Aula 2.1 - lei de Amdahl: aceleracao = 1 / ((1 - p) + p / n)
program amdahl
  implicit none
  real :: p(3) = [0.50, 0.80, 0.95]
  integer :: n(6) = [1, 2, 4, 8, 16, 64], k
  print '(a)', '  nucleos   p = 50%   p = 80%   p = 95%'
  do k = 1, size(n)
     print '(i9,3f10.2)', n(k), 1 / ((1 - p) + p / n(k))
  end do
  print '(a,3f10.2)', '   limite', 1 / (1 - p)
end program amdahl
