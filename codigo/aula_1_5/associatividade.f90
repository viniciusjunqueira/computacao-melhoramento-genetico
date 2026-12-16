! Aula 1.5 - a ordem das somas muda o resultado em ponto flutuante
program associatividade
  implicit none
  integer, parameter :: r4 = selected_real_kind(6), r8 = selected_real_kind(15)
  real(r8) :: a = 1.0e16_r8, b = -1.0e16_r8, c = 1.0_r8
  real(r4) :: frente, tras
  integer :: k
  print '(a,f5.1)', '(a + b) + c = ', (a + b) + c
  print '(a,f5.1)', 'a + (b + c) = ', a + (b + c)
  frente = 0
  do k = 1, 10000000
     frente = frente + 1.0_r4 / k
  end do
  tras = 0
  do k = 10000000, 1, -1
     tras = tras + 1.0_r4 / k
  end do
  print '(a,f10.5)', 'soma de 1/k, k = 1 ... 10^7, termos maiores primeiro: ', frente
  print '(a,f10.5)', 'soma de 1/k, k = 1 ... 10^7, termos menores primeiro: ', tras
end program associatividade
