! Aula 1.2 - Tipos, precisao e divisao inteira.
program precisao
  implicit none
  integer, parameter :: r4 = selected_real_kind(6)    ! ~7 digitos
  integer, parameter :: r8 = selected_real_kind(15)   ! ~16 digitos
  real(r4) :: a4, b4
  real(r8) :: a8, b8

  a4 = 0.1_r4;  b4 = 0.2_r4
  a8 = 0.1_r8;  b8 = 0.2_r8
  print '(a,f22.18)', 'simples: 0.1 + 0.2 = ', a4 + b4
  print '(a,f22.18)', 'dupla:   0.1 + 0.2 = ', a8 + b8
  print '(a,i0)',     'inteiro: 7 / 2     = ', 7 / 2
  print '(a,f4.1)',   'real:    7.0 / 2   = ', real(7, r8) / 2
end program precisao
