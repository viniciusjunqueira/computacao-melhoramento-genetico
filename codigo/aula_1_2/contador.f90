! Aula 1.2 - um contador real em precisao simples para de contar em 2**24
program contador
  implicit none
  integer, parameter :: r4 = selected_real_kind(6), r8 = selected_real_kind(15)
  real(r4) :: c4
  real(r8) :: c8
  integer  :: i, n
  c4 = 16777200.0_r4
  c8 = 16777200.0_r8
  n  = 16777200
  do i = 1, 30
     c4 = c4 + 1.0_r4
     c8 = c8 + 1.0_r8
     n  = n + 1
  end do
  print '(a, f14.1)', 'simples: ', c4
  print '(a, f14.1)', 'dupla:   ', c8
  print '(a, i14)',   'inteiro: ', n
  print '(a, es10.3, a, es10.3)', 'epsilon simples:', epsilon(c4), '   dupla:', epsilon(c8)
end program contador
