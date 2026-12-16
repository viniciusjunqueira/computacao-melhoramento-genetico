! Aula 1.5 - divisao por zero: sem -ffpe-trap o programa segue com Infinity
program fpe
  implicit none
  integer, parameter :: r8 = selected_real_kind(15)
  real(r8) :: n_animais, soma
  soma = 740
  n_animais = 0                    ! rebanho vazio
  print '(a,f10.2)', 'media: ', soma / n_animais
end program fpe
