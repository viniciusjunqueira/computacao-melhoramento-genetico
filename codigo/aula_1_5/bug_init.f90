! Aula 1.5 - erro de inicializacao: a soma nao comeca em zero
program bug_init
  implicit none
  integer, parameter :: r8 = selected_real_kind(15)
  real(r8) :: peso(6) = [250, 230, 260, 210, 245, 220], soma
  integer :: i
  do i = 1, size(peso)
     soma = soma + peso(i)
  end do
  print '(a,f10.2)', 'media: ', soma / size(peso)
end program bug_init
