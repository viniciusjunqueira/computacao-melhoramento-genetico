! Aula 1.1 - Testar contra um resultado calculado a mao.
program teste_media
  implicit none
  integer, parameter :: r8 = selected_real_kind(15)
  real(r8), parameter :: esperado = 740.0_r8/3    ! (250+230+260)/3, feito a mao
  real(r8), parameter :: tol = 1.0e-10_r8
  integer :: animal, rebanho, sexo, n, status
  real(r8) :: peso, idade, soma

  soma = 0;  n = 0
  open(10, file='pesos.txt', status='old')
  do
     read(10, *, iostat=status) animal, rebanho, sexo, peso, idade
     if (status /= 0) exit
     if (rebanho == 1) then
        soma = soma + peso
        n = n + 1
     end if
  end do
  close(10)

  print '(a,f10.4)', 'Media do rebanho 1:    ', soma/n
  print '(a,f10.4)', 'Valor calculado a mao: ', esperado
  if (abs(soma/n - esperado) < tol) then
     print '(a)', 'TESTE OK'
  else
     print '(a)', 'TESTE FALHOU'
  end if
end program teste_media
