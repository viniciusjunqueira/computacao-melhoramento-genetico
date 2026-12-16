! Aula 1.2 - Etapa 2: somar pesos e contar animais por rebanho.
program medias_etapa2
  implicit none
  integer, parameter :: r8 = selected_real_kind(15)
  integer :: animal, rebanho, sexo, status
  integer :: n(2)
  real(r8) :: peso, idade, soma(2)

  n = 0;  soma = 0
  open(10, file='pesos.txt', status='old')
  do
     read(10, *, iostat=status) animal, rebanho, sexo, peso, idade
     if (status /= 0) exit
     n(rebanho) = n(rebanho) + 1
     soma(rebanho) = soma(rebanho) + peso
  end do
  close(10)
  print *, 'n    =', n
  print *, 'soma =', soma
end program medias_etapa2
