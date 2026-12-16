! Aula 1.2 - Etapa 3: tabela formatada com as medias por rebanho.
program medias_etapa3
  implicit none
  integer, parameter :: r8 = selected_real_kind(15)
  integer :: animal, rebanho, sexo, status, h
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

  print '(a)', 'Rebanho   N   Media (kg)'
  do h = 1, 2
     print '(i7,i4,f13.2)', h, n(h), soma(h) / n(h)
  end do
end program medias_etapa3
