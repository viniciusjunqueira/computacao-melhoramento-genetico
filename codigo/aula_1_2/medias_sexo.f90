! Aula 1.2 - Pausa para o aluno: medias por sexo (1 = macho, 2 = femea).
program medias_sexo
  implicit none
  integer, parameter :: r8 = selected_real_kind(15)
  integer :: animal, rebanho, sexo, status, s
  integer :: n(2)
  real(r8) :: peso, idade, soma(2)
  character(len=6), parameter :: nome(2) = ['macho ', 'femea ']

  n = 0;  soma = 0
  open(10, file='pesos.txt', status='old')
  do
     read(10, *, iostat=status) animal, rebanho, sexo, peso, idade
     if (status /= 0) exit
     n(sexo) = n(sexo) + 1
     soma(sexo) = soma(sexo) + peso
  end do
  close(10)

  print '(a)', 'Sexo     N   Media (kg)'
  do s = 1, 2
     print '(a6,i4,f13.2)', nome(s), n(s), soma(s) / n(s)
  end do
end program medias_sexo
