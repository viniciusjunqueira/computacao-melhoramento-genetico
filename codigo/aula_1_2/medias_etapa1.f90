! Aula 1.2 - Etapa 1: abrir o arquivo e contar os registros.
program medias_etapa1
  implicit none
  integer :: animal, rebanho, sexo, n, status
  real :: peso, idade

  n = 0
  open(10, file='pesos.txt', status='old')
  do
     read(10, *, iostat=status) animal, rebanho, sexo, peso, idade
     if (status /= 0) exit
     n = n + 1
  end do
  close(10)
  print '(a,i0)', 'Registros lidos: ', n
end program medias_etapa1
