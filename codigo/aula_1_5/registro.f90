! Aula 1.5 - resposta do exercicio da Aula 1.4: vetor de um tipo registro
program le_registros
  implicit none
  integer, parameter :: r8 = selected_real_kind(15)
  type registro
     integer  :: animal, rebanho, sexo
     real(r8) :: peso, idade
  end type registro
  type(registro), allocatable :: r(:)
  integer :: n, i, status
  open(10, file='pesos.txt', status='old')
  n = 0
  do
     read(10, *, iostat=status)
     if (status /= 0) exit
     n = n + 1
  end do
  allocate(r(n))
  rewind(10)
  do i = 1, n
     read(10, *) r(i)            ! le os componentes na ordem da declaracao
  end do
  close(10)
  print '(a,i0)', 'registros: ', size(r)
  print '(a,i4,2i3,2f8.1)', 'primeiro: ', r(1)
  print '(a,f8.2)', 'peso medio dos machos: ', sum(r%peso, mask = r%sexo == 1) / count(r%sexo == 1)
end program le_registros
