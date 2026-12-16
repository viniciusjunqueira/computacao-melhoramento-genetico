! Aula 1.4 - resposta do exercicio da Aula 1.3: colunas escolhidas na linha de comando
! uso: ./colunas 3 5   (efeito na coluna 3, caracteristica na coluna 5)
program colunas
  implicit none
  integer, parameter :: r8 = selected_real_kind(15)
  real(r8), allocatable :: dados(:,:)
  integer,  allocatable :: nivel(:)
  character(len=20) :: arg
  integer :: ce, cy, n, i, k, status
  if (command_argument_count() /= 2) stop 'uso: colunas <coluna do efeito> <coluna da caracteristica>'
  call get_command_argument(1, arg); read(arg, *) ce
  call get_command_argument(2, arg); read(arg, *) cy
  open(10, file='pesos.txt', status='old')
  n = 0
  do
     read(10, *, iostat=status)
     if (status /= 0) exit
     n = n + 1
  end do
  allocate(dados(n, 5))
  rewind(10)
  do i = 1, n
     read(10, *) dados(i, :)
  end do
  close(10)
  nivel = nint(dados(:, ce))
  print '(a,i0,a,i0)', 'efeito: coluna ', ce, '   caracteristica: coluna ', cy
  do k = 1, maxval(nivel)
     print '(i4,i4,f10.2)', k, count(nivel == k), sum(dados(:, cy), mask = nivel == k) / count(nivel == k)
  end do
end program colunas
