! Aula 1.3 - arrays alocaveis e funcoes intrinsecas com os dados da Fazenda-Escola
program arrays
  implicit none
  integer, parameter :: r8 = selected_real_kind(15)
  integer, allocatable :: animal(:), rebanho(:), sexo(:)
  real(r8), allocatable :: peso(:), idade(:), x(:,:), xtx(:,:), xty(:)
  integer :: n, status, i

  ! 1a passada: contar as linhas
  open(10, file='pesos.txt', status='old')
  n = 0
  do
     read(10, *, iostat=status)
     if (status /= 0) exit
     n = n + 1
  end do
  ! 2a passada: alocar e ler
  allocate(animal(n), rebanho(n), sexo(n), peso(n), idade(n))
  rewind(10)
  do i = 1, n
     read(10, *) animal(i), rebanho(i), sexo(i), peso(i), idade(i)
  end do
  close(10)

  print '(a,i3)',   'registros:         ', n
  print '(a,f8.2)', 'soma dos pesos:    ', sum(peso)
  print '(a,f8.2)', 'media:             ', sum(peso) / n
  print '(a,i3)',   'pesos acima de 230:', count(peso > 230)
  print '(a,f8.2,a,i2)', 'maior peso:        ', maxval(peso), '  animal', animal(maxloc(peso, dim=1))
  print '(a,3f8.2)', 'pesos dos machos:  ', pack(peso, sexo == 1)

  ! matriz de incidencia do rebanho e as equacoes X'X b = X'y
  allocate(x(n,2))
  x = 0
  do i = 1, n
     x(i, rebanho(i)) = 1
  end do
  xtx = matmul(transpose(x), x)       ! alocacao automatica na atribuicao
  xty = matmul(transpose(x), peso)
  print '(a,2f6.1,a,2f6.1)', "X'X:", xtx(1,:), '  /', xtx(2,:)
  print '(a,2f8.1)', "X'y:", xty
  deallocate(animal, rebanho, sexo, peso, idade, x)
end program arrays
