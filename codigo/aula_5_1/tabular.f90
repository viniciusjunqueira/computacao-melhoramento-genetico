! Aula 5.1 - matriz de parentesco A pelo metodo tabular e coeficientes de endogamia
! uso: ./tabular pedigree.txt   (animal, pai, mae; 0 = desconhecido; pais antes dos filhos)
program tabular
  implicit none
  integer, parameter :: r8 = selected_real_kind(15)
  integer, allocatable :: pai(:), mae(:)
  real(r8), allocatable :: a(:,:)
  integer :: n, i, j, status, id
  character(len=200) :: arquivo
  call get_command_argument(1, arquivo)
  if (len_trim(arquivo) == 0) arquivo = 'pedigree.txt'
  open(10, file=trim(arquivo), status='old')
  n = 0
  do
     read(10, *, iostat=status)
     if (status /= 0) exit
     n = n + 1
  end do
  allocate(pai(n), mae(n)); rewind(10)
  do i = 1, n
     read(10, *) id, pai(i), mae(i)
     if (id /= i .or. pai(i) >= i .or. mae(i) >= i) stop 'pedigree fora de ordem'
  end do
  close(10)
  ! indice 0 = pai desconhecido: a(0, j) = 0 evita testar cada caso
  allocate(a(0:n, 0:n)); a = 0
  do i = 1, n
     do j = 1, i - 1                                       ! parentes mais velhos
        a(j, i) = 0.5_r8 * (a(j, pai(i)) + a(j, mae(i)))
        a(i, j) = a(j, i)
     end do
     a(i, i) = 1 + 0.5_r8 * a(pai(i), mae(i))              ! 1 + F(i)
  end do
  print '(a)', 'A:'
  do i = 1, n
     print '(*(f8.4))', a(i, 1:n)
  end do
  print '(a)', 'endogamia F:'
  print '(*(f8.4))', (a(i, i) - 1, i = 1, n)
end program tabular
