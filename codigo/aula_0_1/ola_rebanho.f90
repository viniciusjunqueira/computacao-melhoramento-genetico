program ola_rebanho
  implicit none
  integer :: n, status
  character(len=200) :: linha

  open(unit=10, file='pesos.txt', status='old')
  n = 0
  do
     read(10, '(a)', iostat=status) linha
     if (status /= 0) exit   ! fim do arquivo
     n = n + 1
  end do
  close(10)

  print '(a)', 'Ola, rebanho!'
  print '(a,i0,a)', 'O arquivo tem ', n, ' animais.'
end program ola_rebanho
