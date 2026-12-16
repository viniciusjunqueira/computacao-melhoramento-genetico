! Aula 2.1 - primeira diretiva: quem faz cada iteracao?
! LIGAR: -fopenmp
program ola_threads
  use omp_lib
  implicit none
  integer :: i, dono(8)
  call omp_set_num_threads(4)
  !$omp parallel do schedule(static) default(none) shared(dono) private(i)
  do i = 1, 8
     dono(i) = omp_get_thread_num()
  end do
  !$omp end parallel do
  print '(a,8i3)', 'iteracao:', [(i, i = 1, 8)]
  print '(a,8i3)', 'thread:  ', dono
end program ola_threads
