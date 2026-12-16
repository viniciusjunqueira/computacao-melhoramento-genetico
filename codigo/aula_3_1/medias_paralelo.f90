! Aula 3.1 - resposta do exercicio da Aula 2.1: medias por rebanho em paralelo
! uso: ./medias_paralelo n            (confere as medias)
!      ./medias_paralelo n tempos     (mede 1, 2, 4 e 8 threads, e a leitura do disco)
! LIGAR: -fopenmp
program medias_paralelo
  use omp_lib
  implicit none
  integer, parameter :: nreb = 100
  integer, allocatable :: reb(:), peso(:)
  integer(8) :: soma(nreb), cont(nreb)
  integer :: n, i, k, nt, rep
  integer(8) :: x
  character(len=20) :: arg
  real(8) :: t0, t1, melhor
  call get_command_argument(1, arg); read(arg, *) n
  call get_command_argument(2, arg)
  allocate(reb(n), peso(n))
  x = 7
  do i = 1, n                        ! registros simulados: rebanho 1..100, peso 150..349
     x = mod(1103515245_8 * x + 12345_8, 2147483648_8)
     reb(i) = int(mod(x / 65536, int(nreb, 8))) + 1
     peso(i) = 150 + int(mod(x / 7, 200_8))
  end do
  do k = 1, 4
     nt = 2**(k - 1)
     if (arg /= 'tempos') nt = 4
     call omp_set_num_threads(nt)
     melhor = huge(1.0d0)
     do rep = 1, 5                   ! a primeira repeticao aquece a memoria; fica o menor tempo
        soma = 0; cont = 0
        t0 = omp_get_wtime()
        !$omp parallel do default(none) shared(reb, peso, n) private(i) reduction(+:soma, cont)
        do i = 1, n
           soma(reb(i)) = soma(reb(i)) + peso(i)
           cont(reb(i)) = cont(reb(i)) + 1
        end do
        !$omp end parallel do
        t1 = omp_get_wtime()
        melhor = min(melhor, t1 - t0)
     end do
     if (arg /= 'tempos') exit
     print '(i3,a,f8.4,a)', nt, ' threads (laco):    ', melhor, ' s'
  end do
  if (arg == 'tempos') then          ! o mesmo dado escrito em texto e lido de volta
     open(20, file='registros.tmp', status='replace')
     do i = 1, n
        write(20, '(i3,1x,i3)') reb(i), peso(i)
     end do
     close(20)
     t0 = omp_get_wtime()
     open(20, file='registros.tmp', status='old')
     do i = 1, n
        read(20, *) reb(i), peso(i)
     end do
     close(20, status='delete')
     print '(a,f8.2,a)', 'ler o arquivo texto:  ', omp_get_wtime() - t0, ' s'
  end if
  print '(a,i0,a,i0,a,f8.2)', 'registros: ', sum(cont), '   rebanhos: ', count(cont > 0), &
        '   media do rebanho 1: ', real(soma(1)) / cont(1)
end program medias_paralelo
