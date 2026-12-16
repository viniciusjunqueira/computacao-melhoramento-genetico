! Aula 1.3 - o Fortran guarda as matrizes por coluna: percorrer pela coluna e mais rapido
! Uso: ./ordem_memoria          (diz qual ordem foi mais rapida)
!      ./ordem_memoria tempos   (mostra tambem os tempos, que variam de maquina para maquina)
program ordem_memoria
  implicit none
  integer, parameter :: r8 = selected_real_kind(15), n = 4000
  real(r8), allocatable :: a(:,:)
  real(r8) :: s1, s2, t0, t_coluna, t_linha
  integer :: i, j
  character(len=10) :: arg

  allocate(a(n,n)); a = 1
  call cpu_time(t0)
  s1 = 0
  do j = 1, n          ! coluna por fora
     do i = 1, n       ! linha por dentro: elementos vizinhos na memoria
        s1 = s1 + a(i,j)
     end do
  end do
  call cpu_time(t_coluna); t_coluna = t_coluna - t0

  call cpu_time(t0)
  s2 = 0
  do i = 1, n          ! linha por fora
     do j = 1, n       ! salta n elementos a cada passo
        s2 = s2 + a(i,j)
     end do
  end do
  call cpu_time(t_linha); t_linha = t_linha - t0

  print '(a,2f14.1)', 'somas (devem ser iguais):', s1, s2   ! usar as somas impede o compilador de apagar os lacos
  print '(a,l2)', 'percorrer por coluna foi mais rapido:', t_coluna < t_linha
  call get_command_argument(1, arg)
  if (arg == 'tempos') print '(a,f7.3,a,f7.3,a,f5.1,a)', 'coluna:', t_coluna, ' s   linha:', t_linha, &
       ' s   (', t_linha / t_coluna, ' vezes)'
end program ordem_memoria
