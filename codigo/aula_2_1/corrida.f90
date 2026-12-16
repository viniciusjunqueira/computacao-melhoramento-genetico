! Aula 2.1 - condicao de corrida e tres correcoes
! uso: ./corrida           (so as versoes corretas)
!      ./corrida corrida   (inclui a versao errada)
! LIGAR: -fopenmp
program corrida
  use omp_lib
  implicit none
  integer, parameter :: n = 1000000
  integer(8) :: soma
  integer :: i
  character(len=10) :: arg
  real(8) :: t0
  call get_command_argument(1, arg)
  call omp_set_num_threads(4)
  print '(a,i0)', 'valor correto:   ', int(n, 8) * (n + 1) / 2

  if (arg == 'corrida') then
     soma = 0
     !$omp parallel do
     do i = 1, n
        soma = soma + i                   ! todas as threads escrevem em soma
     end do
     !$omp end parallel do
     print '(a,i0)', 'sem cuidado:     ', soma
  end if

  soma = 0; t0 = omp_get_wtime()
  !$omp parallel do reduction(+:soma)
  do i = 1, n
     soma = soma + i
  end do
  !$omp end parallel do
  call mostra('reduction:       ', soma, omp_get_wtime() - t0)

  soma = 0; t0 = omp_get_wtime()
  !$omp parallel do
  do i = 1, n
     !$omp atomic
     soma = soma + i
  end do
  !$omp end parallel do
  call mostra('atomic:          ', soma, omp_get_wtime() - t0)

  soma = 0; t0 = omp_get_wtime()
  !$omp parallel do
  do i = 1, n
     !$omp critical
     soma = soma + i
     !$omp end critical
  end do
  !$omp end parallel do
  call mostra('critical:        ', soma, omp_get_wtime() - t0)
contains
  subroutine mostra(nome, s, t)
    character(len=*), intent(in) :: nome
    integer(8), intent(in) :: s
    real(8), intent(in) :: t
    if (arg == 'corrida') then
       print '(a,i0,a,f8.4,a)', nome, s, '   (', t, ' s)'
    else
       print '(a,i0)', nome, s
    end if
  end subroutine mostra
end program corrida
