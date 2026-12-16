! Aula 7.1 - tempo da fatoracao de Cholesky: laco simples x LAPACK (dpotrf)
! matriz simetrica positiva definida aleatoria (diagonal dominante)
! uso: ./custo_cholesky n      (ex.: 1000; os tempos dependem do computador)
! LIGAR: -llapack -lblas
program custo_cholesky
  implicit none
  integer, parameter :: r8 = selected_real_kind(15)
  real(r8), allocatable :: m(:,:), l(:,:)
  real(r8) :: s, t0, t1, t2
  integer :: n, i, j, info
  character(len=20) :: arg
  call get_command_argument(1, arg); read(arg, *) n
  allocate(m(n, n), l(n, n))
  call random_number(m)
  m = 0.5_r8 * (m + transpose(m))
  do i = 1, n; m(i, i) = m(i, i) + n; end do
  call cpu_time(t0)
  l = 0
  do j = 1, n                                  ! laco simples, por colunas
     s = m(j, j) - sum(l(j, 1:j-1)**2)
     l(j, j) = sqrt(s)
     do i = j + 1, n
        l(i, j) = (m(i, j) - sum(l(i, 1:j-1) * l(j, 1:j-1))) / l(j, j)
     end do
  end do
  call cpu_time(t1)
  call dpotrf('L', n, m, n, info)              ! LAPACK: blocos que aproveitam o cache
  call cpu_time(t2)
  print '(a,i6,a,es9.2)', 'n =', n, '   operacoes ~ n^3/3 =', real(n, r8)**3 / 3
  print '(a,f9.3,a)', 'laco simples: ', t1 - t0, ' s'
  print '(a,f9.3,a)', 'LAPACK dpotrf:', t2 - t1, ' s'
  print '(a,es9.2)', 'diferenca entre os fatores:', maxval(abs(l(n, :) - m(n, :)))
end program custo_cholesky
