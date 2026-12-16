! Aula 1.5 - C = A B de tres jeitos: lacos a mao, matmul e BLAS (dgemm)
! LIGAR: -llapack -lblas
program tempo_matriz
  implicit none
  integer, parameter :: r8 = selected_real_kind(15), n = 1000
  real(r8), allocatable :: a(:,:), b(:,:), c(:,:)
  integer :: i, j, k
  integer(8) :: t0, t1, taxa
  allocate(a(n,n), b(n,n), c(n,n))
  call random_number(a); call random_number(b)

  call system_clock(t0, taxa)
  c = 0
  do j = 1, n
     do k = 1, n
        do i = 1, n                      ! indice da esquerda por dentro
           c(i,j) = c(i,j) + a(i,k) * b(k,j)
        end do
     end do
  end do
  call system_clock(t1)
  print '(a,f8.3,a,f13.2)', 'lacos:  ', real(t1 - t0) / taxa, ' s   soma(C) = ', sum(c)

  call system_clock(t0)
  c = matmul(a, b)
  call system_clock(t1)
  print '(a,f8.3,a,f13.2)', 'matmul: ', real(t1 - t0) / taxa, ' s   soma(C) = ', sum(c)

  call system_clock(t0)
  call dgemm('N', 'N', n, n, n, 1.0_r8, a, n, b, n, 0.0_r8, c, n)
  call system_clock(t1)
  print '(a,f8.3,a,f13.2)', 'dgemm:  ', real(t1 - t0) / taxa, ' s   soma(C) = ', sum(c)
end program tempo_matriz
