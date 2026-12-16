! Aula 1.5 - equacoes normais resolvidas pela LAPACK (dposv) e pela formula 2 x 2
! LIGAR: -llapack -lblas
program regressao_lapack
  implicit none
  integer, parameter :: r8 = selected_real_kind(15)
  real(r8) :: idade(6) = [205, 198, 210, 190, 202, 195]
  real(r8) :: peso(6)  = [250, 230, 260, 210, 245, 220]
  real(r8) :: x(6, 2), xtx(2, 2), xty(2), det, b(2)
  integer :: info
  x(:, 1) = 1
  x(:, 2) = idade
  xtx = matmul(transpose(x), x)
  xty = matmul(transpose(x), peso)
  ! a mao: inversa de uma matriz 2 x 2
  det = xtx(1,1) * xtx(2,2) - xtx(1,2) * xtx(2,1)
  b(1) = ( xtx(2,2) * xty(1) - xtx(1,2) * xty(2)) / det
  b(2) = (-xtx(2,1) * xty(1) + xtx(1,1) * xty(2)) / det
  print '(a,2f12.6)', 'formula 2x2:  ', b
  ! LAPACK: Cholesky de X'X e solucao; a resposta volta em xty
  call dposv('U', 2, 1, xtx, 2, xty, 2, info)
  print '(a,2f12.6)', 'LAPACK dposv: ', xty
  print '(a,i0)', 'info = ', info
end program regressao_lapack
