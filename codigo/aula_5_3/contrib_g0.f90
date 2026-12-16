! Aula 5.3 - dois efeitos aleatorios correlacionados do mesmo animal (direto e materno)
! contribuicao do animal 3 (pais 1 e 2): k * v v'  (x)  G0^-1
program contrib_g0
  implicit none
  integer, parameter :: r8 = selected_real_kind(15)
  real(r8) :: g0(2, 2), g0i(2, 2), v(3), bloco(3, 3), c(6, 6)
  integer :: i, j
  character(len=4) :: rot(6) = ['a3d ', 'a3m ', 'a1d ', 'a1m ', 'a2d ', 'a2m ']
  g0 = reshape([100, -20, -20, 50], [2, 2])           ! direto, materno, covariancia
  g0i = reshape([g0(2,2), -g0(2,1), -g0(1,2), g0(1,1)], [2, 2]) / (g0(1,1)*g0(2,2) - g0(1,2)**2)
  v = [1.0_r8, -0.5_r8, -0.5_r8]                        ! animal 3, pai 1, mae 2
  bloco = 2 * spread(v, 2, 3) * spread(v, 1, 3)        ! k = 2 (pais conhecidos)
  do i = 1, 3                                          ! produto de Kronecker
     do j = 1, 3
        c(2*i-1:2*i, 2*j-1:2*j) = bloco(i, j) * g0i
     end do
  end do
  print '(a)', 'G0^-1 x 10^3:'
  print '(2f9.3)', (1.0e3_r8 * g0i(i, :), i = 1, 2)
  print '(a)', 'contribuicao do animal 3 x 10^3 (k v v'' (x) G0^-1):'
  print '(6x,6a8)', rot
  do i = 1, 6
     print '(a6,6f8.2)', rot(i), 1.0e3_r8 * c(i, :)
  end do
end program contrib_g0
