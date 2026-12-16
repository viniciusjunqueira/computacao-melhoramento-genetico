! Aula 3.2 - centralizar a covariavel: precisao simples x dupla
! LIGAR: -llapack -lblas
program precisao
  implicit none
  real(4) :: a4(3,3), b4(3)
  real(8) :: a8(3,3), b8(3)
  integer :: info, c
  real(8) :: centro(2) = [0d0, 200d0]
  print '(a)', '                         b (kg/dia)'
  do c = 1, 2
     call montar(centro(c), a8, b8)
     a4 = real(a8, 4); b4 = real(b8, 4)
     call dposv('L', 3, 1, a8, 3, b8, 3, info)
     call sposv('L', 3, 1, a4, 3, b4, 3, info)
     print '(a,f5.0,a,f12.6,a,f12.6)', 'centro ', centro(c), ':  dupla', b8(3), '   simples', b4(3)
  end do
contains
  subroutine montar(c0, a, b)        ! peso = rebanho + b*(idade - c0)
    real(8), intent(in) :: c0
    real(8), intent(out) :: a(3,3), b(3)
    real(8) :: idade(6) = [205, 198, 210, 190, 202, 195], peso(6) = [250, 230, 260, 210, 245, 220]
    real(8) :: x(6,3)
    x = 0
    x(1:3, 1) = 1; x(4:6, 2) = 1; x(:, 3) = idade - c0
    a = matmul(transpose(x), x); b = matmul(transpose(x), peso)
  end subroutine montar
end program precisao
