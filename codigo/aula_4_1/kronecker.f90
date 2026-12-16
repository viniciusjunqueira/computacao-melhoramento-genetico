! Aula 4.1 - produto de Kronecker: cada elemento de A multiplica a matriz B inteira
program kronecker
  implicit none
  integer, parameter :: r8 = selected_real_kind(15)
  real(r8) :: a(2, 2), b(3, 3), r0(2, 2), ident(3, 3)
  integer :: i
  a = reshape([1, 3, 2, 4], [2, 2])                    ! [[1, 2], [3, 4]]
  b = reshape([1, 0, 0, 1, 1, 0, 0, 1, 1], [3, 3])     ! bidiagonal superior
  call mostrar('A (x) B, 6 x 6:', kron(a, b), '(6f5.0)')
  r0 = reshape([300, 150, 150, 600], [2, 2])
  ident = 0
  do i = 1, 3
     ident(i, i) = 1
  end do
  call mostrar('R = I3 (x) R0, 3 animais e 2 caracteristicas:', kron(ident, r0), '(6f6.0)')
contains
  function kron(a, b) result(k)
    real(r8), intent(in) :: a(:,:), b(:,:)
    real(r8) :: k(size(a,1)*size(b,1), size(a,2)*size(b,2))
    integer :: i, j, m, n
    m = size(b, 1); n = size(b, 2)
    do j = 1, size(a, 2)
       do i = 1, size(a, 1)
          k((i-1)*m+1:i*m, (j-1)*n+1:j*n) = a(i, j) * b    ! bloco (i, j)
       end do
    end do
  end function kron

  subroutine mostrar(titulo, m, fmt)
    character(*), intent(in) :: titulo, fmt
    real(r8), intent(in) :: m(:,:)
    integer :: i
    print '(a)', titulo
    do i = 1, size(m, 1)
       print fmt, m(i, :)
    end do
  end subroutine mostrar
end program kronecker
