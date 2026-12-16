! Aula 7.1 - fatoracao de Cholesky M = L L' em matriz cheia e solucao em duas etapas
! pivo (quase) zero -> zera a linha/coluna: equivale a uma restricao (Aula 3.1)
! uso: ./cholesky exemplo   (3 x 3 com resultados inteiros)
!      ./cholesky mme       (MME do modelo animal da Aula 5.3, alfa = 3)
!      ./cholesky posto     (rebanho + sexo: deficiente de posto)
module fatoracao
  implicit none
  integer, parameter :: r8 = selected_real_kind(15)
contains
  subroutine cholesky(m, l, zerados)
    real(r8), intent(in) :: m(:,:)
    real(r8), intent(out) :: l(:,:)
    integer, intent(out) :: zerados
    integer :: i, j, n
    real(r8) :: s
    n = size(m, 1); l = 0; zerados = 0
    do j = 1, n
       s = m(j, j) - sum(l(j, 1:j-1)**2)
       if (s <= 1e-10_r8 * m(j, j)) then     ! pivo zero (ou negativo): dependencia linear
          zerados = zerados + 1
          print '(a,i3,a,es10.2,a)', 'pivo da equacao', j, ' =', s, ' -> linha zerada'
          cycle                               ! coluna j de L fica zero
       end if
       l(j, j) = sqrt(s)
       do i = j + 1, n
          l(i, j) = (m(i, j) - sum(l(i, 1:j-1) * l(j, 1:j-1))) / l(j, j)
       end do
    end do
  end subroutine
  function resolver(l, b) result(x)              ! L z = b (frente), L' x = z (tras)
    real(r8), intent(in) :: l(:,:), b(:)
    real(r8) :: x(size(b)), z(size(b))
    integer :: i, n
    n = size(b)
    do i = 1, n
       z(i) = 0
       if (l(i, i) > 0) z(i) = (b(i) - sum(l(i, 1:i-1) * z(1:i-1))) / l(i, i)
    end do
    do i = n, 1, -1
       x(i) = 0
       if (l(i, i) > 0) x(i) = (z(i) - sum(l(i+1:n, i) * x(i+1:n))) / l(i, i)
    end do
  end function
end module fatoracao

program principal
  use fatoracao
  implicit none
  character(len=10) :: modo
  real(r8), allocatable :: m(:,:), l(:,:), b(:), x(:), z(:)
  integer :: n, i, zerados
  call get_command_argument(1, modo)
  select case (modo)
  case ('exemplo')
     n = 3; allocate(m(n, n), b(n))
     m = reshape([4, 2, -2,  2, 10, 2,  -2, 2, 6], [n, n]); b = [6, 24, 8]
  case ('mme')
     call montar_mme(m, b); n = size(b)
  case default
     n = 4; allocate(m(n, n), b(n))                 ! h1 h2 M F (Aula 3.1)
     m = reshape([3, 0, 2, 1,  0, 3, 1, 2,  2, 1, 3, 0,  1, 2, 0, 3], [n, n])
     b = [740, 675, 755, 660]
  end select
  allocate(l(n, n))
  call cholesky(m, l, zerados)
  x = resolver(l, b)
  if (n <= 4) then
     print '(a)', 'L ='
     do i = 1, n
        print '(4f9.4)', l(i, :)
     end do
     allocate(z(n)); z = matmul(transpose(l), x)    ! z = L' x
     print '(a,4f9.4)', 'z =', z
  end if
  print '(a,i2,a,i2)', 'equacoes:', n, '   linhas zeradas:', zerados
  print '(a)', 'x ='
  print '(8f9.2)', x
  print '(a,es9.2)', 'maior |M x - b|:', maxval(abs(matmul(m, x) - b))
contains
  subroutine montar_mme(m, b)       ! como nas Aulas 5.3 e 6.1 (pais nao endogamicos)
    real(r8), allocatable, intent(out) :: m(:,:), b(:)
    integer :: animal, reb, sexo, status, pai(6), mae(6), k
    real(r8) :: y
    allocate(m(8, 8), b(8)); m = 0; b = 0
    open(10, file='pesos.txt', status='old')
    do
       read(10, *, iostat=status) animal, reb, sexo, y
       if (status /= 0) exit
       k = 2 + animal                                ! 2 rebanhos, depois os animais
       m(reb, reb) = m(reb, reb) + 1; m(reb, k) = m(reb, k) + 1
       m(k, reb) = m(k, reb) + 1;     m(k, k) = m(k, k) + 1
       b(reb) = b(reb) + y;           b(k) = b(k) + y
    end do
    close(10)
    open(10, file='pedigree.txt', status='old')
    do k = 1, 6
       read(10, *) animal, pai(k), mae(k)
    end do
    close(10)
    do k = 1, 6
       call pacote(m, k, pai(k), mae(k))
    end do
  end subroutine
  subroutine pacote(m, i, p, q)     ! 3 * k * v v' no bloco dos animais
    real(r8), intent(inout) :: m(:,:)
    integer, intent(in) :: i, p, q
    integer :: ind(3), c, k1, k2
    real(r8) :: v(3), d
    c = 1; ind(1) = 2 + i; v(1) = 1; d = 1
    if (p > 0) then; c = c + 1; ind(c) = 2 + p; v(c) = -0.5_r8; d = d - 0.25_r8; end if
    if (q > 0) then; c = c + 1; ind(c) = 2 + q; v(c) = -0.5_r8; d = d - 0.25_r8; end if
    do k1 = 1, c
       do k2 = 1, c
          m(ind(k1), ind(k2)) = m(ind(k1), ind(k2)) + 3 / d * v(k1) * v(k2)
       end do
    end do
  end subroutine
end program principal
