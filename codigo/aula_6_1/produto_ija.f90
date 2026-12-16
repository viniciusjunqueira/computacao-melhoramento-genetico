! Aula 6.1 - modulo com o tipo matriz_ija e o produto matriz x vetor (simetrica,
! so o triangulo superior guardado). Confere com a matriz cheia.
! uso: ./produto_ija
module matriz_esparsa
  implicit none
  integer, parameter :: r8 = selected_real_kind(15)
  type matriz_ija
     integer :: n = 0, nnz = 0
     integer, allocatable :: ia(:), ja(:)
     real(r8), allocatable :: a(:)
  end type
contains
  function de_triplas(n, ti, tj, tv) result(m)    ! triplas ja ordenadas e unicas
    integer, intent(in) :: n, ti(:), tj(:)
    real(r8), intent(in) :: tv(:)
    type(matriz_ija) :: m
    integer :: k, i
    m%n = n; m%nnz = size(ti)
    allocate(m%ia(n + 1), m%ja(m%nnz), m%a(m%nnz))
    m%ia = 0
    do k = 1, m%nnz
       m%ia(ti(k) + 1) = m%ia(ti(k) + 1) + 1
    end do
    m%ia(1) = 1
    do i = 1, n
       m%ia(i + 1) = m%ia(i + 1) + m%ia(i)
    end do
    m%ja = tj; m%a = tv
  end function
  function vezes(m, x) result(y)                  ! y = M x
    type(matriz_ija), intent(in) :: m
    real(r8), intent(in) :: x(:)
    real(r8) :: y(m%n)
    integer :: i, j, k
    y = 0
    do i = 1, m%n
       do k = m%ia(i), m%ia(i + 1) - 1
          j = m%ja(k)
          y(i) = y(i) + m%a(k) * x(j)             ! parte guardada (i <= j)
          if (j /= i) y(j) = y(j) + m%a(k) * x(i) ! parte simetrica (j, i)
       end do
    end do
  end function
end module matriz_esparsa

program produto_ija
  use matriz_esparsa
  implicit none
  integer, parameter :: n = 8, nz = 23
  integer :: ti(nz) = [1,1,1,1, 2,2,2,2, 3,3,3,3, 4,4,4, 5,5,5,5, 6,6, 7, 8]
  integer :: tj(nz) = [1,3,4,5, 2,6,7,8, 3,4,5,6, 4,5,8, 5,6,7,8, 6,7, 7, 8]
  real(r8) :: tv(nz) = [3.0_r8,1.0_r8,1.0_r8,1.0_r8, 3.0_r8,1.0_r8,1.0_r8,1.0_r8, &
       6.5_r8,1.5_r8,-3.0_r8,-2.0_r8, 7.0_r8,-1.5_r8,-3.0_r8, 10.0_r8,1.5_r8,-3.0_r8,-3.0_r8, &
       6.5_r8,-3.0_r8, 7.0_r8, 7.0_r8]
  type(matriz_ija) :: m
  real(r8) :: cheia(n, n), x(n), y1(n), y2(n)
  integer :: k
  m = de_triplas(n, ti, tj, tv)
  cheia = 0
  do k = 1, nz                       ! matriz cheia, so para conferir
     cheia(ti(k), tj(k)) = tv(k); cheia(tj(k), ti(k)) = tv(k)
  end do
  x = [(real(k, r8), k = 1, n)]
  y1 = vezes(m, x)
  y2 = matmul(cheia, x)
  print '(a,8f7.1)', 'x            = ', x
  print '(a,8f7.1)', 'IJA   * x    = ', y1
  print '(a,8f7.1)', 'cheia * x    = ', y2
  print '(a,es9.2)', 'maior diferenca: ', maxval(abs(y1 - y2))
  x = 1
  print '(a,8f7.1)', 'M * (1,...,1)= ', vezes(m, x)
end program produto_ija
