! Aula 1.4 - tipo matriz_esparsa (triplas linha, coluna, valor) com procedimentos ligados
module mod_esparsa
  implicit none
  integer, parameter :: r8 = selected_real_kind(15)
  type matriz_esparsa
     integer :: n = 0, nnz = 0
     integer,  allocatable :: linha(:), coluna(:)
     real(r8), allocatable :: valor(:)
   contains
     procedure :: iniciar
     procedure :: adicionar
  end type matriz_esparsa
  interface operator(*)
     module procedure vezes_vetor
  end interface
contains
  subroutine iniciar(a, n, capacidade)
    class(matriz_esparsa), intent(inout) :: a
    integer, intent(in) :: n, capacidade
    a%n = n; a%nnz = 0
    allocate(a%linha(capacidade), a%coluna(capacidade), a%valor(capacidade))
  end subroutine iniciar

  subroutine adicionar(a, i, j, v)
    class(matriz_esparsa), intent(inout) :: a
    integer,  intent(in) :: i, j
    real(r8), intent(in) :: v
    if (a%nnz == size(a%valor)) call crescer(a)
    a%nnz = a%nnz + 1
    a%linha(a%nnz) = i; a%coluna(a%nnz) = j; a%valor(a%nnz) = v
  end subroutine adicionar

  ! dobra a capacidade: move_alloc transfere o espaco sem segunda copia
  subroutine crescer(a)
    type(matriz_esparsa), intent(inout) :: a
    integer,  allocatable :: ti(:), tj(:)
    real(r8), allocatable :: tv(:)
    integer :: m
    m = 2 * size(a%valor)
    allocate(ti(m), tj(m), tv(m))
    ti(1:a%nnz) = a%linha(1:a%nnz); tj(1:a%nnz) = a%coluna(1:a%nnz); tv(1:a%nnz) = a%valor(1:a%nnz)
    call move_alloc(ti, a%linha); call move_alloc(tj, a%coluna); call move_alloc(tv, a%valor)
    print '(a,i0)', '  capacidade -> ', m
  end subroutine crescer

  ! y = A x percorrendo so as triplas guardadas (repetidas se somam)
  function vezes_vetor(a, x) result(y)
    type(matriz_esparsa), intent(in) :: a
    real(r8), intent(in) :: x(:)
    real(r8) :: y(a%n)
    integer :: k
    y = 0
    do k = 1, a%nnz
       y(a%linha(k)) = y(a%linha(k)) + a%valor(k) * x(a%coluna(k))
    end do
  end function vezes_vetor
end module mod_esparsa

program usa_esparsa
  use mod_esparsa
  implicit none
  type(matriz_esparsa) :: ainv
  integer :: i, s, d, k, m, p(3)
  real(r8) :: alfa, w(3), um(6)
  integer :: pai(6) = [0, 0, 1, 1, 3, 3], mae(6) = [0, 0, 2, 0, 4, 2]
  call ainv%iniciar(6, 4)
  do i = 1, 6
     s = pai(i); d = mae(i)
     alfa = 4.0_r8 / (2 + count([s, d] == 0))   ! 2, 4/3 ou 1
     p = [i, s, d]; w = [1.0_r8, -0.5_r8, -0.5_r8]
     do k = 1, 3
        if (p(k) == 0) cycle
        do m = 1, 3
           if (p(m) /= 0) call ainv%adicionar(p(k), p(m), alfa * w(k) * w(m))
        end do
     end do
  end do
  print '(a,i0,a,i0)', 'triplas guardadas: ', ainv%nnz, '  de ', ainv%n**2
  um = 1
  print '(a,6f8.4)', 'A-inversa * 1 =', ainv * um
end program usa_esparsa
