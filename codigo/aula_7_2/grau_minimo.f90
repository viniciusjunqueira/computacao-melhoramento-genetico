! Aula 7.2 - ordenacao por grau minimo no grafo das MME
! no = equacao; aresta = elemento nao nulo; eliminar um no liga todos os seus vizinhos
! uso: ./grau_minimo
program grau_minimo
  implicit none
  integer, parameter :: r8 = selected_real_kind(15)
  real(r8), allocatable :: m(:,:), b(:)
  logical, allocatable :: g(:,:)
  integer :: n, i, ordem(8), novos
  character(len=2), parameter :: nome(8) = ['h1','h2','a1','a2','a3','a4','a5','a6']
  call montar_mme(m, b); n = size(b)
  allocate(g(n, n))
  g = abs(m) > 0
  do i = 1, n; g(i, i) = .false.; end do
  print '(a)', 'grau inicial de cada no:'
  print '(8(1x,a2,":",i1))', (nome(i), count(g(i, :)), i = 1, n)
  print '(a)', 'ordem natural:'
  novos = eliminar(g, [(i, i = 1, n)], .true.)     ! fora do print: a funcao tambem imprime
  print '(a,i3)', 'preenchimento na ordem natural: ', novos
  call ordem_grau_minimo(g, ordem)
  print '(a,8(1x,a2))', 'ordem por grau minimo:', nome(ordem)
  print '(a,i3)', 'preenchimento no grau minimo:   ', eliminar(g, ordem, .false.)
  print '(a,i3)', 'preenchimento na ordem inversa: ', eliminar(g, [(i, i = n, 1, -1)], .false.)
contains
  integer function eliminar(g0, ordem, mostrar)   ! conta arestas novas
    logical, intent(in) :: g0(:,:), mostrar
    integer, intent(in) :: ordem(:)
    logical :: g(size(g0, 1), size(g0, 1)), vivo(size(g0, 1))
    integer :: k, v, a, c
    g = g0; vivo = .true.; eliminar = 0
    do k = 1, size(ordem)
       v = ordem(k); vivo(v) = .false.
       do a = 1, size(g, 1)
          do c = a + 1, size(g, 1)
             if (vivo(a) .and. vivo(c) .and. g(v, a) .and. g(v, c) .and. .not. g(a, c)) then
                g(a, c) = .true.; g(c, a) = .true.; eliminar = eliminar + 1
                if (mostrar) print '(a,a2,a,a2,a,a2,a)', '  eliminar ', nome(v), ' cria (', nome(a), ',', nome(c), ')'
             end if
          end do
       end do
    end do
  end function
  subroutine ordem_grau_minimo(g0, ordem)
    logical, intent(in) :: g0(:,:)
    integer, intent(out) :: ordem(:)
    logical :: g(size(g0, 1), size(g0, 1)), vivo(size(g0, 1))
    integer :: k, v, a, c, grau, melhor
    g = g0; vivo = .true.
    do k = 1, size(ordem)
       melhor = huge(1); v = 0
       do a = 1, size(g, 1)                     ! no vivo com menos vizinhos vivos
          if (.not. vivo(a)) cycle
          grau = count(g(a, :) .and. vivo)
          if (grau < melhor) then; melhor = grau; v = a; end if
       end do
       ordem(k) = v; vivo(v) = .false.
       do a = 1, size(g, 1)
          do c = a + 1, size(g, 1)
             if (vivo(a) .and. vivo(c) .and. g(v, a) .and. g(v, c)) then
                g(a, c) = .true.; g(c, a) = .true.
             end if
          end do
       end do
    end do
  end subroutine
  subroutine montar_mme(m, b)       ! MME do modelo animal (Aulas 5.3 e 6.1), alfa = 3
    real(r8), allocatable, intent(out) :: m(:,:), b(:)
    integer :: animal, reb, sexo, status, pai(6), mae(6), k
    real(r8) :: y
    allocate(m(8, 8), b(8)); m = 0; b = 0
    open(10, file='pesos.txt', status='old')
    do
       read(10, *, iostat=status) animal, reb, sexo, y
       if (status /= 0) exit
       k = 2 + animal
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
  subroutine pacote(m, i, p, q)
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
end program grau_minimo
