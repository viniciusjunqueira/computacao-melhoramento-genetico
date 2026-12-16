! Aula 7.2 - numero de condicao e precisao simples x dupla
! modelos: MME do modelo animal; peso = rebanho + b idade (+ b2 idade^2), idade crua ou centralizada
! uso: ./condicao
! LIGAR: -llapack -lblas
program condicao
  implicit none
  integer, parameter :: r8 = selected_real_kind(15)
  real(r8), allocatable :: m(:,:), b(:)
  real(r8) :: idade(6), y(6)
  integer :: reb(6), k, animal, sexo
  open(10, file='pesos.txt', status='old')
  do k = 1, 6
     read(10, *) animal, reb(k), sexo, y(k), idade(k)
  end do
  close(10)
  print '(a)', 'modelo              condicao   digitos   ultimo coef. (dupla)   (simples)'
  call montar_mme(m, b);                   call relatar('MME modelo animal ', m, b)
  call minimos(idade, 1, m, b);            call relatar('idade crua        ', m, b)
  call minimos(idade - 200, 1, m, b);      call relatar('idade centralizada', m, b)
  call minimos(idade, 2, m, b);            call relatar('idade + idade^2   ', m, b)
  call minimos(idade - 200, 2, m, b);      call relatar('idem centralizada ', m, b)
contains
  subroutine minimos(t, grau, m, b)        ! X = [rebanho1, rebanho2, t, t^2]; M = X'X, b = X'y
    real(r8), intent(in) :: t(:)
    integer, intent(in) :: grau
    real(r8), allocatable, intent(out) :: m(:,:), b(:)
    real(r8) :: x(6, 2 + grau)
    integer :: i
    x = 0
    do i = 1, 6
       x(i, reb(i)) = 1; x(i, 3) = t(i)
       if (grau == 2) x(i, 4) = t(i)**2
    end do
    m = matmul(transpose(x), x); b = matmul(transpose(x), y)
  end subroutine
  subroutine relatar(nome, m, b)
    character(len=*), intent(in) :: nome
    real(r8), intent(in) :: m(:,:), b(:)
    real(r8) :: a(size(b), size(b)), w(size(b)), trab(100), x(size(b), 1), kappa
    real :: a4(size(b), size(b)), x4(size(b), 1)
    integer :: n, info, info4
    n = size(b)
    a = m
    call dsyev('N', 'U', n, a, n, w, trab, 100, info)    ! autovalores
    kappa = w(n) / w(1)
    a = m; x(:, 1) = b
    call dposv('U', n, 1, a, n, x, n, info)               ! Cholesky em dupla
    a4 = real(m); x4(:, 1) = real(b)
    call sposv('U', n, 1, a4, n, x4, n, info4)            ! Cholesky em simples
    if (info4 == 0) then
       print '(a,es11.2,f9.1,f17.6,f16.6)', nome, kappa, log10(kappa), x(n, 1), x4(n, 1)
    else
       print '(a,es11.2,f9.1,f17.6,a)', nome, kappa, log10(kappa), x(n, 1), '      falhou (pivo <= 0)'
    end if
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
end program condicao
