! Aula 7.2 - inversao esparsa (recursao de Takahashi): elementos da inversa so nas
! posicoes nao nulas de L, de tras para frente, a partir de M = L D L'
! uso: ./inversa_esparsa      (diagonal -> PEV, como na Aula 5.3)
program inversa_esparsa
  implicit none
  integer, parameter :: r8 = selected_real_kind(15)
  real(r8), allocatable :: m(:,:), b(:), l(:,:), d(:), z(:,:), cheia(:,:), e(:)
  logical, allocatable :: padrao(:,:)
  integer :: n, i, j, k, calculados
  call montar_mme(m, b); n = size(b)
  allocate(l(n, n), d(n), z(n, n), padrao(n, n), cheia(n, n), e(n)); l = 0
  do j = 1, n                                       ! LDL'
     d(j) = m(j, j) - sum(l(j, 1:j-1)**2 * d(1:j-1))
     l(j, j) = 1
     do i = j + 1, n
        l(i, j) = (m(i, j) - sum(l(i, 1:j-1) * l(j, 1:j-1) * d(1:j-1))) / d(j)
     end do
  end do
  padrao = abs(l) > 1e-12_r8                        ! inclui a diagonal
  z = 0; calculados = 0
  do j = n, 1, -1                                   ! colunas de tras para frente
     do i = n, j + 1, -1                            ! fora da diagonal, so no padrao de L
        if (.not. padrao(i, j)) cycle
        do k = j + 1, n
           if (padrao(k, j)) z(i, j) = z(i, j) - l(k, j) * z(max(i, k), min(i, k))
        end do
        calculados = calculados + 1
     end do
     z(j, j) = 1 / d(j)                             ! diagonal
     do k = j + 1, n
        if (padrao(k, j)) z(j, j) = z(j, j) - l(k, j) * z(k, j)
     end do
     calculados = calculados + 1
  end do
  do j = 1, n                                       ! inversa cheia, so para conferir
     e = 0; e(j) = 1
     cheia(:, j) = resolver(e)
  end do
  print '(a,i3,a,i3)', 'elementos calculados:', calculados, '   triangulo inteiro:', n * (n + 1) / 2
  print '(a)', 'diagonal (esparsa):'
  print '(8f8.5)', (z(i, i), i = 1, n)
  print '(a)', 'diagonal (inversa cheia):'
  print '(8f8.5)', (cheia(i, i), i = 1, n)
  print '(a,es9.2)', 'maior diferenca no padrao:', maxval(abs(merge(z - cheia, 0.0_r8, padrao)))
  print '(a)', 'PEV dos animais (x 300):'
  print '(6f8.2)', (300 * z(i, i), i = 3, n)
contains
  function resolver(bb) result(x)
    real(r8), intent(in) :: bb(:)
    real(r8) :: x(size(bb)), w(size(bb))
    integer :: i
    do i = 1, n
       w(i) = bb(i) - sum(l(i, 1:i-1) * w(1:i-1))
    end do
    w = w / d
    do i = n, 1, -1
       x(i) = w(i) - sum(l(i+1:n, i) * x(i+1:n))
    end do
  end function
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
end program inversa_esparsa
