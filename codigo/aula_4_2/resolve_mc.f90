! Aula 4.2 - resposta do exercicio 4.1: resolver o sistema de 2 caracteristicas
! (animais 1, 2, 4 e 5) e comparar com cada caracteristica sozinha
! LIGAR: -llapack -lblas
program resolve_mc
  implicit none
  integer, parameter :: r8 = selected_real_kind(15), t = 2, nl = 4
  real(r8) :: r0(t, t), r0i(t, t), y(t), lhs(nl*t, nl*t), rhs(nl*t), x(nl)
  real(r8) :: xtx(nl, nl), xty(nl, t)
  integer :: reg(3), status, i, j, k
  r0 = reshape([300, 150, 150, 600], [2, 2])
  r0i = reshape([r0(2,2), -r0(2,1), -r0(1,2), r0(1,1)], [2, 2]) / (r0(1,1)*r0(2,2) - r0(1,2)**2)
  lhs = 0; rhs = 0; xtx = 0; xty = 0
  open(10, file='completos.txt', status='old')
  do
     read(10, *, iostat=status) reg, y
     if (status /= 0) exit
     x = 0; x(reg(2)) = 1; x(2 + reg(3)) = 1          ! rebanho e sexo
     do i = 1, nl                                     ! ordenacao por efeito
        if (x(i) == 0) cycle
        rhs((i-1)*t+1:i*t) = rhs((i-1)*t+1:i*t) + matmul(r0i, y)
        do j = 1, nl
           if (x(j) /= 0) lhs((i-1)*t+1:i*t, (j-1)*t+1:j*t) = lhs((i-1)*t+1:i*t, (j-1)*t+1:j*t) + r0i
        end do
     end do
     xtx = xtx + spread(x, 2, nl) * spread(x, 1, nl)  ! uma caracteristica: X'X e X'y
     do k = 1, t
        xty(:, k) = xty(:, k) + x * y(k)
     end do
  end do
  close(10)
  call restricao(lhs, rhs, [7, 8])                    ! F = 0 nas duas caracteristicas
  call resolver(lhs, rhs)
  print '(a)', 'conjunta (2 caract.):    h1        h2        M        F'
  print '(a,4f10.2)', '  desmama     ', rhs(1::2)
  print '(a,4f10.2)', '  ano         ', rhs(2::2)
  do k = 1, t
     call restricao(xtx, xty(:, k), [4])
  end do
  print '(a)', 'cada uma sozinha:'
  do k = 1, t
     block
       real(r8) :: a(nl, nl), b(nl)
       a = xtx; b = xty(:, k)
       call resolver(a, b)
       if (k == 1) then
          print '(a,4f10.2)', '  desmama     ', b
       else
          print '(a,4f10.2)', '  ano         ', b
       end if
     end block
  end do
contains
  subroutine restricao(a, b, eqs)                     ! equacao p: diagonal 1, resto 0
    real(r8), intent(inout) :: a(:,:), b(:)
    integer, intent(in) :: eqs(:)
    integer :: p
    do p = 1, size(eqs)
       a(eqs(p), :) = 0; a(:, eqs(p)) = 0; a(eqs(p), eqs(p)) = 1; b(eqs(p)) = 0
    end do
  end subroutine restricao

  subroutine resolver(a, b)
    real(r8), intent(in) :: a(:,:)
    real(r8), intent(inout) :: b(:)
    real(r8) :: c(size(b), size(b))
    integer :: info
    c = a
    call dposv('L', size(b), 1, c, size(b), b, size(b), info)
    if (info /= 0) stop 'sistema singular'
  end subroutine resolver
end program resolve_mc
