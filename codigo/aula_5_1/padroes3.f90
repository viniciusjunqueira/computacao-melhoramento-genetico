! Aula 5.1 - resposta do exercicio 4.2: os 7 padroes de presenca com 3 caracteristicas
! LIGAR: -llapack -lblas
program padroes3
  implicit none
  integer, parameter :: r8 = selected_real_kind(15), t = 3
  real(r8) :: r0(t, t), ri(t, t)
  integer :: cod, k
  character(len=t) :: bits
  r0 = reshape([300, 150, 50, 150, 600, 100, 50, 100, 200], [3, 3])
  print '(a)', 'codigo  bits   R^-1 x 10^4 (linha a linha)'
  do cod = 1, 2**t - 1
     do k = 1, t                                  ! bit k-1 -> caracteristica k
        bits(t-k+1:t-k+1) = merge('1', '0', btest(cod, k - 1))
     end do
     ri = inversa_padrao(r0, cod)
     print '(i4,4x,a,3x,3f8.2,a,3f8.2,a,3f8.2)', cod, bits, 1.0e4_r8 * ri(1, :), ' |', &
           1.0e4_r8 * ri(2, :), ' |', 1.0e4_r8 * ri(3, :)
  end do
contains
  function inversa_padrao(r0, cod) result(ri)     ! a mesma funcao da Aula 4.2
    real(r8), intent(in) :: r0(:,:)
    integer, intent(in) :: cod
    real(r8) :: ri(size(r0,1), size(r0,1))
    real(r8), allocatable :: sub(:,:)
    integer :: idx(size(r0,1)), n, k, info, ipiv(size(r0,1))
    real(r8) :: trab(64)
    n = 0
    do k = 1, size(r0, 1)
       if (btest(cod, k - 1)) then
          n = n + 1; idx(n) = k
       end if
    end do
    sub = r0(idx(1:n), idx(1:n))
    call dgetrf(n, n, sub, n, ipiv, info)
    call dgetri(n, sub, n, ipiv, trab, size(trab), info)
    ri = 0
    ri(idx(1:n), idx(1:n)) = sub
  end function inversa_padrao
end program padroes3
