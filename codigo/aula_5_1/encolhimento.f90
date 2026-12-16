! Aula 5.1 - efeito aleatorio nao correlacionado: soma-se alfa na diagonal
! modelo: peso = mu + rebanho (aleatorio) + residuo;  alfa = var(e) / var(rebanho)
program encolhimento
  implicit none
  integer, parameter :: r8 = selected_real_kind(15)
  real(r8) :: dados(6, 5), lhs(3, 3), rhs(3), sol(3), alfas(4) = [0.0_r8, 1.0_r8, 3.0_r8, 10.0_r8]
  integer :: i, j, r
  open(10, file='pesos.txt', status='old')
  do i = 1, 6
     read(10, *) dados(i, :)
  end do
  close(10)
  print '(a)', '   alfa        mu       u1       u2'
  do j = 1, size(alfas)
     lhs = 0; rhs = 0
     do i = 1, 6                                   ! equacoes: mu, u1, u2
        r = 1 + nint(dados(i, 2))
        lhs(1, 1) = lhs(1, 1) + 1; lhs(1, r) = lhs(1, r) + 1
        lhs(r, 1) = lhs(r, 1) + 1; lhs(r, r) = lhs(r, r) + 1
        rhs(1) = rhs(1) + dados(i, 4); rhs(r) = rhs(r) + dados(i, 4)
     end do
     lhs(2, 2) = lhs(2, 2) + alfas(j)              ! a unica mudanca: + alfa
     lhs(3, 3) = lhs(3, 3) + alfas(j)
     if (alfas(j) == 0) then                       ! minimos quadrados: posto 2
        lhs(1, :) = 0; lhs(:, 1) = 0; lhs(1, 1) = 1; rhs(1) = 0
     end if
     sol = resolver(lhs, rhs)
     if (alfas(j) == 0) then                       ! mostrar como desvios da media
        sol(1) = sum(sol(2:3)) / 2; sol(2:3) = sol(2:3) - sol(1)
     end if
     print '(f7.1,3f9.2)', alfas(j), sol
  end do
contains
  function resolver(a, b) result(x)                ! Gauss sem pivoteamento (3 x 3)
    real(r8), intent(in) :: a(:,:), b(:)
    real(r8) :: x(size(b)), m(size(b), size(b) + 1), f
    integer :: n, i, k
    n = size(b); m(:, 1:n) = a; m(:, n+1) = b
    do k = 1, n - 1
       do i = k + 1, n
          f = m(i, k) / m(k, k)
          m(i, k:) = m(i, k:) - f * m(k, k:)
       end do
    end do
    do i = n, 1, -1
       x(i) = (m(i, n+1) - dot_product(m(i, i+1:n), x(i+1:n))) / m(i, i)
    end do
  end function resolver
end program encolhimento
