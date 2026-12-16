! Aula 8.1 - Jacobi, Gauss-Seidel e SOR nas MME do modelo animal (Aula 5.3)
! matriz guardada em IJA com as linhas inteiras (as duas metades): cada iteracao
! percorre uma linha por equacao
! uso: ./iterativos jacobi | gs | sor 1.2      (acrescente "historico" para ver o criterio)
program iterativos
  implicit none
  integer, parameter :: r8 = selected_real_kind(15)
  real(r8), allocatable :: m(:,:), b(:), a(:), diag(:), x(:), velho(:)
  integer, allocatable :: ia(:), ja(:)
  real(r8) :: omega, crit, soma, gs
  integer :: n, i, j, k, rodada, nnz, nargs
  character(len=10) :: metodo, arg
  logical :: historico
  call get_command_argument(1, metodo)
  omega = 1; historico = .false.
  nargs = command_argument_count()
  do i = 2, nargs
     call get_command_argument(i, arg)
     if (arg == 'historico') then
        historico = .true.
     else
        read(arg, *) omega
     end if
  end do
  call montar_mme(m, b); n = size(b)
  nnz = count(m /= 0)                                         ! IJA com linhas inteiras
  allocate(ia(n + 1), ja(nnz), a(nnz), diag(n), x(n), velho(n))
  k = 0; ia(1) = 1
  do i = 1, n
     do j = 1, n
        if (m(i, j) /= 0) then
           k = k + 1; ja(k) = j; a(k) = m(i, j)
           if (j == i) diag(i) = a(k)                        ! guardar a diagonal a parte
        end if
     end do
     ia(i + 1) = k + 1
  end do
  x = 0
  if (.not. historico) print '(a)', 'rodada      h1       h2       a1       a2       a3'
  do rodada = 1, 10000
     velho = x
     do i = 1, n
        soma = 0
        do k = ia(i), ia(i + 1) - 1
           if (ja(k) == i) cycle
           if (metodo == 'jacobi') then
              soma = soma + a(k) * velho(ja(k))               ! so valores da rodada anterior
           else
              soma = soma + a(k) * x(ja(k))                   ! valores novos assim que prontos
           end if
        end do
        gs = (b(i) - soma) / diag(i)
        if (metodo == 'sor') then
           x(i) = x(i) + omega * (gs - x(i))
        else
           x(i) = gs
        end if
     end do
     crit = sum((x - velho)**2) / sum(x**2)
     if (historico) print '(i5,es12.3)', rodada, crit
     if (.not. historico .and. rodada <= 3) print '(i4,5f9.2)', rodada, x(1:5)
     if (crit < 1e-8_r8) exit
  end do
  if (historico) stop
  print '(a,a,a,f4.2,a,i5,a)', 'metodo ', trim(metodo), ' (omega ', omega, '): ', rodada, ' rodadas'
  print '(a)', 'solucao:'
  print '(8f8.2)', x
  print '(a,es9.2)', 'residuo relativo |b - Mx| / |b|:', sqrt(sum((b - matmul(m, x))**2) / sum(b**2))
contains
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
end program iterativos
