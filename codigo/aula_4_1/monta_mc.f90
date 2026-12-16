! Aula 4.1 - equacoes de minimos quadrados para 2 caracteristicas
! modelo para as duas: peso = rebanho + sexo + residuo;  Var(e) = I (x) R0
! uso: ./monta_mc efeito   ou   ./monta_mc caract   (ordenacao das equacoes)
program monta_mc
  implicit none
  integer, parameter :: r8 = selected_real_kind(15), nef = 2, t = 2
  integer :: col_efeito(nef) = [2, 3], nlev(nef) = [2, 2], desloc(nef) = [0, 2]
  real(r8) :: r0(t, t), r0i(t, t), y(t)
  real(r8), allocatable :: lhs(:,:), rhs(:)
  integer :: neq1, neq, i, e1, e2, k1, k2, n1, n2, p1, p2, status, reg(3)
  character(len=10) :: ordem
  call get_command_argument(1, ordem)
  if (ordem /= 'caract') ordem = 'efeito'
  r0 = reshape([300, 150, 150, 600], [2, 2])
  r0i = inversa2(r0)
  print '(a)', 'R0^-1 x 10^4:'
  print '(2f9.2)', (1.0e4_r8 * r0i(i, :), i = 1, t)
  neq1 = desloc(nef) + nlev(nef)          ! equacoes por caracteristica
  neq = neq1 * t
  allocate(lhs(neq, neq), rhs(neq)); lhs = 0; rhs = 0
  open(10, file='completos.txt', status='old')
  do
     read(10, *, iostat=status) reg, y
     if (status /= 0) exit
     do e1 = 1, nef
        n1 = desloc(e1) + reg(col_efeito(e1))
        do k1 = 1, t
           p1 = pos(n1, k1)
           rhs(p1) = rhs(p1) + dot_product(r0i(k1, :), y)    ! bloco R0^-1 y
           do e2 = 1, nef
              n2 = desloc(e2) + reg(col_efeito(e2))
              do k2 = 1, t
                 p2 = pos(n2, k2)
                 lhs(p1, p2) = lhs(p1, p2) + r0i(k1, k2)     ! bloco R0^-1
              end do
           end do
        end do
     end do
  end do
  close(10)
  print '(a,a,a)', 'ordenacao por ', trim(ordem), ' - X''R^-1X x 10^4 | X''R^-1y'
  do i = 1, neq
     print '(a5,8f7.1,a,f8.4)', rotulo(i), 1.0e4_r8 * lhs(i, :), ' |', rhs(i)
  end do
contains
  integer function pos(nivel, k)          ! nivel global (1..neq1), caracteristica k
    integer, intent(in) :: nivel, k
    if (ordem == 'efeito') then
       pos = (nivel - 1) * t + k
    else
       pos = (k - 1) * neq1 + nivel
    end if
  end function pos

  character(len=5) function rotulo(p)
    integer, intent(in) :: p
    character(len=2) :: nome(4) = ['h1', 'h2', 'M ', 'F ']
    integer :: nivel, k
    if (ordem == 'efeito') then
       nivel = (p - 1) / t + 1; k = p - (nivel - 1) * t
    else
       k = (p - 1) / neq1 + 1; nivel = p - (k - 1) * neq1
    end if
    write(rotulo, '(a,a,i1)') trim(nome(nivel)), '-', k
  end function rotulo

  function inversa2(m) result(mi)
    real(r8), intent(in) :: m(2, 2)
    real(r8) :: mi(2, 2)
    mi = reshape([m(2,2), -m(2,1), -m(1,2), m(1,1)], [2, 2]) / (m(1,1)*m(2,2) - m(1,2)*m(2,1))
  end function inversa2
end program monta_mc
