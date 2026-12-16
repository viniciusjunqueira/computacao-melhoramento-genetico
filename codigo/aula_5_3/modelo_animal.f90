! Aula 5.3 - modelo animal: peso = rebanho + animal + residuo
! uso: ./modelo_animal alfa pedigree   (ex.: ./modelo_animal 3 pedigree.txt)
! etapa 1: registros -> X'X, X'Z, Z'Z, X'y, Z'y;  etapa 2: pedigree -> + alfa * A^-1
! LIGAR: -llapack -lblas
program modelo_animal
  implicit none
  integer, parameter :: r8 = selected_real_kind(15), nreb = 2
  real(r8), parameter :: sigma2e = 300            ! sigma2a = sigma2e / alfa
  integer, allocatable :: pai(:), mae(:)
  real(r8), allocatable :: lhs(:,:), rhs(:), c(:,:), sol(:), f(:)
  real(r8) :: alfa, y, pev, acur, sigma2a
  integer :: nanim, neq, i, animal, reb, sexo, status, pr, pa
  character(len=200) :: arg, arquivo
  call get_command_argument(1, arg); read(arg, *) alfa
  sigma2a = sigma2e / alfa
  call get_command_argument(2, arquivo)
  call ler_pedigree(trim(arquivo), nanim, pai, mae)
  f = endogamia(pai, mae)
  neq = nreb + nanim                       ! rebanhos primeiro, depois animais
  allocate(lhs(neq, neq), rhs(neq)); lhs = 0; rhs = 0
  ! etapa 1: cada registro soma 1 nos pares (rebanho, animal), como no Modulo 3
  open(10, file='pesos.txt', status='old')
  do
     read(10, *, iostat=status) animal, reb, sexo, y
     if (status /= 0) exit
     pr = reb; pa = nreb + animal
     lhs(pr, pr) = lhs(pr, pr) + 1; lhs(pr, pa) = lhs(pr, pa) + 1
     lhs(pa, pr) = lhs(pa, pr) + 1; lhs(pa, pa) = lhs(pa, pa) + 1
     rhs(pr) = rhs(pr) + y;        rhs(pa) = rhs(pa) + y
  end do
  close(10)
  ! etapa 2: cada animal do pedigree soma alfa * (pacote de A^-1), como na Aula 5.2
  do i = 1, nanim
     call contribuicao(i, pai(i), mae(i), f, alfa, nreb, lhs)
  end do
  ! resolver pela inversa (sistema pequeno): a diagonal da inversa da o PEV
  c = inversa(lhs)
  sol = matmul(c, rhs)
  print '(a,f5.2,a,2f9.2)', 'alfa =', alfa, '   rebanhos:', sol(1:nreb)
  print '(a)', 'animal    F     valor genetico   PEV    acuracia'
  do i = 1, nanim
     pev = c(nreb + i, nreb + i) * sigma2e
     acur = sqrt(max(0.0_r8, 1 - pev / ((1 + f(i)) * sigma2a)))
     print '(i5,f8.4,f13.2,f11.2,f9.2)', i, f(i), sol(nreb + i), pev, acur
  end do
contains
  subroutine contribuicao(i, p, m, f, alfa, desl, lhs)   ! alfa * k * v v'
    integer, intent(in) :: i, p, m, desl
    real(r8), intent(in) :: f(:), alfa
    real(r8), intent(inout) :: lhs(:,:)
    integer :: ind(3), n, k1, k2
    real(r8) :: v(3), d
    n = 1; ind(1) = i; v(1) = 1
    d = 1
    if (p > 0) then
       n = n + 1; ind(n) = p; v(n) = -0.5_r8; d = d - 0.25_r8 * (1 + f(p))
    end if
    if (m > 0) then
       n = n + 1; ind(n) = m; v(n) = -0.5_r8; d = d - 0.25_r8 * (1 + f(m))
    end if
    do k1 = 1, n
       do k2 = 1, n
          lhs(desl + ind(k1), desl + ind(k2)) = lhs(desl + ind(k1), desl + ind(k2)) &
                                              + alfa * v(k1) * v(k2) / d
       end do
    end do
  end subroutine contribuicao

  function endogamia(pai, mae) result(f)    ! metodo tabular (so para pedigrees pequenos)
    integer, intent(in) :: pai(:), mae(:)
    real(r8) :: f(size(pai)), a(0:size(pai), 0:size(pai))
    integer :: i, j
    a = 0
    do i = 1, size(pai)
       do j = 1, i - 1
          a(j, i) = 0.5_r8 * (a(j, pai(i)) + a(j, mae(i))); a(i, j) = a(j, i)
       end do
       a(i, i) = 1 + 0.5_r8 * a(pai(i), mae(i))
       f(i) = a(i, i) - 1
    end do
  end function endogamia

  subroutine ler_pedigree(nome, n, pai, mae)
    character(*), intent(in) :: nome
    integer, intent(out) :: n
    integer, allocatable, intent(out) :: pai(:), mae(:)
    integer :: id, status, i
    open(11, file=nome, status='old')
    n = 0
    do
       read(11, *, iostat=status)
       if (status /= 0) exit
       n = n + 1
    end do
    allocate(pai(n), mae(n)); rewind(11)
    do i = 1, n
       read(11, *) id, pai(i), mae(i)
       if (id /= i .or. pai(i) >= i .or. mae(i) >= i) stop 'pedigree fora de ordem'
    end do
    close(11)
  end subroutine ler_pedigree

  function inversa(m) result(mi)
    real(r8), intent(in) :: m(:,:)
    real(r8) :: mi(size(m,1), size(m,1)), trab(64 * size(m,1))
    integer :: ipiv(size(m,1)), info
    mi = m
    call dgetrf(size(m,1), size(m,1), mi, size(m,1), ipiv, info)
    if (info /= 0) stop 'matriz singular'
    call dgetri(size(m,1), mi, size(m,1), ipiv, trab, size(trab), info)
  end function inversa
end program modelo_animal
