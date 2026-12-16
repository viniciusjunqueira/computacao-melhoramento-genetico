! Aula 3.2 - montagem com efeitos de classe, covariaveis e covariaveis aninhadas
! uso: ./monta_modelo ano | cov | cov_c | aninhada
! LIGAR: -llapack -lblas
program monta_modelo
  implicit none
  integer, parameter :: r8 = selected_real_kind(15)
  type efeito
     character(len=6) :: tipo = 'classe'   ! 'classe' ou 'cov'
     integer  :: coluna                     ! coluna dos dados
     integer  :: aninh = 0                  ! coluna do efeito de aninhamento (0 = nenhum)
     real(r8) :: centro = 0                 ! valor subtraido da covariavel
     integer  :: nlev = 0, desloc = 0
  end type efeito
  type(efeito), allocatable :: ef(:)
  real(r8), allocatable :: dados(:,:), xtx(:,:), xty(:), a(:,:), b(:)
  real(r8) :: v(10)
  integer :: p(10), nreg, neq, i, e, f, status, info
  character(len=10) :: modelo
  call get_command_argument(1, modelo)
  ! colunas: 1 animal, 2 rebanho, 3 sexo, 4 peso, 5 idade, 6 ano (inventado: exercicio 3.1)
  select case (modelo)
  case ('ano');      ef = [efeito(coluna=2), efeito(coluna=3), efeito(coluna=6)]
  case ('cov');      ef = [efeito(coluna=2), efeito(tipo='cov', coluna=5)]
  case ('cov_c');    ef = [efeito(coluna=2), efeito(tipo='cov', coluna=5, centro=200)]
  case ('aninhada'); ef = [efeito(coluna=2), efeito(tipo='cov', coluna=5, aninh=3)]
  case default;      stop 'uso: monta_modelo ano | cov | cov_c | aninhada'
  end select
  open(10, file='pesos.txt', status='old')
  nreg = 0
  do
     read(10, *, iostat=status)
     if (status /= 0) exit
     nreg = nreg + 1
  end do
  allocate(dados(nreg, 6)); rewind(10)
  do i = 1, nreg
     read(10, *) dados(i, 1:5)
  end do
  close(10)
  dados(:, 6) = [1, 2, 1, 2, 2, 1]
  ! niveis: classe -> maior codigo; covariavel -> 1, ou niveis do aninhamento
  do e = 1, size(ef)
     if (ef(e)%tipo == 'classe') then
        ef(e)%nlev = nint(maxval(dados(:, ef(e)%coluna)))
     else if (ef(e)%aninh > 0) then
        ef(e)%nlev = nint(maxval(dados(:, ef(e)%aninh)))
     else
        ef(e)%nlev = 1
     end if
     if (e > 1) ef(e)%desloc = ef(e-1)%desloc + ef(e-1)%nlev
  end do
  neq = ef(size(ef))%desloc + ef(size(ef))%nlev
  allocate(xtx(neq, neq), xty(neq)); xtx = 0; xty = 0
  do i = 1, nreg
     ! posicao e valor de cada efeito neste registro
     do e = 1, size(ef)
        if (ef(e)%tipo == 'classe') then
           p(e) = ef(e)%desloc + nint(dados(i, ef(e)%coluna)); v(e) = 1
        else
           p(e) = ef(e)%desloc + 1
           if (ef(e)%aninh > 0) p(e) = ef(e)%desloc + nint(dados(i, ef(e)%aninh))
           v(e) = dados(i, ef(e)%coluna) - ef(e)%centro
        end if
     end do
     do e = 1, size(ef)
        xty(p(e)) = xty(p(e)) + v(e) * dados(i, 4)
        do f = 1, size(ef)
           xtx(p(e), p(f)) = xtx(p(e), p(f)) + v(e) * v(f)
        end do
     end do
  end do
  print '(2a)', 'modelo: ', trim(modelo)
  do i = 1, neq
     print '(*(f10.0))', xtx(i, :), xty(i)
  end do
  print '(a,i0,a,i0)', 'equacoes: ', neq, '   posto: ', posto(xtx)
  if (posto(xtx) < neq) stop
  a = xtx; b = xty
  call dposv('L', neq, 1, a, neq, b, neq, info)
  print '(a,*(f10.2))', 'solucao: ', b
contains
  integer function posto(m)
    real(r8), intent(in) :: m(:,:)
    real(r8) :: w(size(m, 1)), c(size(m, 1), size(m, 1)), trab(200)
    integer :: info
    c = m
    call dsyev('N', 'L', size(m, 1), c, size(m, 1), w, trab, size(trab), info)
    posto = count(w > 1.0e-10_r8 * maxval(w))
  end function posto
end program monta_modelo
