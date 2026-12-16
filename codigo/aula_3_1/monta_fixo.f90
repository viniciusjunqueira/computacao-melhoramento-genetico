! Aula 3.1 - X'X e X'y montados direto dos registros (sem formar X)
! modelo: peso = rebanho + sexo + residuo
! LIGAR: -llapack -lblas
program monta_fixo
  implicit none
  integer, parameter :: r8 = selected_real_kind(15), nef = 2
  integer :: col_efeito(nef) = [2, 3]        ! colunas de rebanho e sexo em pesos.txt
  character(len=2) :: nome(4) = ['h1', 'h2', 'M ', 'F ']
  real(r8), allocatable :: dados(:,:), xtx(:,:), xty(:), a(:,:), b(:), sol_r(:), sol_g(:)
  integer :: nlev(nef), desloc(nef), neq, nreg, i, e1, e2, p1, p2, status
  ! etapa 1: ler os registros e descobrir o numero de niveis de cada efeito
  open(10, file='pesos.txt', status='old')
  nreg = 0
  do
     read(10, *, iostat=status)
     if (status /= 0) exit
     nreg = nreg + 1
  end do
  allocate(dados(nreg, 5)); rewind(10)
  do i = 1, nreg
     read(10, *) dados(i, :)
  end do
  close(10)
  do e1 = 1, nef
     nlev(e1) = nint(maxval(dados(:, col_efeito(e1))))
  end do
  ! etapa 2: deslocamentos -> posicao global = deslocamento do efeito + nivel
  desloc(1) = 0
  do e1 = 2, nef
     desloc(e1) = desloc(e1 - 1) + nlev(e1 - 1)
  end do
  neq = desloc(nef) + nlev(nef)
  ! etapa 3: cada registro soma 1 em (p1, p2) para todos os pares de efeitos
  allocate(xtx(neq, neq), xty(neq)); xtx = 0; xty = 0
  do i = 1, nreg
     do e1 = 1, nef
        p1 = desloc(e1) + nint(dados(i, col_efeito(e1)))
        xty(p1) = xty(p1) + dados(i, 4)
        do e2 = 1, nef
           p2 = desloc(e2) + nint(dados(i, col_efeito(e2)))
           xtx(p1, p2) = xtx(p1, p2) + 1
        end do
     end do
  end do
  print '(a)', "X'X e X'y:"
  do i = 1, neq
     print '(a4,4f6.0,f9.0)', nome(i), xtx(i, :), xty(i)
  end do
  print '(a,i0,a,i0)', 'equacoes: ', neq, '   posto: ', posto(xtx)
  ! etapa 4a: restricao -> zerar o ultimo nivel (F) e resolver o sistema 3 x 3
  allocate(sol_r(neq)); sol_r = 0
  a = xtx(1:neq-1, 1:neq-1); b = xty(1:neq-1)
  call resolver(a, b); sol_r(1:neq-1) = b
  ! etapa 4b: inversa generalizada (Moore-Penrose) pela decomposicao espectral
  sol_g = matmul(ginv(xtx), xty)
  print '(a)', 'solucoes:          h1        h2         M         F'
  print '(a,4f10.2)', 'restricao F=0', sol_r
  print '(a,4f10.2)', 'inversa gen. ', sol_g
  print '(a)', 'estimaveis:     h1-h2      M-F      h1+M'
  print '(a,3f10.2)', 'restricao F=0', contrastes(sol_r)
  print '(a,3f10.2)', 'inversa gen. ', contrastes(sol_g)
contains
  function contrastes(s) result(c)
    real(r8), intent(in) :: s(:)
    real(r8) :: c(3)
    c = [s(1) - s(2), s(3) - s(4), s(1) + s(3)]
  end function contrastes

  subroutine resolver(a, b)                  ! Cholesky da LAPACK (Aula 1.5)
    real(r8), intent(inout) :: a(:,:), b(:)
    integer :: info
    call dposv('L', size(b), 1, a, size(b), b, size(b), info)
    if (info /= 0) stop 'sistema singular'
  end subroutine resolver

  subroutine autovalores(m, w, v)            ! m = V diag(w) V'
    real(r8), intent(in) :: m(:,:)
    real(r8), allocatable, intent(out) :: w(:), v(:,:)
    real(r8) :: trab(200)
    integer :: info
    v = m; allocate(w(size(m, 1)))
    call dsyev('V', 'L', size(m, 1), v, size(m, 1), w, trab, size(trab), info)
  end subroutine autovalores

  integer function posto(m)
    real(r8), intent(in) :: m(:,:)
    real(r8), allocatable :: w(:), v(:,:)
    call autovalores(m, w, v)
    posto = count(w > 1.0e-8_r8 * maxval(w))
  end function posto

  function ginv(m) result(g)                 ! inverte so os autovalores nao nulos
    real(r8), intent(in) :: m(:,:)
    real(r8) :: g(size(m, 1), size(m, 1))
    real(r8), allocatable :: w(:), v(:,:)
    integer :: k
    call autovalores(m, w, v)
    g = 0
    do k = 1, size(w)
       if (w(k) > 1.0e-8_r8 * maxval(w)) g = g + spread(v(:, k), 2, size(w)) * spread(v(:, k), 1, size(w)) / w(k)
    end do
  end function ginv
end program monta_fixo
