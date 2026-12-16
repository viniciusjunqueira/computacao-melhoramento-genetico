! Aula 4.2 - caracteristicas ausentes (codigo 0) e modelos diferentes por caracteristica
! uso: ./ausentes mesmo   (rebanho + sexo nas duas)
!      ./ausentes idade   (idade a desmama, centralizada, so no peso a desmama)
! LIGAR: -llapack -lblas
program ausentes
  implicit none
  integer, parameter :: r8 = selected_real_kind(15), t = 2
  real(r8) :: r0(t, t), rinv(t, t, 2**t - 1), y(t), v(5, t)
  real(r8), allocatable :: lhs(:,:), rhs(:)
  logical :: no_modelo(5, t)
  integer :: reg(4), status, nl, neq, cod, i, j, k1, k2, p1, p2, k
  character(len=8) :: modelo
  character(len=2) :: nome(5) = ['h1', 'h2', 'M ', 'F ', 'b ']
  call get_command_argument(1, modelo)
  nl = 4
  no_modelo = .true.
  if (modelo == 'idade') then
     nl = 5                                ! 5o nivel global: a covariavel idade
     no_modelo(5, 2) = .false.             ! nao existe no peso ao ano
  end if
  neq = nl * t
  r0 = reshape([300, 150, 150, 600], [2, 2])
  ! tabela de inversas, uma por padrao de presenca (bit k = caracteristica k presente)
  print '(a)', 'padrao  R^-1 x 10^4'
  do cod = 1, 2**t - 1
     rinv(:, :, cod) = inversa_padrao(r0, cod)
     print '(i4,a,4f9.2)', cod, '  ', 1.0e4_r8 * rinv(:, :, cod)
  end do
  allocate(lhs(neq, neq), rhs(neq)); lhs = 0; rhs = 0
  open(10, file='dados_mc.txt', status='old')
  do
     read(10, *, iostat=status) reg, y
     if (status /= 0) exit
     cod = 0
     do k = 1, t
        if (y(k) /= 0) cod = cod + 2**(k-1)        ! 0 = nao medido
     end do
     v = 0                                         ! valor de cada nivel em cada caract.
     v(reg(2), :) = 1; v(2 + reg(3), :) = 1
     if (nl == 5) v(5, :) = reg(4) - 200.0_r8
     where (.not. no_modelo(1:nl, :)) v(1:nl, :) = 0  ! efeito ausente: pular
     do i = 1, nl
        do k1 = 1, t
           if (v(i, k1) == 0) cycle
           p1 = (i - 1) * t + k1
           rhs(p1) = rhs(p1) + v(i, k1) * dot_product(rinv(k1, :, cod), y)
           do j = 1, nl
              do k2 = 1, t
                 if (v(j, k2) == 0) cycle
                 p2 = (j - 1) * t + k2
                 lhs(p1, p2) = lhs(p1, p2) + v(i, k1) * v(j, k2) * rinv(k1, k2, cod)
              end do
           end do
        end do
     end do
  end do
  close(10)
  ! equacoes vazias e restricao (F = 0): diagonal 1 e lado direito 0
  do p1 = 1, neq
     if (all(lhs(p1, :) == 0) .or. p1 == 7 .or. p1 == 8) then
        if (all(lhs(p1, :) == 0)) print '(a,a,a,i1)', 'equacao vazia: ', trim(nome((p1-1)/t+1)), '-', p1-((p1-1)/t)*t
        lhs(p1, :) = 0; lhs(:, p1) = 0; lhs(p1, p1) = 1; rhs(p1) = 0
     end if
  end do
  call resolver(lhs, rhs)
  print '(a)', 'solucoes:     desmama       ano'
  do i = 1, nl
     print '(a6,2f13.2)', nome(i), rhs((i-1)*t+1:i*t)
  end do
contains
  function inversa_padrao(r0, cod) result(ri)       ! inverte so a submatriz presente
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

  subroutine resolver(a, b)
    real(r8), intent(in) :: a(:,:)
    real(r8), intent(inout) :: b(:)
    real(r8) :: c(size(b), size(b))
    integer :: info
    c = a
    call dposv('L', size(b), 1, c, size(b), b, size(b), info)
    if (info /= 0) stop 'sistema singular'
  end subroutine resolver
end program ausentes
