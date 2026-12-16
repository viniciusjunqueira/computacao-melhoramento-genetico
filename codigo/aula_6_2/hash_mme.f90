! Aula 6.2 - modulo hash_matriz: acumular uma matriz simetrica numa tabela hash
! (somar(i, j, valor)) e extrair no formato IJA ao final
! uso: ./hash_mme ainv   (A^-1 dos 6 animais: resposta do exercicio da Aula 6.1)
!      ./hash_mme mme    (MME do modelo animal, alfa = 3: deve dar o IJA da Aula 6.1)
module hash_matriz
  implicit none
  integer, parameter :: r8 = selected_real_kind(15)
  type tabela_hash
     integer :: m = 0, ocupados = 0, somas = 0, colisoes = 0
     integer, allocatable :: ci(:), cj(:)          ! chave (i, j); ci = 0: livre
     real(r8), allocatable :: val(:)
  end type
contains
  subroutine criar(t, m)
    type(tabela_hash), intent(out) :: t
    integer, intent(in) :: m
    t%m = m
    allocate(t%ci(0:m-1), t%cj(0:m-1), t%val(0:m-1))
    t%ci = 0; t%cj = 0; t%val = 0
  end subroutine
  subroutine somar(t, i0, j0, v)
    type(tabela_hash), intent(inout) :: t
    integer, intent(in) :: i0, j0
    real(r8), intent(in) :: v
    integer :: i, j, e
    i = min(i0, j0); j = max(i0, j0)
    t%somas = t%somas + 1
    e = mod(31 * i + j, t%m)
    do
       if (t%ci(e) == i .and. t%cj(e) == j) then      ! ja existe: soma
          t%val(e) = t%val(e) + v; return
       else if (t%ci(e) == 0) then                    ! livre: novo elemento
          if (t%ocupados + 1 > 0.8 * t%m) stop 'tabela hash cheia demais: aumente m'
          t%ci(e) = i; t%cj(e) = j; t%val(e) = v
          t%ocupados = t%ocupados + 1; return
       end if
       t%colisoes = t%colisoes + 1
       e = mod(e + 1, t%m)                            ! proxima posicao
    end do
  end subroutine
  subroutine extrair_ija(t, n, ia, ja, a)              ! ordena por (i, j) e comprime
    type(tabela_hash), intent(in) :: t
    integer, intent(in) :: n
    integer, allocatable, intent(out) :: ia(:), ja(:)
    real(r8), allocatable, intent(out) :: a(:)
    integer, allocatable :: ord(:)
    integer :: e, k, nz, i, tmp, p
    nz = t%ocupados
    allocate(ord(nz), ia(n + 1), ja(nz), a(nz))
    k = 0
    do e = 0, t%m - 1
       if (t%ci(e) > 0) then; k = k + 1; ord(k) = e; end if
    end do
    do k = 2, nz                                      ! insercao pelos enderecos
       tmp = ord(k); p = k - 1
       do while (p >= 1)
          if (.not. maior(ord(p), tmp)) exit
          ord(p + 1) = ord(p); p = p - 1
       end do
       ord(p + 1) = tmp
    end do
    ia = 0
    do k = 1, nz
       ja(k) = t%cj(ord(k)); a(k) = t%val(ord(k))
       ia(t%ci(ord(k)) + 1) = ia(t%ci(ord(k)) + 1) + 1
    end do
    ia(1) = 1
    do i = 1, n
       ia(i + 1) = ia(i + 1) + ia(i)
    end do
  contains
    logical function maior(e1, e2)
      integer, intent(in) :: e1, e2
      maior = t%ci(e1) > t%ci(e2) .or. (t%ci(e1) == t%ci(e2) .and. t%cj(e1) > t%cj(e2))
    end function
  end subroutine
end module hash_matriz

program hash_mme
  use hash_matriz
  implicit none
  type(tabela_hash) :: t
  integer :: pai(6), mae(6), i, nreb, animal, reb, sexo, status, n
  integer, allocatable :: ia(:), ja(:)
  real(r8), allocatable :: a(:)
  real(r8) :: alfa, y
  character(len=10) :: modo
  call get_command_argument(1, modo)
  call criar(t, 37)
  if (modo == 'ainv') then
     nreb = 0; alfa = 1
  else
     nreb = 2; alfa = 3
     open(10, file='pesos.txt', status='old')
     do
        read(10, *, iostat=status) animal, reb, sexo, y
        if (status /= 0) exit
        call somar(t, reb, reb, 1.0_r8); call somar(t, reb, nreb + animal, 1.0_r8)
        call somar(t, nreb + animal, nreb + animal, 1.0_r8)
     end do
     close(10)
  end if
  open(10, file='pedigree.txt', status='old')
  do i = 1, 6
     read(10, *) animal, pai(i), mae(i)
  end do
  close(10)
  do i = 1, 6
     call pacote(i, pai(i), mae(i))
  end do
  n = nreb + 6
  print '(a,i3,a,i3,a,i3)', 'somas:', t%somas, '   elementos:', t%ocupados, '   colisoes:', t%colisoes
  print '(a,f5.2)', 'fator de carga: ', t%ocupados / real(t%m)
  call extrair_ija(t, n, ia, ja, a)
  print '(a,9i4)', 'IA = ', ia
  print '(a,23i3)', 'JA = ', ja
  print '(a)', 'A  = '
  if (modo == 'ainv') then
     print '(8f8.4)', a
  else
     print '(8f7.1)', a
  end if
contains
  subroutine pacote(i, p, m)
    integer, intent(in) :: i, p, m
    integer :: ind(3), k, k1, k2
    real(r8) :: v(3), d
    k = 1; ind(1) = nreb + i; v(1) = 1; d = 1
    if (p > 0) then; k = k + 1; ind(k) = nreb + p; v(k) = -0.5_r8; d = d - 0.25_r8; end if
    if (m > 0) then; k = k + 1; ind(k) = nreb + m; v(k) = -0.5_r8; d = d - 0.25_r8; end if
    do k1 = 1, k
       do k2 = k1, k
          call somar(t, ind(k1), ind(k2), alfa / d * v(k1) * v(k2))
       end do
    end do
  end subroutine
end program hash_mme
