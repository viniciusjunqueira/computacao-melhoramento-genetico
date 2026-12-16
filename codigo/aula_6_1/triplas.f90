! Aula 6.1 - montar as MME do modelo animal como triplas (i, j, valor)
! fase 1: triplas NAO ordenadas (so acrescentar no fim; repeticoes permitidas)
! fase 2: ordenar e juntar repetidas; fase 3: converter para IJA e procurar elementos
! uso: ./triplas      (le pesos.txt e pedigree.txt; alfa = 3; so o triangulo superior)
program triplas
  implicit none
  integer, parameter :: r8 = selected_real_kind(15), nreb = 2, maxt = 200
  real(r8), parameter :: alfa = 3
  integer :: ti(maxt), tj(maxt), nt, nu, i, k, animal, reb, sexo, status, neq, nanim
  integer :: pai(100), mae(100)
  real(r8) :: tv(maxt), y
  integer, allocatable :: ia(:), ja(:)
  real(r8), allocatable :: a(:)
  nt = 0
  ! etapa 1: registros (rebanho, animal)
  open(10, file='pesos.txt', status='old')
  do
     read(10, *, iostat=status) animal, reb, sexo, y
     if (status /= 0) exit
     call somar(reb, reb, 1.0_r8); call somar(reb, nreb + animal, 1.0_r8)
     call somar(nreb + animal, nreb + animal, 1.0_r8)
  end do
  close(10)
  ! etapa 2: pedigree -> alfa * A^-1 (sem endogamia dos pais, como neste rebanho)
  nanim = 0
  open(10, file='pedigree.txt', status='old')
  do
     read(10, *, iostat=status) animal, pai(nanim + 1), mae(nanim + 1)
     if (status /= 0) exit
     nanim = nanim + 1
  end do
  close(10)
  do i = 1, nanim
     call pacote(i, pai(i), mae(i))
  end do
  neq = nreb + nanim
  print '(a,i4)', 'triplas geradas (com repeticoes): ', nt
  print '(a,i4,a)', 'posicao (3,3) aparece ', count(ti(1:nt) == 3 .and. tj(1:nt) == 3), ' vezes'
  ! fase 2: ordenar por (i, j) e juntar
  call ordenar(ti, tj, tv, nt)
  nu = 1
  do k = 2, nt
     if (ti(k) == ti(nu) .and. tj(k) == tj(nu)) then
        tv(nu) = tv(nu) + tv(k)
     else
        nu = nu + 1; ti(nu) = ti(k); tj(nu) = tj(k); tv(nu) = tv(k)
     end if
  end do
  print '(a,i4)', 'triplas unicas (nao nulos do triangulo superior): ', nu
  ! fase 3: IJA (linhas comprimidas)
  allocate(ia(neq + 1), ja(nu), a(nu))
  ia = 0
  do k = 1, nu
     ia(ti(k) + 1) = ia(ti(k) + 1) + 1         ! conta elementos por linha
  end do
  ia(1) = 1
  do i = 1, neq
     ia(i + 1) = ia(i + 1) + ia(i)             ! soma acumulada
  end do
  ja = tj(1:nu); a = tv(1:nu)                  ! ja estao ordenadas por linha
  print '(a,9i4)', 'IA = ', ia
  print '(a,23i3)', 'JA = ', ja
  print '(a)', 'A  = '
  print '(8f7.1)', a
  print '(a,f6.1)', 'elemento (3,5) = ', buscar(3, 5)
  print '(a,f6.1)', 'elemento (4,8) = ', buscar(4, 8)
  print '(a,f6.1)', 'elemento (1,2) = ', buscar(1, 2)
  print '(a,i6,a,i6)', 'memoria (numeros guardados): cheia ', neq * neq, '   IJA ', (neq + 1) + 2 * nu
contains
  subroutine somar(i, j, v)          ! so acrescenta no fim: barato
    integer, intent(in) :: i, j
    real(r8), intent(in) :: v
    nt = nt + 1
    ti(nt) = min(i, j); tj(nt) = max(i, j); tv(nt) = v
  end subroutine
  subroutine pacote(i, p, m)         ! alfa * k * v v' (Aula 5.2)
    integer, intent(in) :: i, p, m
    integer :: ind(3), n, k1, k2
    real(r8) :: v(3), d
    n = 1; ind(1) = nreb + i; v(1) = 1; d = 1
    if (p > 0) then; n = n + 1; ind(n) = nreb + p; v(n) = -0.5_r8; d = d - 0.25_r8; end if
    if (m > 0) then; n = n + 1; ind(n) = nreb + m; v(n) = -0.5_r8; d = d - 0.25_r8; end if
    do k1 = 1, n
       do k2 = k1, n
          call somar(ind(k1), ind(k2), alfa / d * v(k1) * v(k2))
       end do
    end do
  end subroutine
  subroutine ordenar(ti, tj, tv, n)  ! insercao: simples, suficiente para poucas triplas
    integer, intent(inout) :: ti(:), tj(:)
    real(r8), intent(inout) :: tv(:)
    integer, intent(in) :: n
    integer :: k, m, ci, cj
    real(r8) :: cv
    do k = 2, n
       ci = ti(k); cj = tj(k); cv = tv(k); m = k - 1
       do while (m >= 1)
          if (ti(m) < ci .or. (ti(m) == ci .and. tj(m) <= cj)) exit
          ti(m + 1) = ti(m); tj(m + 1) = tj(m); tv(m + 1) = tv(m); m = m - 1
       end do
       ti(m + 1) = ci; tj(m + 1) = cj; tv(m + 1) = cv
    end do
  end subroutine
  real(r8) function buscar(i, j)     ! linha i ocupa ia(i) .. ia(i+1)-1
    integer, intent(in) :: i, j
    integer :: k
    buscar = 0
    do k = ia(min(i, j)), ia(min(i, j) + 1) - 1
       if (ja(k) == max(i, j)) then
          buscar = a(k); return
       end if
    end do
  end function
end program triplas
