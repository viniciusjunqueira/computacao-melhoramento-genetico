! Aula 6.1 - quao esparsa e A^-1 num rebanho simulado?
! pedigree aleatorio (gerador proprio, igual em qualquer compilador);
! conta os nao nulos ordenando as chaves (i,j) e juntando repetidas
! uso: ./esparsidade N
program esparsidade
  implicit none
  integer, parameter :: i8 = selected_int_kind(18), r8 = selected_real_kind(15)
  integer :: n, i, p, m, nt, nu, k
  integer(i8) :: semente
  integer, allocatable :: pai(:), mae(:)
  integer(i8), allocatable :: chave(:)
  character(len=20) :: arg
  real(r8) :: cheio, total
  call get_command_argument(1, arg); read(arg, *) n
  allocate(pai(n), mae(n), chave(6 * n))
  semente = 12345
  do i = 1, n                            ! 10% fundadores; depois pais anteriores (ou desconhecidos)
     pai(i) = 0; mae(i) = 0
     if (i > n / 10) then
        if (aleatorio() < 0.9_r8) pai(i) = 1 + int(aleatorio() * min(i - 1, 50))     ! poucos touros
        if (aleatorio() < 0.8_r8) mae(i) = 1 + int(aleatorio() * (i - 1))
        if (mae(i) == pai(i)) mae(i) = 0
     end if
  end do
  nt = 0                                 ! chaves do triangulo superior: (min, max)
  do i = 1, n
     p = pai(i); m = mae(i)
     call guardar(i, i)
     if (p > 0) then; call guardar(i, p); call guardar(p, p); end if
     if (m > 0) then; call guardar(i, m); call guardar(m, m); end if
     if (p > 0 .and. m > 0) call guardar(p, m)
  end do
  call heapsort(chave(1:nt))
  nu = 1
  do k = 2, nt
     if (chave(k) /= chave(nu)) then
        nu = nu + 1; chave(nu) = chave(k)
     end if
  end do
  cheio = 2.0_r8 * nu - n                ! triangulo superior -> matriz cheia
  total = real(n, r8) * n
  print '(a,i8)',   'animais (equacoes):            ', n
  print '(a,i8)',   'contribuicoes geradas:         ', nt
  print '(a,i8)',   'nao nulos no triangulo sup.:   ', nu
  print '(a,f11.1)', 'nao nulos por linha:        ', cheio / n
  print '(a,f12.4,a)', 'fracao preenchida:         ', 100 * cheio / total, ' %'
contains
  real(r8) function aleatorio()          ! Park-Miller: semente = 16807 * semente mod (2^31 - 1)
    semente = mod(16807_i8 * semente, 2147483647_i8)
    aleatorio = real(semente, r8) / 2147483647.0_r8
  end function
  subroutine guardar(a, b)
    integer, intent(in) :: a, b
    nt = nt + 1
    chave(nt) = int(min(a, b) - 1, i8) * n + max(a, b)
  end subroutine
  subroutine heapsort(v)
    integer(i8), intent(inout) :: v(:)
    integer :: nn, k
    integer(i8) :: t
    nn = size(v)
    do k = nn / 2, 1, -1
       call descer(v, k, nn)
    end do
    do k = nn, 2, -1
       t = v(1); v(1) = v(k); v(k) = t
       call descer(v, 1, k - 1)
    end do
  end subroutine
  subroutine descer(v, raiz, fim)
    integer(i8), intent(inout) :: v(:)
    integer, intent(in) :: raiz, fim
    integer :: r, f
    integer(i8) :: t
    r = raiz
    do while (2 * r <= fim)
       f = 2 * r
       if (f < fim) then
          if (v(f + 1) > v(f)) f = f + 1
       end if
       if (v(r) >= v(f)) return
       t = v(r); v(r) = v(f); v(f) = t; r = f
    end do
  end subroutine
end program esparsidade
