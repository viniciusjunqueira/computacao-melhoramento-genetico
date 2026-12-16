! Aula 8.3 - resposta do exercicio 8.2: Gauss-Seidel x PCG num rebanho simulado
! modelo animal y = rebanho + animal + erro, alfa = 3 (h2 = 0,25);
! MME montadas por triplas -> ordenar -> IJA com linhas inteiras.
! Os dois metodos param quando |b - Mx| / |b| < 1E-7.
! uso: ./gs_pcg N            (N animais; acrescente "tempo" para ver os tempos)
program gs_pcg
  implicit none
  integer, parameter :: i8 = selected_int_kind(18), r8 = selected_real_kind(15)
  real(r8), parameter :: alfa = 3, tol = 1e-7_r8
  integer :: n, nreb, neq, i, k, nt, nu, rodadas_gs, rodadas_pcg, nreg
  integer(i8) :: semente
  integer, allocatable :: pai(:), mae(:), reb(:), ia(:), ja(:)
  integer(i8), allocatable :: chave(:)
  real(r8), allocatable :: val(:), a(:), b(:), diag(:), x(:), verd(:), y(:), efreb(:)
  real(r8) :: t0, t1, t2, tm, cor_gs, cor_pcg, sa, se
  character(len=20) :: arg
  logical :: tempo
  call get_command_argument(1, arg); read(arg, *) n
  call get_command_argument(2, arg); tempo = (arg == 'tempo')
  nreb = max(1, n / 100); neq = nreb + n
  allocate(pai(n), mae(n), reb(n), y(n), verd(n), efreb(nreb))
  semente = 12345; sa = 10; se = sa * sqrt(alfa)
  do k = 1, nreb
     efreb(k) = 200 + 40 * (aleatorio() - 0.5_r8)
  end do
  nreg = 0
  do i = 1, n                            ! mesmo pedigree da Aula 6.1 + valor genetico verdadeiro
     pai(i) = 0; mae(i) = 0
     if (i > n / 10) then
        if (aleatorio() < 0.9_r8) pai(i) = 1 + int(aleatorio() * min(i - 1, 50))
        if (aleatorio() < 0.8_r8) mae(i) = 1 + int(aleatorio() * (i - 1))
        if (mae(i) == pai(i)) mae(i) = 0
     end if
     verd(i) = sa * normal() * sqrt(1 - 0.25_r8 * (count([pai(i), mae(i)] > 0)))
     if (pai(i) > 0) verd(i) = verd(i) + 0.5_r8 * verd(pai(i))
     if (mae(i) > 0) verd(i) = verd(i) + 0.5_r8 * verd(mae(i))
     reb(i) = 1 + int(aleatorio() * nreb)
     y(i) = efreb(reb(i)) + verd(i) + se * normal()
     if (i > n / 10) nreg = nreg + 1     ! fundadores sem registro
  end do
  call cpu_time(t0)
  ! ---- montar: triplas (i, j, valor) das duas metades
  allocate(chave(4 * nreg + 9 * n), val(4 * nreg + 9 * n), b(neq))
  nt = 0; b = 0
  do i = n / 10 + 1, n
     call guardar(reb(i), reb(i), 1.0_r8); call guardar(nreb + i, nreb + i, 1.0_r8)
     call guardar(reb(i), nreb + i, 1.0_r8); call guardar(nreb + i, reb(i), 1.0_r8)
     b(reb(i)) = b(reb(i)) + y(i); b(nreb + i) = b(nreb + i) + y(i)
  end do
  do i = 1, n
     call pacote(i, pai(i), mae(i))
  end do
  call ordenar(chave(1:nt), val(1:nt))
  nu = 1
  do k = 2, nt                           ! juntar repetidas
     if (chave(k) == chave(nu)) then
        val(nu) = val(nu) + val(k)
     else
        nu = nu + 1; chave(nu) = chave(k); val(nu) = val(k)
     end if
  end do
  allocate(ia(neq + 1), ja(nu), a(nu), diag(neq), x(neq))
  ia = 0
  do k = 1, nu
     i = int((chave(k) - 1) / neq) + 1; ja(k) = int(mod(chave(k) - 1, int(neq, i8))) + 1; a(k) = val(k)
     ia(i + 1) = ia(i + 1) + 1
     if (ja(k) == i) diag(i) = a(k)
  end do
  ia(1) = 1
  do i = 1, neq
     ia(i + 1) = ia(i) + ia(i + 1)
  end do
  print '(a,i8,a,i6,a)', 'equacoes: ', neq, '  (', nreb, ' rebanhos)'
  print '(a,i8)', 'registros: ', nreg
  print '(a,i9)', 'nao nulos (matriz inteira): ', nu
  call cpu_time(t1); tm = t1 - t0
  call gauss_seidel(rodadas_gs); cor_gs = correlacao()
  call cpu_time(t2)
  print '(a,i6,a,f6.3)', 'Gauss-Seidel: ', rodadas_gs, ' rodadas   cor(a, a verdadeiro) = ', cor_gs
  if (tempo) print '(a,f8.3,a)', '   tempo: ', t2 - t1, ' s'
  call cpu_time(t1)
  call pcg(rodadas_pcg); cor_pcg = correlacao()
  call cpu_time(t2)
  print '(a,i6,a,f6.3)', 'PCG:          ', rodadas_pcg, ' rodadas   cor(a, a verdadeiro) = ', cor_pcg
  if (tempo) print '(a,f8.3,a)', '   tempo: ', t2 - t1, ' s'
  if (tempo) print '(a,f8.3,a)', 'montagem das MME: ', tm, ' s'
contains
  real(r8) function aleatorio()          ! Park-Miller, igual em qualquer compilador
    semente = mod(16807_i8 * semente, 2147483647_i8)
    aleatorio = real(semente, r8) / 2147483647.0_r8
  end function
  real(r8) function normal()             ! Box-Muller
    real(r8) :: u1, u2
    u1 = aleatorio(); u2 = aleatorio()
    normal = sqrt(-2 * log(u1)) * cos(2 * acos(-1.0_r8) * u2)
  end function
  subroutine guardar(i, j, v)
    integer, intent(in) :: i, j
    real(r8), intent(in) :: v
    nt = nt + 1; chave(nt) = int(i - 1, i8) * neq + j; val(nt) = v
  end subroutine
  subroutine pacote(i, p, q)             ! contribuicao de A^-1 * alfa (sem endogamia)
    integer, intent(in) :: i, p, q
    integer :: ind(3), c, k1, k2
    real(r8) :: v(3), d
    c = 1; ind(1) = nreb + i; v(1) = 1; d = 1
    if (p > 0) then; c = c + 1; ind(c) = nreb + p; v(c) = -0.5_r8; d = d - 0.25_r8; end if
    if (q > 0) then; c = c + 1; ind(c) = nreb + q; v(c) = -0.5_r8; d = d - 0.25_r8; end if
    do k1 = 1, c
       do k2 = 1, c
          call guardar(ind(k1), ind(k2), alfa / d * v(k1) * v(k2))
       end do
    end do
  end subroutine
  subroutine produto(v, w)
    real(r8), intent(in) :: v(:)
    real(r8), intent(out) :: w(:)
    integer :: i, k
    do i = 1, neq
       w(i) = 0
       do k = ia(i), ia(i + 1) - 1
          w(i) = w(i) + a(k) * v(ja(k))
       end do
    end do
  end subroutine
  subroutine gauss_seidel(rodada)
    integer, intent(out) :: rodada
    real(r8) :: soma, normb
    real(r8), allocatable :: r(:)
    integer :: i, k
    allocate(r(neq)); x = 0; normb = sqrt(sum(b**2))
    do rodada = 1, 100000
       do i = 1, neq
          soma = 0
          do k = ia(i), ia(i + 1) - 1
             if (ja(k) /= i) soma = soma + a(k) * x(ja(k))
          end do
          x(i) = (b(i) - soma) / diag(i)
       end do
       call produto(x, r)
       if (sqrt(sum((b - r)**2)) / normb < tol) exit
    end do
  end subroutine
  subroutine pcg(rodada)
    integer, intent(out) :: rodada
    real(r8), allocatable :: r(:), z(:), p(:), q(:)
    real(r8) :: al, rz, rzn, normb
    allocate(r(neq), z(neq), p(neq), q(neq))
    x = 0; r = b; normb = sqrt(sum(b**2))
    z = r / diag; p = z; rz = dot_product(r, z)
    do rodada = 1, 100000
       call produto(p, q)
       al = rz / dot_product(p, q)
       x = x + al * p; r = r - al * q
       if (sqrt(sum(r**2)) / normb < tol) exit
       z = r / diag; rzn = dot_product(r, z)
       p = z + rzn / rz * p; rz = rzn
    end do
  end subroutine
  real(r8) function correlacao()
    real(r8) :: ma, mv
    ma = sum(x(nreb+1:)) / n; mv = sum(verd) / n
    correlacao = sum((x(nreb+1:) - ma) * (verd - mv)) / sqrt(sum((x(nreb+1:) - ma)**2) * sum((verd - mv)**2))
  end function
  subroutine ordenar(v, w)               ! heapsort das chaves, levando os valores junto
    integer(i8), intent(inout) :: v(:)
    real(r8), intent(inout) :: w(:)
    integer :: nn, k
    nn = size(v)
    do k = nn / 2, 1, -1
       call descer(v, w, k, nn)
    end do
    do k = nn, 2, -1
       call troca(v, w, 1, k)
       call descer(v, w, 1, k - 1)
    end do
  end subroutine
  subroutine troca(v, w, i, j)
    integer(i8), intent(inout) :: v(:)
    real(r8), intent(inout) :: w(:)
    integer, intent(in) :: i, j
    integer(i8) :: t
    real(r8) :: s
    t = v(i); v(i) = v(j); v(j) = t
    s = w(i); w(i) = w(j); w(j) = s
  end subroutine
  subroutine descer(v, w, raiz, fim)
    integer(i8), intent(inout) :: v(:)
    real(r8), intent(inout) :: w(:)
    integer, intent(in) :: raiz, fim
    integer :: r, f
    r = raiz
    do while (2 * r <= fim)
       f = 2 * r
       if (f < fim) then
          if (v(f + 1) > v(f)) f = f + 1
       end if
       if (v(r) >= v(f)) return
       call troca(v, w, r, f); r = f
    end do
  end subroutine
end program gs_pcg
