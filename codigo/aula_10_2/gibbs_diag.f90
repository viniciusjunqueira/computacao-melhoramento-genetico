! Aula 10.2 - diagnosticos do amostrador de Gibbs (o mesmo da Aula 10.1, gibbs_sim)
! tres cadeias com pontos de partida e sementes diferentes (resposta do exercicio 10.1);
! aquecimento, autocorrelacao, tamanho efetivo da amostra, espacamento, erro de Monte Carlo,
! R de Gelman e Rubin e resumos da posterior de sa2.
! efeitos: um a um, normal com media (b_i - soma M_ij x_j)/M_ii e variancia se2/M_ii
! variancias: qui-quadrado inversa escalada (priori plana, nu = 0)
!   sa2 = a'A^-1 a / chi2(q)      se2 = e'e / chi2(n registros)
! a matriz fica em linhas compactas (CSR) com duas partes: registros e A^-1, pois
! M = X'X + alfa A^-1 e alfa muda a cada rodada.
! uso: ./gibbs_diag N h2 [rodadas]      (padrao 20000 por cadeia; aquecimento = 10%)
program gibbs_diag
  implicit none
  integer, parameter :: i8 = selected_int_kind(18), r8 = selected_real_kind(15)
  integer :: n, nreb, neq, nreg, i, k, rodadas, aquec, rodada, nt, c, m, lag, gl
  integer(i8) :: semente
  integer, allocatable :: pai(:), mae(:), reb(:), ti(:), tj(:), ia(:), ja(:), cont(:)
  real(r8), allocatable :: y(:), verd(:), x(:), b(:), dreg(:), dped(:), tv(:), tp(:), vr(:), vp(:), dinv(:)
  real(r8) :: h2v, sa, se, sa2, se2, alfa, soma, mi, aa, ee, e, media(3), var_c(3), mg, bb, ww, rhat, ess, dp, sesp(2)
  real(r8), allocatable :: cad(:,:), w(:), ord(:)
  real(r8), parameter :: ini(2,3) = reshape([100.0_r8, 300.0_r8, 10.0_r8, 1000.0_r8, 600.0_r8, 50.0_r8], [2,3])
  integer(i8), parameter :: sementes(3) = [1001_i8, 2002_i8, 3003_i8]
  character(len=20) :: arg
  call get_command_argument(1, arg); read(arg, *) n
  call get_command_argument(2, arg); read(arg, *) h2v
  rodadas = 20000
  if (command_argument_count() > 2) then
     call get_command_argument(3, arg); read(arg, *) rodadas
  end if
  aquec = rodadas / 10
  nreb = max(1, n / 100); neq = nreb + n
  allocate(pai(n), mae(n), reb(n), y(n), verd(n), x(neq), b(neq), dreg(neq), dped(neq), dinv(n))
  allocate(ti(12 * n), tj(12 * n), tv(12 * n), tp(12 * n))
  semente = 12345; sa = sqrt(400 * h2v); se = sqrt(400 * (1 - h2v))
  do i = 1, n                                     ! a mesma simulacao das Aulas 9.1 a 9.3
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
     y(i) = 200 + 20 * (reb(i) - nreb / 2.0_r8) / nreb + verd(i) + se * normal()
  end do
  call montar()
  allocate(cad(rodadas, 3))
  print '(a,i6,a,i6,a,i6,a,i5)', 'animais', n, '   registros', nreg, '   rodadas por cadeia', rodadas, '   aquecimento', aquec
  print '(a)', 'inicio das cadeias (sa2):'
  print '(a)', '  cadeia  partida(sa2,se2)  semente   r1      r10      r50     r100     r500    r1000    r2000'
  do c = 1, 3
     call cadeia(ini(1, c), ini(2, c), sementes(c), cad(:, c))
     print '(i6,2f9.1,i8,7f9.1)', c, ini(:, c), sementes(c), cad([1, 10, 50, 100, 500, 1000, 2000], c)
  end do
  print '(a)', 'primeiras 1000 rodadas, a cada 25 (cadeias 1, 2 e 3):'
  do rodada = 25, 1000, 25
     print '(i6,3f9.1)', rodada, cad(rodada, :)
  end do
  m = rodadas - aquec
  print '(a)', 'depois do aquecimento:  cadeia   media sa2   desvio'
  do c = 1, 3
     media(c) = sum(cad(aquec+1:, c)) / m
     var_c(c) = sum((cad(aquec+1:, c) - media(c))**2) / (m - 1)
     print '(i22,2f11.2)', c, media(c), sqrt(var_c(c))
  end do
  mg = sum(media) / 3                              ! Gelman e Rubin: entre (B) e dentro (W)
  bb = m * sum((media - mg)**2) / 2
  ww = sum(var_c) / 3
  rhat = sqrt(((m - 1) * ww / m + bb / m) / ww)
  print '(a,f7.4,a)', 'R de Gelman e Rubin (sa2): ', rhat, '   (perto de 1: as cadeias concordam)'
  w = cad(aquec+1:, 1)                             ! cadeia 1 para os demais diagnosticos
  print '(a)', 'autocorrelacao de sa2 (cadeia 1):'
  print '(a)', '   lag:      1      2      5     10     20     50    100'
  print '(a,7f7.3)', '        ', (autocor(w, lag), lag = 1, 2), autocor(w, 5), autocor(w, 10), autocor(w, 20), autocor(w, 50), autocor(w, 100)
  ess = tamanho_efetivo(w)
  dp = sqrt(var_c(1))
  print '(a,i6,a,f8.1,a,f6.1,a)', 'amostras: ', m, '   tamanho efetivo: ', ess, '   (1 independente a cada ', m / ess, ')'
  print '(a,f8.3,a,f8.3)', 'erro de Monte Carlo da media: ingenuo dp/raiz(m) = ', dp / sqrt(real(m, r8)), '   correto dp/raiz(ESS) = ', dp / sqrt(ess)
  do gl = 10, 50, 40                               ! espacamento: guardar uma a cada gl
     sesp(1) = sum(w(gl::gl)) / size(w(gl::gl))
     sesp(2) = tamanho_efetivo(w(gl::gl))
     print '(a,i3,a,i5,a,f8.2,a,f7.1)', 'espacamento ', gl, ': guardadas ', size(w(gl::gl)), '   media ', sesp(1), '   tamanho efetivo ', sesp(2)
  end do
  ord = w; call ordenar(ord)
  print '(a)', 'resumo da posterior de sa2 (cadeia 1):'
  print '(a,f8.2,a,f8.2,a,f8.2)', '  media ', media(1), '   mediana ', ord((m + 1) / 2), '   moda (histograma) ', moda(ord)
  print '(a,f8.2,a,f8.2,a)', '  intervalo de credibilidade de 95%: [', ord(nint(0.025_r8 * m)), ',', ord(nint(0.975_r8 * m)), ']'
contains
  subroutine cadeia(sa2_0, se2_0, sem, saida)      ! uma cadeia de Gibbs (o laco da Aula 10.1)
    real(r8), intent(in) :: sa2_0, se2_0
    integer(i8), intent(in) :: sem
    real(r8), intent(out) :: saida(:)
    semente = sem; sa2 = sa2_0; se2 = se2_0; x = 0
    do rodada = 1, rodadas
       alfa = se2 / sa2
       do i = 1, neq
          soma = 0
          do k = ia(i), ia(i + 1) - 1
             soma = soma + (vr(k) + alfa * vp(k)) * x(ja(k))
          end do
          mi = dreg(i) + alfa * dped(i)
          x(i) = (b(i) - soma) / mi + sqrt(se2 / mi) * normal()
       end do
       aa = 0
       do i = 1, n
          e = x(nreb + i)
          if (pai(i) > 0) e = e - 0.5_r8 * x(nreb + pai(i))
          if (mae(i) > 0) e = e - 0.5_r8 * x(nreb + mae(i))
          aa = aa + e**2 * dinv(i)
       end do
       ee = 0
       do i = n / 10 + 1, n
          ee = ee + (y(i) - x(reb(i)) - x(nreb + i))**2
       end do
       sa2 = aa / quiquadrado(n)
       se2 = ee / quiquadrado(nreg)
       saida(rodada) = sa2
    end do
  end subroutine
  real(r8) function autocor(v, l)                  ! correlacao entre v(t) e v(t+l)
    real(r8), intent(in) :: v(:)
    integer, intent(in) :: l
    real(r8) :: mv
    integer :: nv
    nv = size(v); mv = sum(v) / nv
    autocor = sum((v(1:nv-l) - mv) * (v(1+l:) - mv)) / sum((v - mv)**2)
  end function
  real(r8) function tamanho_efetivo(v)             ! m / (1 + 2 soma rho_k), ate rho ficar < 0,05
    real(r8), intent(in) :: v(:)
    integer :: l
    real(r8) :: sr, r
    sr = 0
    do l = 1, size(v) / 2
       r = autocor(v, l)
       if (r < 0.05_r8) exit
       sr = sr + r
    end do
    tamanho_efetivo = size(v) / (1 + 2 * sr)
  end function
  subroutine ordenar(v)                            ! ordenacao de Shell (Aula 6.2)
    real(r8), intent(inout) :: v(:)
    integer :: g, i2, j2
    real(r8) :: t
    g = size(v) / 2
    do while (g > 0)
       do i2 = g + 1, size(v)
          t = v(i2); j2 = i2
          do while (j2 > g)
             if (v(j2 - g) <= t) exit
             v(j2) = v(j2 - g); j2 = j2 - g
          end do
          v(j2) = t
       end do
       g = g / 2
    end do
  end subroutine
  real(r8) function moda(v)                        ! centro da classe mais cheia (classes de 5)
    real(r8), intent(in) :: v(:)
    integer :: h(0:200), j2
    h = 0
    do j2 = 1, size(v)
       h(min(200, int(v(j2) / 5))) = h(min(200, int(v(j2) / 5))) + 1
    end do
    moda = 5 * (maxloc(h, 1) - 1) + 2.5_r8
  end function
  real(r8) function aleatorio()
    semente = mod(16807_i8 * semente, 2147483647_i8)
    aleatorio = real(semente, r8) / 2147483647.0_r8
  end function
  real(r8) function normal()
    real(r8) :: u1, u2
    u1 = aleatorio(); u2 = aleatorio()
    normal = sqrt(-2 * log(u1)) * cos(2 * acos(-1.0_r8) * u2)
  end function
  real(r8) function quiquadrado(gl)              ! soma de gl normais ao quadrado (simples, nao o mais rapido)
    integer, intent(in) :: gl
    integer :: j
    quiquadrado = 0
    do j = 1, gl
       quiquadrado = quiquadrado + normal()**2
    end do
  end function
  subroutine par(i, j, v, p)                      ! guarda um elemento fora da diagonal (as duas posicoes)
    integer, intent(in) :: i, j
    real(r8), intent(in) :: v, p
    nt = nt + 1; ti(nt) = i; tj(nt) = j; tv(nt) = v; tp(nt) = p
    nt = nt + 1; ti(nt) = j; tj(nt) = i; tv(nt) = v; tp(nt) = p
  end subroutine
  subroutine montar()                             ! triplas -> CSR por contagem (repeticoes podem ficar)
    integer :: c, ind(3), k1, k2, r
    real(r8) :: d, cf(3)
    nt = 0; b = 0; dreg = 0; dped = 0; nreg = 0
    do i = n / 10 + 1, n                          ! registros (fundadores sem registro)
       nreg = nreg + 1
       dreg(reb(i)) = dreg(reb(i)) + 1; dreg(nreb + i) = dreg(nreb + i) + 1
       b(reb(i)) = b(reb(i)) + y(i); b(nreb + i) = b(nreb + i) + y(i)
       call par(reb(i), nreb + i, 1.0_r8, 0.0_r8)
    end do
    do i = 1, n                                   ! A^-1 pelas regras de Henderson (sem alfa)
       c = 1; ind(1) = nreb + i; cf(1) = 1; d = 1
       if (pai(i) > 0) then; c = c + 1; ind(c) = nreb + pai(i); cf(c) = -0.5_r8; d = d - 0.25_r8; end if
       if (mae(i) > 0) then; c = c + 1; ind(c) = nreb + mae(i); cf(c) = -0.5_r8; d = d - 0.25_r8; end if
       dinv(i) = 1 / d
       do k1 = 1, c
          dped(ind(k1)) = dped(ind(k1)) + cf(k1)**2 / d
          do k2 = k1 + 1, c
             call par(ind(k1), ind(k2), 0.0_r8, cf(k1) * cf(k2) / d)
          end do
       end do
    end do
    allocate(ia(neq + 1), ja(nt), vr(nt), vp(nt), cont(neq))
    cont = 0
    do k = 1, nt
       cont(ti(k)) = cont(ti(k)) + 1
    end do
    ia(1) = 1
    do r = 1, neq
       ia(r + 1) = ia(r) + cont(r)
    end do
    cont = 0
    do k = 1, nt
       r = ti(k); c = ia(r) + cont(r); cont(r) = cont(r) + 1
       ja(c) = tj(k); vr(c) = tv(k); vp(c) = tp(k)
    end do
  end subroutine
end program gibbs_diag
