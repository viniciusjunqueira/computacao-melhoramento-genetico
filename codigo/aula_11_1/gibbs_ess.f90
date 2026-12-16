! Aula 11.1 - resposta do exercicio 10.2: tamanho efetivo da amostra de sa2, se2 e h2
! na cadeia 1 da Aula 10.2 (mesmo amostrador, mesma semente).
! efeitos: um a um, normal com media (b_i - soma M_ij x_j)/M_ii e variancia se2/M_ii
! variancias: qui-quadrado inversa escalada (priori plana, nu = 0)
!   sa2 = a'A^-1 a / chi2(q)      se2 = e'e / chi2(n registros)
! a matriz fica em linhas compactas (CSR) com duas partes: registros e A^-1, pois
! M = X'X + alfa A^-1 e alfa muda a cada rodada.
! uso: ./gibbs_ess N h2 [rodadas]      (padrao 20000; aquecimento = 10%)
program gibbs_ess
  implicit none
  integer, parameter :: i8 = selected_int_kind(18), r8 = selected_real_kind(15)
  integer :: n, nreb, neq, nreg, i, k, rodadas, aquec, rodada, nt, c, m
  integer(i8) :: semente
  integer, allocatable :: pai(:), mae(:), reb(:), ti(:), tj(:), ia(:), ja(:), cont(:)
  real(r8), allocatable :: y(:), verd(:), x(:), b(:), dreg(:), dped(:), tv(:), tp(:), vr(:), vp(:), dinv(:)
  real(r8) :: h2v, sa, se, sa2, se2, alfa, soma, mi, aa, ee, e
  real(r8), allocatable :: cad(:,:), w(:)
  character(len=6), parameter :: nomes(3) = ['sa2   ', 'se2   ', 'h2    ']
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
  call cadeia(100.0_r8, 300.0_r8, 1001_i8)  ! a cadeia 1 da Aula 10.2, guardando tambem se2 e h2
  m = rodadas - aquec
  print '(a,i6,a,i5)', 'cadeia 1 da Aula 10.2: rodadas', rodadas, '   aquecimento', aquec
  print '(a)', '            media    desvio   autocorrelacao: lag 1   lag 10   lag 50   tamanho efetivo'
  do c = 1, 3
     w = cad(aquec+1:, c)
     print '(a,f10.3,f9.3,f18.3,2f9.3,f14.1)', nomes(c), sum(w) / m, sqrt(sum((w - sum(w) / m)**2) / (m - 1)), &
          autocor(w, 1), autocor(w, 10), autocor(w, 50), tamanho_efetivo(w)
  end do
contains
  subroutine cadeia(sa2_0, se2_0, sem)      ! uma cadeia de Gibbs; guarda sa2, se2 e h2 em cad
    real(r8), intent(in) :: sa2_0, se2_0
    integer(i8), intent(in) :: sem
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
       cad(rodada, :) = [sa2, se2, sa2 / (sa2 + se2)]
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
end program gibbs_ess
