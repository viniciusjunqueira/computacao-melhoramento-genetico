! Aula 9.3 - resposta do exercicio da Aula 9.2: EM-REML acelerado (extrapolacao de Aitken)
! a cada tres rodadas EM seguidas, a taxa de convergencia lambda = (x2-x1)/(x1-x0) de cada
! parametro e usada para saltar ao limite: x* = x2 + lambda/(1-lambda) (x2-x1)
! (se 0 < lambda < 1; senao, segue o EM comum). Mesmo rebanho e mesmas MME da Aula 9.2.
! mesma simulacao da Aula 9.1 (logvero); MME cheias, Cholesky e inversa pela LAPACK.
!   EM: sa2 <- [a'A^-1 a + se2 tr(A^-1 Caa)] / q ;  se2 <- [y'y - s'b] / (n - posto X)
!   AI: theta <- theta + AI^-1 * escore, com AI = 1/2 w_i' P w_j  (w_a = Z a / sa2, w_e = e / se2)
! para quando a mudanca relativa dos parametros < 1E-6
! uso: ./em_acelerado N h2 em|aitken|ai
! LIGAR: -llapack -lblas
program em_acelerado
  implicit none
  integer, parameter :: i8 = selected_int_kind(18), r8 = selected_real_kind(15)
  integer :: n, nreb, neq, nreg, i, rodada, info, metodo_ai, passo, nh, saltos, k
  logical :: aitken
  real(r8) :: hist(2, 3), lam
  integer(i8) :: semente
  integer, allocatable :: pai(:), mae(:), reb(:)
  real(r8), allocatable :: c(:,:), ainv(:,:), b(:), s(:), y(:), verd(:), e(:), sw(:,:), w(:,:)
  real(r8) :: h2v, sa, se, sa2, se2, yy, logdet_ainv, logl, tr, aaa, ee, ldc
  real(r8) :: novo(2), escore(2), ai(2,2), delta(2), det, mud, v11, v22, v12, sp2, g1, g2
  character(len=20) :: arg
  call get_command_argument(1, arg); read(arg, *) n
  call get_command_argument(2, arg); read(arg, *) h2v
  call get_command_argument(3, arg); metodo_ai = merge(1, 0, arg == 'ai'); aitken = (arg == 'aitken')
  nreb = max(1, n / 100); neq = nreb + n
  allocate(pai(n), mae(n), reb(n), y(n), verd(n), ainv(n, n), c(neq, neq), b(neq), s(neq), e(n), sw(neq, 2), w(n, 2))
  semente = 12345; sa = sqrt(400 * h2v); se = sqrt(400 * (1 - h2v))
  ainv = 0; logdet_ainv = 0; nreg = 0
  do i = 1, n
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
     if (i > n / 10) nreg = nreg + 1
     call pacote(i, pai(i), mae(i))
  end do
  yy = sum(y(n/10+1:)**2)
  print '(a,a,a,f5.2,a)', 'metodo: ', trim(merge('AI-REML   ', 'EM-REML   ', metodo_ai == 1))//trim(merge(' + Aitken', '         ', aitken)), '   (h2 verdadeira ', h2v, ')'
  print '(a)', 'rodada      sa2       se2      h2       logL'
  sa2 = 100; se2 = 300; nh = 0; saltos = 0
  do rodada = 1, 5000
     call resolver(se2 / sa2, metodo_ai == 1)
     logl = -0.5_r8 * (nreg * log(se2) + n * log(sa2) - logdet_ainv + ldc - neq * log(se2) + (yy - dot_product(s, b)) / se2)
     if (metodo_ai == 0) then
        novo(1) = (aaa + se2 * tr) / n
        novo(2) = (yy - dot_product(s, b)) / (nreg - nreb)
     else
        escore(1) = -0.5_r8 * (n / sa2 - se2 * tr / sa2**2 - aaa / sa2**2)
        escore(2) = -0.5_r8 * ((nreg - nreb - (n - se2 / sa2 * tr)) / se2 - ee / se2**2)
        det = ai(1,1) * ai(2,2) - ai(1,2)**2
        delta(1) = ( ai(2,2) * escore(1) - ai(1,2) * escore(2)) / det
        delta(2) = (-ai(1,2) * escore(1) + ai(1,1) * escore(2)) / det
        novo = [sa2, se2] + delta
        passo = 0
        do while (any(novo <= 0) .and. passo < 20)          ! fora do espaco: encurtar o passo
           delta = delta / 2; novo = [sa2, se2] + delta; passo = passo + 1
        end do
     end if
     if (aitken) then                      ! guardar as rodadas EM; na terceira, extrapolar
        nh = nh + 1; hist(:, nh) = novo
        if (nh == 3) then
           do k = 1, 2
              lam = (hist(k,3) - hist(k,2)) / (hist(k,2) - hist(k,1))
              if (lam > 0 .and. lam < 1) novo(k) = hist(k,3) + lam / (1 - lam) * (hist(k,3) - hist(k,2))
           end do
           saltos = saltos + 1; nh = 0
           print '(a,i5,a,2f10.2)', '  salto de Aitken na rodada', rodada, ':', novo
        end if
     end if
     if (rodada <= 5 .or. mod(rodada, 50) == 0) print '(i5,2f10.2,f8.4,f12.4)', rodada, novo, novo(1) / sum(novo), logl
     mud = sqrt(sum((novo - [sa2, se2])**2) / sum(novo**2))
     sa2 = novo(1); se2 = novo(2)
     if (mud < 1e-6_r8) exit
  end do
  print '(a,i5,a,2f9.2,a,f6.3)', 'convergiu em ', rodada, ' rodadas: sa2, se2 =', sa2, se2, '   h2 =', sa2 / (sa2 + se2)
  if (aitken) print '(a,i4)', 'saltos de Aitken: ', saltos
  if (metodo_ai == 1) then                   ! erros-padrao: inversa da matriz AI
     det = ai(1,1) * ai(2,2) - ai(1,2)**2
     v11 = ai(2,2) / det; v22 = ai(1,1) / det; v12 = -ai(1,2) / det
     sp2 = sa2 + se2; g1 = se2 / sp2**2; g2 = -sa2 / sp2**2   ! h2 = sa2/(sa2+se2): metodo delta
     print '(a,2f9.2,a,f6.3)', 'erros-padrao (inversa da AI):  ', sqrt(v11), sqrt(v22), '   h2:', sqrt(g1*g1*v11 + 2*g1*g2*v12 + g2*g2*v22)
  end if
contains
  real(r8) function aleatorio()
    semente = mod(16807_i8 * semente, 2147483647_i8)
    aleatorio = real(semente, r8) / 2147483647.0_r8
  end function
  real(r8) function normal()
    real(r8) :: u1, u2
    u1 = aleatorio(); u2 = aleatorio()
    normal = sqrt(-2 * log(u1)) * cos(2 * acos(-1.0_r8) * u2)
  end function
  subroutine pacote(i, p, m)
    integer, intent(in) :: i, p, m
    integer :: ind(3), cc, k1, k2
    real(r8) :: v(3), d
    cc = 1; ind(1) = i; v(1) = 1; d = 1
    if (p > 0) then; cc = cc + 1; ind(cc) = p; v(cc) = -0.5_r8; d = d - 0.25_r8; end if
    if (m > 0) then; cc = cc + 1; ind(cc) = m; v(cc) = -0.5_r8; d = d - 0.25_r8; end if
    do k1 = 1, cc
       do k2 = 1, cc
          ainv(ind(k1), ind(k2)) = ainv(ind(k1), ind(k2)) + v(k1) * v(k2) / d
       end do
    end do
    logdet_ainv = logdet_ainv - log(d)
  end subroutine
  subroutine resolver(alfa, com_ai)          ! monta, fatora, resolve; tr, a'A^-1 a, e'e, log|C| e (AI) a matriz AI
    real(r8), intent(in) :: alfa
    logical, intent(in) :: com_ai
    integer :: i, j, k
    c = 0; b = 0
    do i = n / 10 + 1, n
       k = nreb + i
       c(reb(i), reb(i)) = c(reb(i), reb(i)) + 1; c(reb(i), k) = c(reb(i), k) + 1
       c(k, reb(i)) = c(k, reb(i)) + 1; c(k, k) = c(k, k) + 1
       b(reb(i)) = b(reb(i)) + y(i); b(k) = b(k) + y(i)
    end do
    c(nreb+1:, nreb+1:) = c(nreb+1:, nreb+1:) + alfa * ainv
    s = b
    call dpotrf('L', neq, c, neq, info)
    call dpotrs('L', neq, 1, c, neq, s, neq, info)
    ldc = 0
    do k = 1, neq
       ldc = ldc + 2 * log(c(k, k))
    end do
    aaa = dot_product(s(nreb+1:), matmul(ainv, s(nreb+1:)))
    e = 0; ee = 0
    do i = n / 10 + 1, n
       e(i) = y(i) - s(reb(i)) - s(nreb + i); ee = ee + e(i)**2
    end do
    if (com_ai) then                       ! w_a = Z a / sa2, w_e = e / se2 (so animais com registro)
       w = 0
       do i = n / 10 + 1, n
          w(i, 1) = s(nreb + i) / sa2; w(i, 2) = e(i) / se2
       end do
       do j = 1, 2                         ! sw = C^-1 W' w_j
          sw(:, j) = 0
          do i = n / 10 + 1, n
             sw(reb(i), j) = sw(reb(i), j) + w(i, j); sw(nreb + i, j) = sw(nreb + i, j) + w(i, j)
          end do
       end do
       call dpotrs('L', neq, 2, c, neq, sw, neq, info)
       do i = 1, 2                         ! AI_ij = 1/2 w_i' P w_j = 1/2 (w_i'w_j - w_i' W sw_j) / se2
          do j = 1, 2
             ai(i, j) = 0.5_r8 * (dot_product(w(:, i), w(:, j)) - wtw(i, j)) / se2
          end do
       end do
    end if
    call dpotri('L', neq, c, neq, info)    ! C^-1 (triangulo inferior)
    tr = 0
    do j = 1, n
       tr = tr + ainv(j, j) * c(nreb + j, nreb + j)
       do i = j + 1, n
          if (ainv(i, j) /= 0) tr = tr + 2 * ainv(i, j) * c(nreb + i, nreb + j)
       end do
    end do
  end subroutine
  real(r8) function wtw(i, j)              ! w_i' W sw_j
    integer, intent(in) :: i, j
    integer :: k
    wtw = 0
    do k = n / 10 + 1, n
       wtw = wtw + w(k, i) * (sw(reb(k), j) + sw(nreb + k, j))
    end do
  end function
end program em_acelerado
