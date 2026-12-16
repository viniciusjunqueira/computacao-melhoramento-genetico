! Aula 12.2 - APY: inversa de G aproximada por um nucleo de animais, comparada com a inversa exata.
! Mesmo rebanho e genoma da resposta do exercicio 12.1 (g_e_a.f90). Valor genetico verdadeiro =
! soma dos efeitos de 1 SNP em cada 10 (QTL), escalado para variancia 400*h2; fundadores sem registro.
! Todos genotipados: H = Gw = 0,95 G + 0,05 A. Modelo: y = rebanho + animal + erro, MME densas (LAPACK).
! 1) autovalores de G: quantos explicam 90, 95, 98 e 99% da variancia
! 2) Gw inversa exata; 3) APY com nucleo ao acaso (nucleos aninhados: os c primeiros de um sorteio)
! uso: ./apy N nsnp h2 [nucleo] [tempo]    (sem nucleo: tamanhos dados pelos autovalores)
! LIGAR: -llapack -lblas
program apy
  implicit none
  integer, parameter :: i8 = selected_int_kind(18), r8 = selected_real_kind(15), i1 = selected_int_kind(2)
  integer :: n, nsnp, nreb, i, j, k, info, neq, nnuc, c, lw, conta(4)
  integer(i8) :: semente, semente_gen, semente_nuc, t0, t1, taxa
  integer, allocatable :: pai(:), mae(:), reb(:), perm(:), nuc(:)
  integer(i1), allocatable :: hap(:,:,:)
  logical, allocatable :: tem(:)
  logical :: tempo
  real(r8), allocatable :: pbase(:), g(:,:), a(:,:), z(:,:), p(:), gw(:,:), gi(:,:), y(:), verd(:), ef(:)
  real(r8), allocatable :: lam(:), trab(:), sol_ex(:), sol_apy(:)
  real(r8) :: den, h2, alfa, acum, fr(4), u, t_ex, t_apy
  integer, parameter :: ks(8) = [10, 50, 100, 250, 500, 1000, 2000, 4000]
  character(len=20) :: arg
  call get_command_argument(1, arg); read(arg, *) n
  call get_command_argument(2, arg); read(arg, *) nsnp
  call get_command_argument(3, arg); read(arg, *) h2
  nnuc = 0; tempo = .false.
  do k = 4, command_argument_count()
     call get_command_argument(k, arg)
     if (arg == 'tempo') then
        tempo = .true.
     else
        read(arg, *) nnuc
     end if
  end do
  nreb = max(1, n / 100); neq = nreb + n; alfa = (1 - h2) / h2
  allocate(pai(n), mae(n), reb(n), hap(nsnp, 2, n), pbase(nsnp), tem(n), y(n), verd(n), ef(nsnp / 10))
  semente = 12345; semente_gen = 54321
  call simular()
  ! fenotipos: QTL = SNPs 10, 20, 30, ...; efeitos normais; verdadeiro escalado para variancia 400*h2
  do k = 1, nsnp / 10
     ef(k) = normal()
  end do
  do i = 1, n
     verd(i) = 0
     do k = 1, nsnp / 10
        verd(i) = verd(i) + ef(k) * (hap(10 * k, 1, i) + hap(10 * k, 2, i))
     end do
  end do
  verd = verd - sum(verd) / n
  verd = verd * sqrt(400 * h2 / (sum(verd**2) / (n - 1)))
  do i = 1, n
     tem(i) = (i > n / 10)
     y(i) = 200 + 20 * (reb(i) - nreb / 2.0_r8) / nreb + verd(i) + sqrt(400 * (1 - h2)) * normal()
  end do
  ! G e A
  allocate(p(nsnp), z(n, nsnp), g(n, n), a(n, n), gw(n, n), gi(n, n), sol_ex(neq), sol_apy(neq))
  do j = 1, nsnp
     p(j) = sum(real(hap(j, 1, :) + hap(j, 2, :), r8)) / (2 * n)
     z(:, j) = real(hap(j, 1, :) + hap(j, 2, :), r8) - 2 * p(j)
  end do
  den = 2 * sum(p * (1 - p))
  call dsyrk('L', 'N', n, nsnp, 1 / den, z, n, 0.0_r8, g, n)
  deallocate(z)
  do j = 1, n
     g(j, j+1:) = g(j+1:, j)
  end do
  call matriz_a()
  gw = 0.95_r8 * g + 0.05_r8 * a
  print '(a,i6,a,i6,a,f5.2,a,i4)', 'animais genotipados: ', n, '   SNPs: ', nsnp, '   h2: ', h2, '   rebanhos: ', nreb
  ! 1) autovalores de G
  allocate(lam(n)); lw = 64 * n; allocate(trab(lw))
  gi = g
  call dsyev('N', 'L', n, gi, n, lam, trab, lw, info)
  lam = lam(n:1:-1)                             ! do maior para o menor
  fr = [0.90_r8, 0.95_r8, 0.98_r8, 0.99_r8]; conta = 0; acum = 0
  do k = 1, n
     acum = acum + max(lam(k), 0.0_r8)
     do j = 1, 4
        if (conta(j) == 0 .and. acum >= fr(j) * sum(max(lam, 0.0_r8))) conta(j) = k
     end do
  end do
  print '(a,f9.3,a,f9.3,a,f7.4)', 'autovalores de G: maior ', lam(1), '   10.o ', lam(10), '   100.o ', lam(min(100, n))
  print '(a)', 'fracao acumulada da variancia nos primeiros k autovalores:'
  do j = 1, 8
     k = ks(j)
     if (k > n) exit
     print '(a,i6,f9.3)', '   k =', k, sum(max(lam(1:k), 0.0_r8)) / sum(max(lam, 0.0_r8))
  end do
  print '(a)', 'autovalores para explicar   90%   95%   98%   99% da variancia'
  print '(a,4i6)', '                         ', conta
  ! 2) inversa exata
  call system_clock(t0, taxa)
  gi = gw
  call dpotrf('L', n, gi, n, info); call dpotri('L', n, gi, n, info)
  do j = 1, n
     gi(j, j+1:) = gi(j+1:, j)
  end do
  call system_clock(t1); t_ex = real(t1 - t0, r8) / taxa
  call resolver(sol_ex)
  print '(a,f6.3)', 'inversa exata:  correlacao (valor genetico predito, verdadeiro) = ', &
       correl(sol_ex(nreb+1:), verd)
  if (tempo) print '(a,f8.3,a)', '   tempo da inversa exata: ', t_ex, ' s'
  ! 3) APY: nucleo ao acaso
  allocate(perm(n)); semente_nuc = 777
  perm = [(i, i = 1, n)]
  do i = n, 2, -1                               ! Fisher-Yates
     semente_nuc = mod(16807_i8 * semente_nuc, 2147483647_i8)
     u = real(semente_nuc, r8) / 2147483647.0_r8
     j = 1 + int(u * i)
     k = perm(i); perm(i) = perm(j); perm(j) = k
  end do
  print '(a)', 'APY: nucleo   (nucleo/n)^3   correl. c/ exata   regressao   maior dif.   correl. c/ verdadeiro'
  if (nnuc > 0) then
     call rodar_apy(nnuc)
  else
     do k = 1, 4
        call rodar_apy(conta(k))
     end do
  end if
contains
  subroutine rodar_apy(c0)
    integer, intent(in) :: c0
    c = c0
    call system_clock(t0, taxa)
    call inversa_apy()
    call system_clock(t1); t_apy = real(t1 - t0, r8) / taxa
    call resolver(sol_apy)
    print '(i11,f14.4,f17.4,f13.3,f13.2,f19.3)', c, (real(c, r8) / n)**3, correl(sol_apy(nreb+1:), sol_ex(nreb+1:)), &
         regressao(sol_ex(nreb+1:), sol_apy(nreb+1:)), maxval(abs(sol_apy(nreb+1:) - sol_ex(nreb+1:))), &
         correl(sol_apy(nreb+1:), verd)
    if (tempo) print '(a,f8.3,a)', '   tempo da inversa APY: ', t_apy, ' s'
  end subroutine
  subroutine inversa_apy()                      ! G_APY^-1 em blocos: so o nucleo e invertido
    real(r8), allocatable :: gcc(:,:), gcn(:,:), pm(:,:), q(:,:), m(:)
    integer, allocatable :: nao(:)
    integer :: nn, kk
    nn = n - c
    allocate(nuc(c), nao(nn), gcc(c, c), gcn(c, nn), pm(c, nn), q(c, nn), m(nn))
    nuc = perm(1:c); nao = perm(c+1:n)
    gcc = gw(nuc, nuc); gcn = gw(nuc, nao)
    call dpotrf('L', c, gcc, c, info); call dpotri('L', c, gcc, c, info)
    do kk = 1, c
       gcc(kk, kk+1:) = gcc(kk+1:, kk)
    end do
    call dgemm('N', 'N', c, nn, c, 1.0_r8, gcc, c, gcn, c, 0.0_r8, pm, c)   ! P = Gcc^-1 Gcn
    do kk = 1, nn                               ! m = parte de cada nao nucleo que o nucleo nao explica
       m(kk) = gw(nao(kk), nao(kk)) - dot_product(gcn(:, kk), pm(:, kk))
       q(:, kk) = pm(:, kk) / m(kk)
    end do
    gi = 0
    call dgemm('N', 'T', c, c, nn, 1.0_r8, q, c, pm, c, 1.0_r8, gcc, c)    ! Gcc^-1 + P M^-1 P'
    gi(nuc, nuc) = gcc
    gi(nuc, nao) = -q
    gi(nao, nuc) = transpose(-q)
    do kk = 1, nn
       gi(nao(kk), nao(kk)) = 1 / m(kk)
    end do
    deallocate(nuc)
  end subroutine
  subroutine resolver(sol)                      ! MME densas: [X'X X'Z; Z'X Z'Z + alfa Ginv]
    real(r8), intent(out) :: sol(:)
    real(r8), allocatable :: lhs(:,:)
    integer :: i
    allocate(lhs(neq, neq))
    lhs = 0; sol = 0
    lhs(nreb+1:, nreb+1:) = alfa * gi
    do i = 1, n
       if (.not. tem(i)) cycle
       lhs(reb(i), reb(i)) = lhs(reb(i), reb(i)) + 1
       lhs(reb(i), nreb+i) = lhs(reb(i), nreb+i) + 1
       lhs(nreb+i, reb(i)) = lhs(nreb+i, reb(i)) + 1
       lhs(nreb+i, nreb+i) = lhs(nreb+i, nreb+i) + 1
       sol(reb(i)) = sol(reb(i)) + y(i); sol(nreb+i) = sol(nreb+i) + y(i)
    end do
    call dposv('L', neq, 1, lhs, neq, sol, neq, info)
    if (info /= 0) print '(a,i8)', 'dposv falhou: ', info
  end subroutine
  real(r8) function correl(x, w)
    real(r8), intent(in) :: x(:), w(:)
    real(r8) :: mx, mw
    mx = sum(x) / size(x); mw = sum(w) / size(w)
    correl = sum((x - mx) * (w - mw)) / sqrt(sum((x - mx)**2) * sum((w - mw)**2))
  end function
  real(r8) function regressao(x, w)            ! coeficiente de x sobre w
    real(r8), intent(in) :: x(:), w(:)
    real(r8) :: mx, mw
    mx = sum(x) / size(x); mw = sum(w) / size(w)
    regressao = sum((x - mx) * (w - mw)) / sum((w - mw)**2)
  end function
  real(r8) function normal()
    real(r8) :: u1, u2
    u1 = aleatorio(); u2 = aleatorio()
    normal = sqrt(-2 * log(u1)) * cos(2 * acos(-1.0_r8) * u2)
  end function
  real(r8) function aleatorio()
    semente = mod(16807_i8 * semente, 2147483647_i8)
    aleatorio = real(semente, r8) / 2147483647.0_r8
  end function
  real(r8) function gen()                       ! sequencia do genoma: o pedigree nao muda com nsnp
    semente_gen = mod(16807_i8 * semente_gen, 2147483647_i8)
    gen = real(semente_gen, r8) / 2147483647.0_r8
  end function
  subroutine simular()                          ! pedigree, genotipos (meiose) e rebanho
    integer :: i, j, h, lado, pr, porcrom
    real(r8) :: rec, u
    porcrom = nsnp / 5
    rec = 0.5_r8 * (1 - exp(-2.0_r8 / porcrom))  ! Haldane: 1 Morgan dividido entre os SNPs do cromossomo
    do j = 1, nsnp
       pbase(j) = 0.05_r8 + 0.9_r8 * gen()
    end do
    do i = 1, n
       pai(i) = 0; mae(i) = 0
       if (i > n / 10) then
          if (aleatorio() < 0.9_r8) pai(i) = 1 + int(aleatorio() * min(i - 1, 50))
          if (aleatorio() < 0.8_r8) mae(i) = 1 + int(aleatorio() * (i - 1))
          if (mae(i) == pai(i)) mae(i) = 0
       end if
       do lado = 1, 2
          pr = pai(i); if (lado == 2) pr = mae(i)
          if (pr == 0) then                     ! pai desconhecido: haplotipo da populacao base
             do j = 1, nsnp
                u = gen()
                hap(j, lado, i) = 0; if (u < pbase(j)) hap(j, lado, i) = 1
             end do
          else                                  ! meiose: comeca num haplotipo e troca com prob. rec
             h = 1 + int(gen() * 2)
             do j = 1, nsnp
                if (mod(j - 1, porcrom) == 0) then
                   if (j > 1) h = 1 + int(gen() * 2)   ! novo cromossomo: segrega independente
                else
                   u = gen()
                   if (u < rec) h = 3 - h
                end if
                hap(j, lado, i) = hap(j, h, pr)
             end do
          end if
       end do
       reb(i) = 1 + int(aleatorio() * nreb)
    end do
  end subroutine
  subroutine matriz_a()                         ! metodo tabular
    integer :: i, j, s, d
    a = 0
    do i = 1, n
       s = pai(i); d = mae(i)
       do j = 1, i - 1
          a(i, j) = 0
          if (s > 0) a(i, j) = a(i, j) + 0.5_r8 * a(j, s)
          if (d > 0) a(i, j) = a(i, j) + 0.5_r8 * a(j, d)
          a(j, i) = a(i, j)
       end do
       a(i, i) = 1
       if (s > 0 .and. d > 0) a(i, i) = 1 + 0.5_r8 * a(s, d)
    end do
  end subroutine
end program
