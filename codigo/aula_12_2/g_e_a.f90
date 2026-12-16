! Aula 12.2 - resposta do exercicio 12.1: G (marcadores) contra A22 (pedigree) num rebanho simulado.
! Genoma: 5 cromossomos de 1 Morgan, SNPs igualmente espacados; fundadores com haplotipos
! sorteados das frequencias base; cada gameta e montado por meiose (recombinacao de Haldane).
! Todos os animais sao genotipados, entao A22 = A. O pedigree usa uma sequencia aleatoria
! e o genoma outra: mudar o numero de SNPs nao muda o pedigree.
! uso: ./g_e_a N nsnp          (exercicio: ./g_e_a 500 5000)
! LIGAR: -llapack -lblas
program g_e_a
  implicit none
  integer, parameter :: i8 = selected_int_kind(18), r8 = selected_real_kind(15), i1 = selected_int_kind(2)
  integer :: n, nsnp, nreb, i, j, k, nc
  integer(i8) :: semente, semente_gen
  integer, allocatable :: pai(:), mae(:), reb(:)
  integer(i1), allocatable :: hap(:,:,:)
  real(r8), allocatable :: pbase(:), g(:,:), a(:,:), z(:,:), p(:)
  real(r8) :: lim(6), sg, sa, sgg, saa, sga, m, den, x, yv
  real(r8) :: cnt(5), ma(5), mg(5), mg2(5)
  character(len=20) :: arg
  call get_command_argument(1, arg); read(arg, *) n
  call get_command_argument(2, arg); read(arg, *) nsnp
  nreb = max(1, n / 100)
  allocate(pai(n), mae(n), reb(n), hap(nsnp, 2, n), pbase(nsnp))
  semente = 12345; semente_gen = 54321       ! pedigree e genoma em sequencias separadas
  call simular()
  ! G = Z Z' / [2 soma p(1-p)], p dos animais genotipados
  allocate(p(nsnp), z(n, nsnp), g(n, n), a(n, n))
  do j = 1, nsnp
     p(j) = sum(real(hap(j, 1, :) + hap(j, 2, :), r8)) / (2 * n)
     z(:, j) = real(hap(j, 1, :) + hap(j, 2, :), r8) - 2 * p(j)
  end do
  den = 2 * sum(p * (1 - p))
  call dsyrk('L', 'N', n, nsnp, 1 / den, z, n, 0.0_r8, g, n)
  do j = 1, n
     g(j, j+1:) = g(j+1:, j)
  end do
  call matriz_a()
  print '(a,i6,a,i6,a,i5,a)', 'animais: ', n, '   SNPs: ', nsnp, '   fundadores: ', n / 10, ' (5 cromossomos de 1 M)'
  print '(a,f10.2)', '2 soma p(1-p) = ', den
  ! diagonais
  sg = 0; sa = 0; sgg = 0; saa = 0; sga = 0
  do i = 1, n
     sg = sg + g(i,i); sa = sa + a(i,i); sgg = sgg + g(i,i)**2; saa = saa + a(i,i)**2; sga = sga + g(i,i)*a(i,i)
  end do
  m = n
  print '(a)', '                    media G   media A    correlacao'
  print '(a,2f10.4,f12.3)', 'diagonal:       ', sg/m, sa/m, (sga - sg*sa/m) / sqrt((sgg - sg**2/m) * (saa - sa**2/m))
  sg = 0; sa = 0; sgg = 0; saa = 0; sga = 0
  lim = [-1.0_r8, 0.05_r8, 0.15_r8, 0.35_r8, 0.6_r8, 9.0_r8]
  cnt = 0; ma = 0; mg = 0; mg2 = 0
  do j = 1, n
     do i = j + 1, n
        x = a(i,j); yv = g(i,j)
        sg = sg + yv; sa = sa + x; sgg = sgg + yv**2; saa = saa + x**2; sga = sga + yv*x
        do k = 1, 5
           if (x >= lim(k) .and. x < lim(k+1)) then
              cnt(k) = cnt(k) + 1; ma(k) = ma(k) + x; mg(k) = mg(k) + yv; mg2(k) = mg2(k) + yv**2
           end if
        end do
     end do
  end do
  m = real(n, r8) * (n - 1) / 2
  print '(a,2f10.4,f12.3)', 'fora da diagonal:', sg/m, sa/m, (sga - sg*sa/m) / sqrt((sgg - sg**2/m) * (saa - sa**2/m))
  print '(a,f8.3)', 'regressao de G sobre A (fora da diagonal): ', (sga - sg*sa/m) / (saa - sa**2/m)
  print '(a)', 'pares por classe de A:   pares    media A   media G   desvio G'
  do k = 1, 5
     nc = nint(cnt(k))
     if (nc < 2) cycle
     print '(a,f5.2,a,f5.2,a,i11,3f10.4)', '  A em [', max(lim(k), 0.0_r8), ',', min(lim(k+1), 2.0_r8), ')', nc, ma(k)/cnt(k), &
          mg(k)/cnt(k), sqrt(max(0.0_r8, (mg2(k) - mg(k)**2/cnt(k)) / (cnt(k) - 1)))
  end do
contains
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
