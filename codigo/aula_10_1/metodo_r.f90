! Aula 10.1 (resposta do exercicio 9.3) - Metodo R com a fracao retirada como argumento.
! Aula 9.3 - Metodo R: regressao das predicoes com todos os dados sobre as predicoes
! com parte dos dados; procurar o h2 que da r = 1 (bissecao).
! Mesmo rebanho simulado das Aulas 9.1 e 9.2. As MME sao resolvidas por PCG com o
! produto calculado a partir dos registros e do pedigree (iteracao nos dados, na memoria):
! o metodo so precisa de solucoes.
! uso: ./metodo_r N h2 [amostras] [fracao retirada]   (padrao: 10 amostras, retirando 0.5)
! em cada amostra, bissecao no h2 ate r = 1; o resultado e a media das amostras
program metodo_r
  implicit none
  integer, parameter :: i8 = selected_int_kind(18), r8 = selected_real_kind(15)
  integer :: n, nreb, neq, amostras, i, k, passo, a
  integer(i8) :: semente, semente_amostra
  integer, allocatable :: pai(:), mae(:), reb(:)
  logical, allocatable :: usa(:), tem(:)
  real(r8), allocatable :: y(:), verd(:), ac(:), ap(:), x(:)
  real(r8) :: h2v, sa, se, h2, lo, hi, r, soma, soma2, fracao
  character(len=20) :: arg
  call get_command_argument(1, arg); read(arg, *) n
  call get_command_argument(2, arg); read(arg, *) h2v
  amostras = 10; fracao = 0.5_r8
  if (command_argument_count() > 2) then
     call get_command_argument(3, arg); read(arg, *) amostras
  end if
  if (command_argument_count() > 3) then
     call get_command_argument(4, arg); read(arg, *) fracao
  end if
  nreb = max(1, n / 100); neq = nreb + n
  allocate(pai(n), mae(n), reb(n), y(n), verd(n), usa(n), tem(n), ac(n), ap(n), x(neq))
  semente = 12345; sa = sqrt(400 * h2v); se = sqrt(400 * (1 - h2v))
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
     tem(i) = (i > n / 10)                      ! fundadores sem registro
  end do
  print '(a,i7,a,f5.2,a,i3,a,i3,a)', 'animais: ', n, '   h2 verdadeira: ', h2v, '   amostras: ', amostras, &
       '   (retirando ', nint(100 * fracao), '% dos registros)'
  print '(a)', 'curva r(h2) na amostra 1:'
  do k = 1, 4
     h2 = 0.1_r8 * k + 0.1_r8
     print '(a,f5.2,a,f8.4)', '   h2 =', h2, '   r =', regressao(h2, 1)
  end do
  print '(a)', 'amostra   h2 com r = 1'
  soma = 0; soma2 = 0
  do a = 1, amostras                            ! bissecao em cada amostra: r diminui quando h2 aumenta
     lo = 0.02_r8; hi = 0.98_r8
     do passo = 1, 14
        h2 = (lo + hi) / 2
        r = regressao(h2, a)
        if (r > 1) then
           lo = h2
        else
           hi = h2
        end if
     end do
     h2 = (lo + hi) / 2
     print '(i5,f12.3)', a, h2
     soma = soma + h2; soma2 = soma2 + h2**2
  end do
  print '(a,f6.3,a,f6.3)', 'Metodo R: media h2 = ', soma / amostras, '   desvio entre amostras = ', &
       sqrt(max(0.0_r8, (soma2 - soma**2 / amostras) / max(1, amostras - 1)))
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
  real(r8) function regressao(h2, a)            ! r = cov(a_todos, a_parcial) / var(a_parcial) na amostra a
    real(r8), intent(in) :: h2
    integer, intent(in) :: a
    real(r8) :: alfa, mc, mp, u
    alfa = (1 - h2) / h2
    usa = tem
    call pcg(alfa); ac = x(nreb+1:)             ! todos os dados
    semente_amostra = 987654321_i8 + 7919_i8 * a  ! a amostra a e sempre a mesma, para qualquer h2
    do i = 1, n                                 ! retirar a fracao pedida dos registros, ao acaso
       u = sorteio()                            ! sorteia sempre (o .and. do Fortran pode nao avaliar)
       usa(i) = tem(i) .and. u < 1 - fracao
    end do
    call pcg(alfa); ap = x(nreb+1:)             ! dados parciais
    mc = sum(ac) / n; mp = sum(ap) / n
    regressao = sum((ac - mc) * (ap - mp)) / sum((ap - mp)**2)
  end function
  real(r8) function sorteio()                   ! gerador separado: as amostras nao mudam com h2
    semente_amostra = mod(16807_i8 * semente_amostra, 2147483647_i8)
    sorteio = real(semente_amostra, r8) / 2147483647.0_r8
  end function
  subroutine produto(alfa, v, w)                ! w = M v somando registros e pedigree
    real(r8), intent(in) :: alfa, v(:)
    real(r8), intent(out) :: w(:)
    integer :: i, c, ind(3), k
    real(r8) :: s, d, cf(3)
    w = 0
    do i = 1, n
       if (.not. usa(i)) cycle
       s = v(reb(i)) + v(nreb + i)
       w(reb(i)) = w(reb(i)) + s; w(nreb + i) = w(nreb + i) + s
    end do
    do i = 1, n
       c = 1; ind(1) = nreb + i; cf(1) = 1; d = 1
       if (pai(i) > 0) then; c = c + 1; ind(c) = nreb + pai(i); cf(c) = -0.5_r8; d = d - 0.25_r8; end if
       if (mae(i) > 0) then; c = c + 1; ind(c) = nreb + mae(i); cf(c) = -0.5_r8; d = d - 0.25_r8; end if
       s = sum(cf(1:c) * v(ind(1:c)))
       do k = 1, c
          w(ind(k)) = w(ind(k)) + alfa / d * cf(k) * s
       end do
    end do
  end subroutine
  subroutine pcg(alfa)
    real(r8), intent(in) :: alfa
    real(r8) :: b(neq), diag(neq), r(neq), z(neq), p(neq), q(neq), al, rz, rzn, normb
    integer :: i, rodada
    b = 0; diag = 0
    do i = 1, n
       if (.not. usa(i)) cycle
       b(reb(i)) = b(reb(i)) + y(i); b(nreb + i) = b(nreb + i) + y(i)
    end do
    call diagonal(alfa, diag)
    x = 0; r = b; normb = sqrt(sum(b**2))
    z = r / diag; p = z; rz = dot_product(r, z)
    do rodada = 1, 5000
       call produto(alfa, p, q)
       al = rz / dot_product(p, q)
       x = x + al * p; r = r - al * q
       if (sqrt(sum(r**2)) / normb < 1e-10_r8) exit
       z = r / diag; rzn = dot_product(r, z)
       p = z + rzn / rz * p; rz = rzn
    end do
  end subroutine
  subroutine diagonal(alfa, dg)
    real(r8), intent(in) :: alfa
    real(r8), intent(out) :: dg(:)
    integer :: i, c, ind(3)
    real(r8) :: d, cf(3)
    dg = 0
    do i = 1, n
       if (usa(i)) then
          dg(reb(i)) = dg(reb(i)) + 1; dg(nreb + i) = dg(nreb + i) + 1
       end if
       c = 1; ind(1) = nreb + i; cf(1) = 1; d = 1
       if (pai(i) > 0) then; c = c + 1; ind(c) = nreb + pai(i); cf(c) = -0.5_r8; d = d - 0.25_r8; end if
       if (mae(i) > 0) then; c = c + 1; ind(c) = nreb + mae(i); cf(c) = -0.5_r8; d = d - 0.25_r8; end if
       dg(ind(1:c)) = dg(ind(1:c)) + alfa / d * cf(1:c)**2
    end do
    where (dg == 0) dg = 1                      ! rebanho sem registro na amostra
  end subroutine
end program metodo_r
