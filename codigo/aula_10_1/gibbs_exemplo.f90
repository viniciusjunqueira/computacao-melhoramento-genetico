! Aula 10.1 - amostrador de Gibbs nas MME do exemplo da Aula 5.3 (variancias fixas)
! cada efeito e sorteado da sua condicional: normal com
!   media = (b_i - soma_{j/=i} M_ij x_j) / M_ii    e    variancia = se2 / M_ii
! ("Gauss-Seidel com ruido"). Com as variancias fixas, a media posterior e o BLUP e o
! desvio posterior e a raiz da PEV: sqrt(se2 * C^ii).
! uso: ./gibbs_exemplo [rodadas]      (padrao 100000; as 1000 primeiras sao descartadas)
program gibbs_exemplo
  implicit none
  integer, parameter :: i8 = selected_int_kind(18), r8 = selected_real_kind(15), nreb = 2, n = 8
  real(r8), parameter :: alfa = 3, se2 = 300
  real(r8) :: m(n, n), b(n), x(n), s1(n), s2(n), gs(n), cinv(n, n), media, dp, z
  integer(i8) :: semente
  integer :: rodadas, aquec, rodada, i
  character(len=12) :: arg
  rodadas = 100000; aquec = 1000
  if (command_argument_count() > 0) then
     call get_command_argument(1, arg); read(arg, *) rodadas
  end if
  call montar()
  semente = 12345; x = 0; s1 = 0; s2 = 0
  print '(a)', 'rodada 1, equacao 1 (rebanho 1), partindo de x = 0:'
  do rodada = 1, rodadas
     do i = 1, n
        media = (b(i) - dot_product(m(i, :), x) + m(i, i) * x(i)) / m(i, i)
        dp = sqrt(se2 / m(i, i))                  ! desvio-padrao, nao variancia
        z = normal()
        x(i) = media + dp * z
        if (rodada == 1 .and. i == 1) then
           print '(a,f8.2,a,f6.2,a,f7.4,a,f8.2)', '  media ', media, '   desvio ', dp, '   z ', z, '   sorteio ', x(i)
        end if
     end do
     if (rodada <= 3) print '(a,i2,a,8f8.2)', 'rodada', rodada, ':', x
     if (rodada > aquec) then
        s1 = s1 + x; s2 = s2 + x**2
     end if
  end do
  s1 = s1 / (rodadas - aquec); s2 = sqrt(s2 / (rodadas - aquec) - s1**2)
  call gauss_seidel(); call inversa()
  print '(a,i7,a,i5,a)', 'amostras usadas: ', rodadas - aquec, '   (aquecimento ', aquec, ')'
  print '(a)', 'efeito    media post.   BLUP     desvio post.  raiz(PEV)'
  do i = 1, n
     print '(a,i1,4f12.2)', merge('reb  ', 'anim ', i <= nreb), merge(i, i - nreb, i <= nreb), &
          s1(i), gs(i), s2(i), sqrt(se2 * cinv(i, i))
  end do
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
  subroutine montar()                             ! MME: registros + alfa A^-1 (regras de Henderson)
    integer :: animal, reb, sexo, pai, mae, st, c, ind(3), k1, k2
    real(r8) :: y, d, cf(3)
    m = 0; b = 0
    open(10, file='pesos.txt', status='old')
    do
       read(10, *, iostat=st) animal, reb, sexo, y
       if (st /= 0) exit
       ind(1:2) = [reb, nreb + animal]
       do k1 = 1, 2
          b(ind(k1)) = b(ind(k1)) + y
          do k2 = 1, 2
             m(ind(k1), ind(k2)) = m(ind(k1), ind(k2)) + 1
          end do
       end do
    end do
    close(10)
    open(10, file='pedigree.txt', status='old')
    do
       read(10, *, iostat=st) animal, pai, mae
       if (st /= 0) exit
       c = 1; ind(1) = nreb + animal; cf(1) = 1; d = 1
       if (pai > 0) then; c = c + 1; ind(c) = nreb + pai; cf(c) = -0.5_r8; d = d - 0.25_r8; end if
       if (mae > 0) then; c = c + 1; ind(c) = nreb + mae; cf(c) = -0.5_r8; d = d - 0.25_r8; end if
       do k1 = 1, c
          do k2 = 1, c
             m(ind(k1), ind(k2)) = m(ind(k1), ind(k2)) + alfa / d * cf(k1) * cf(k2)
          end do
       end do
    end do
    close(10)
  end subroutine
  subroutine gauss_seidel()                       ! o mesmo laco, sem ruido
    integer :: r, j
    gs = 0
    do r = 1, 2000
       do j = 1, n
          gs(j) = (b(j) - dot_product(m(j, :), gs) + m(j, j) * gs(j)) / m(j, j)
       end do
    end do
  end subroutine
  subroutine inversa()                            ! Gauss-Jordan (matriz pequena)
    real(r8) :: a(n, 2 * n), p
    integer :: k, j
    a = 0; a(:, 1:n) = m
    do k = 1, n
       a(k, n + k) = 1
    end do
    do k = 1, n
       p = a(k, k); a(k, :) = a(k, :) / p
       do j = 1, n
          if (j /= k) a(j, :) = a(j, :) - a(j, k) * a(k, :)
       end do
    end do
    cinv = a(:, n+1:)
  end subroutine
end program gibbs_exemplo
