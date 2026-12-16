! Aula 9.1 - log-verossimilhanca REML contra h2 num rebanho simulado
! simula N animais (pedigree da Aula 6.1, 1 rebanho por 100 animais, fundadores sem registro)
! com h2 verdadeira; para cada h2 da grade, alfa = (1 - h2)/h2, resolve as MME (cheias,
! Cholesky da LAPACK) e usa a melhor se2 para aquele h2 (verossimilhanca "perfilada").
! uso: ./logvero N h2
! LIGAR: -llapack -lblas
program logvero
  implicit none
  integer, parameter :: i8 = selected_int_kind(18), r8 = selected_real_kind(15)
  integer :: n, nreb, neq, nreg, i, k, g, info
  integer(i8) :: semente
  integer, allocatable :: pai(:), mae(:), reb(:)
  real(r8), allocatable :: c(:,:), ainv(:,:), b(:), s(:), y(:), verd(:)
  real(r8) :: h2v, sa, se, h2, alfa, se2, sa2, yy, logdet_ainv, ldc, logl, melhor, h2_melhor
  character(len=20) :: arg
  call get_command_argument(1, arg); read(arg, *) n
  call get_command_argument(2, arg); read(arg, *) h2v
  nreb = max(1, n / 100); neq = nreb + n
  allocate(pai(n), mae(n), reb(n), y(n), verd(n), ainv(n, n), c(neq, neq), b(neq), s(neq))
  semente = 12345; sa = sqrt(400 * h2v); se = sqrt(400 * (1 - h2v))     ! variancia fenotipica 400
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
  print '(a,i6,a,i6,a,i4,a,f5.2)', 'animais: ', n, '  registros: ', nreg, '  rebanhos: ', nreb, '  h2 verdadeira: ', h2v
  print '(a)', '   h2      sa2      se2     logL'
  melhor = -huge(1.0_r8); h2_melhor = 0
  do g = 1, 19
     h2 = 0.05_r8 * g; alfa = (1 - h2) / h2
     c = 0; b = 0
     do i = n / 10 + 1, n                         ! X'X, X'Z, Z'Z e lado direito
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
     se2 = (yy - dot_product(s, b)) / (nreg - nreb)      ! a melhor se2 para este h2
     sa2 = se2 / alfa
     logl = -0.5_r8 * (nreg * log(se2) + n * log(sa2) - logdet_ainv + ldc - neq * log(se2) &
                       + (yy - dot_product(s, b)) / se2)
     print '(f6.2,2f9.1,f10.2)', h2, sa2, se2, logl
     if (logl > melhor) then
        melhor = logl; h2_melhor = h2
     end if
  end do
  print '(a,f5.2)', 'maximo da grade em h2 = ', h2_melhor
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
  subroutine pacote(i, p, m)                        ! A^-1 e log|A^-1| = -soma log d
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
end program logvero
