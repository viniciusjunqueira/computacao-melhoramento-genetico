! Aula 11.1 - transformacao canonica: duas caracteristicas correlacionadas viram duas
! independentes. Q R0 Q' = I e Q G0 Q' = D (diagonal).
!   (a) R0^(-1/2) pelos autovalores de R0; (b) autovetores W de R0^(-1/2) G0 R0^(-1/2);
!   (c) Q = W' R0^(-1/2).
! Depois: rebanho simulado com as duas caracteristicas (mesmo pedigree das Aulas 9-10),
! analise bicaracteristica direta x duas analises de uma caracteristica na escala canonica
! (y* = Q y, alfa_i = 1/d_i) e volta a escala original (a = Q^-1 a*). PCG com o produto
! calculado dos registros e do pedigree (iteracao nos dados, na memoria).
! uso: ./canonica [N] [cov12 de G0] [tempo]     (padrao 2000 e 40)
! LIGAR: -llapack -lblas
program canonica
  implicit none
  integer, parameter :: i8 = selected_int_kind(18), r8 = selected_real_kind(15)
  real(r8) :: g0(2,2), r0(2,2), q(2,2), qinv(2,2), d(2), w(2,2), rmh(2,2), lam(2), v(2,2), tmp(2,2)
  real(r8) :: lg(2,2), lr(2,2), z(2), gi(2,2), ri(2,2), dif, t0, t1, t2
  integer :: n, nreb, i, k, rod2, rod1(2)
  integer(i8) :: semente
  integer, allocatable :: pai(:), mae(:), reb(:)
  real(r8), allocatable :: y(:,:), ys(:,:), verd(:,:), sol2(:,:), sol1(:,:), volta(:,:)
  character(len=20) :: arg
  logical :: tempo
  n = 2000; g0 = reshape([100.0_r8, 40.0_r8, 40.0_r8, 200.0_r8], [2,2])
  r0 = reshape([300.0_r8, 150.0_r8, 150.0_r8, 600.0_r8], [2,2])
  if (command_argument_count() > 0) then
     call get_command_argument(1, arg); read(arg, *) n
  end if
  if (command_argument_count() > 1) then
     call get_command_argument(2, arg); read(arg, *) g0(1,2); g0(2,1) = g0(1,2)
  end if
  call get_command_argument(3, arg); tempo = (arg == 'tempo')
  ! ---- (a) R0^(-1/2) ----
  v = r0; call autovalores(v, lam)
  rmh = matmul(v, matmul(diag(1 / sqrt(lam)), transpose(v)))
  ! ---- (b) autovetores de R0^(-1/2) G0 R0^(-1/2) ----
  w = matmul(rmh, matmul(g0, rmh)); call autovalores(w, d)
  ! ---- (c) Q ----
  q = matmul(transpose(w), rmh)
  qinv = inverte(q)
  print '(a,4f9.2)', 'G0 = ', g0(1,:), g0(2,:)
  print '(a,4f9.2)', 'R0 = ', r0(1,:), r0(2,:)
  print '(a,2f10.4)', 'autovalores de R0:     ', lam
  print '(a,2f10.4)', 'Q, linha 1:            ', q(1,:)
  print '(a,2f10.4)', 'Q, linha 2:            ', q(2,:)
  print '(a,2f10.4)', 'D (variancias genet.): ', d
  print '(a,2f10.4)', 'h2 canonicas d/(1+d):  ', d / (1 + d)
  tmp = anint(matmul(q, matmul(r0, transpose(q))) * 1e6_r8) / 1e6_r8 + 0.0_r8   ! sem -0.000000
  print '(a,4f10.6)', 'Q R0 Q'' = ', tmp(1,:), tmp(2,:)
  tmp = anint(matmul(q, matmul(g0, transpose(q))) * 1e6_r8) / 1e6_r8 + 0.0_r8
  print '(a,4f10.6)', 'Q G0 Q'' = ', tmp(1,:), tmp(2,:)
  print '(a,2f10.4)', 'Q^-1, linha 1:         ', qinv(1,:)
  print '(a,2f10.4)', 'Q^-1, linha 2:         ', qinv(2,:)
  ! ---- rebanho simulado com as duas caracteristicas ----
  nreb = max(1, n / 100)
  allocate(pai(n), mae(n), reb(n), y(2,n), ys(2,n), verd(2,n), sol2(2, nreb + n), sol1(2, nreb + n), volta(2, nreb + n))
  lg = cholesky(g0); lr = cholesky(r0); semente = 12345
  do i = 1, n
     pai(i) = 0; mae(i) = 0
     if (i > n / 10) then
        if (aleatorio() < 0.9_r8) pai(i) = 1 + int(aleatorio() * min(i - 1, 50))
        if (aleatorio() < 0.8_r8) mae(i) = 1 + int(aleatorio() * (i - 1))
        if (mae(i) == pai(i)) mae(i) = 0
     end if
     z = [normal(), normal()]
     verd(:, i) = matmul(lg, z) * sqrt(1 - 0.25_r8 * (count([pai(i), mae(i)] > 0)))
     if (pai(i) > 0) verd(:, i) = verd(:, i) + 0.5_r8 * verd(:, pai(i))
     if (mae(i) > 0) verd(:, i) = verd(:, i) + 0.5_r8 * verd(:, mae(i))
     reb(i) = 1 + int(aleatorio() * nreb)
     z = [normal(), normal()]
     y(:, i) = [200.0_r8, 400.0_r8] + 20 * (reb(i) - nreb / 2.0_r8) / nreb + verd(:, i) + matmul(lr, z)
  end do
  print '(a,i8,a,i8,a)', 'rebanho simulado: ', n, ' animais, ', n - n / 10, ' com as duas caracteristicas'
  ! ---- analise bicaracteristica direta ----
  gi = inverte(g0); ri = inverte(r0)
  call cpu_time(t0)
  call pcg(2, ri, gi, y, sol2, rod2)
  call cpu_time(t1)
  ! ---- canonica: y* = Q y; duas analises de uma caracteristica ----
  ys = matmul(q, y)
  do k = 1, 2
     call pcg(1, reshape([1.0_r8], [1,1]), reshape([1 / d(k)], [1,1]), ys(k:k, :), sol1(k:k, :), rod1(k))
  end do
  volta = matmul(qinv, sol1)                       ! a = Q^-1 a* (e o mesmo para os rebanhos)
  call cpu_time(t2)
  print '(a,i4,a)', 'bicaracteristica direta: ', rod2, ' rodadas de PCG'
  print '(a,2i4,a)', 'canonica: ', rod1, ' rodadas de PCG (uma analise por caracteristica)'
  if (tempo) print '(a,f9.3,a,f9.3,a)', 'tempo: direta ', t1 - t0, ' s   canonica ', t2 - t1, ' s'
  dif = maxval(abs(volta(:, nreb+1:) - sol2(:, nreb+1:)))
  print '(a,a)', 'valores geneticos iguais (diferenca < 1E-6) nas duas analises? ', merge('sim', 'nao', dif < 1e-6_r8)
  if (tempo) print '(a,es10.2)', 'maior diferenca: ', dif
  print '(a)', '  animal  carac.1 direta  canonica   carac.2 direta  canonica'
  do i = n, n - 2, -1
     print '(i8,4f12.3)', i, sol2(1, nreb + i), volta(1, nreb + i), sol2(2, nreb + i), volta(2, nreb + i)
  end do
contains
  function diag(x) result(m)
    real(r8), intent(in) :: x(2)
    real(r8) :: m(2,2)
    m = 0; m(1,1) = x(1); m(2,2) = x(2)
  end function
  subroutine autovalores(a, l)                     ! LAPACK dsyev: autovetores em a (colunas), crescente
    real(r8), intent(inout) :: a(2,2)
    real(r8), intent(out) :: l(2)
    real(r8) :: trab(20)
    integer :: info
    call dsyev('V', 'U', 2, a, 2, l, trab, 20, info)
  end subroutine
  function inverte(a) result(b)
    real(r8), intent(in) :: a(2,2)
    real(r8) :: b(2,2)
    b = reshape([a(2,2), -a(2,1), -a(1,2), a(1,1)], [2,2]) / (a(1,1) * a(2,2) - a(1,2) * a(2,1))
  end function
  function cholesky(a) result(l)
    real(r8), intent(in) :: a(2,2)
    real(r8) :: l(2,2)
    l = 0; l(1,1) = sqrt(a(1,1)); l(2,1) = a(2,1) / l(1,1); l(2,2) = sqrt(a(2,2) - l(2,1)**2)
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
  subroutine produto(t, rinv, ginv, v, out)       ! M v para t caracteristicas, dos registros e do pedigree
    integer, intent(in) :: t
    real(r8), intent(in) :: rinv(t,t), ginv(t,t), v(:,:)
    real(r8), intent(out) :: out(:,:)
    integer :: i, c, ind(3), k
    real(r8) :: s(t), dd, cf(3)
    out = 0
    do i = n / 10 + 1, n                           ! registro: R0^-1 nas posicoes (rebanho, animal)
       s = matmul(rinv, v(:, reb(i)) + v(:, nreb + i))
       out(:, reb(i)) = out(:, reb(i)) + s; out(:, nreb + i) = out(:, nreb + i) + s
    end do
    do i = 1, n                                    ! pedigree: G0^-1 (x) A^-1
       c = 1; ind(1) = nreb + i; cf(1) = 1; dd = 1
       if (pai(i) > 0) then; c = c + 1; ind(c) = nreb + pai(i); cf(c) = -0.5_r8; dd = dd - 0.25_r8; end if
       if (mae(i) > 0) then; c = c + 1; ind(c) = nreb + mae(i); cf(c) = -0.5_r8; dd = dd - 0.25_r8; end if
       s = 0
       do k = 1, c
          s = s + cf(k) * v(:, ind(k))
       end do
       s = matmul(ginv, s) / dd
       do k = 1, c
          out(:, ind(k)) = out(:, ind(k)) + cf(k) * s
       end do
    end do
  end subroutine
  subroutine pcg(t, rinv, ginv, yy, x, rodadas)   ! PCG com precondicionador diagonal
    integer, intent(in) :: t
    real(r8), intent(in) :: rinv(t,t), ginv(t,t), yy(:,:)
    real(r8), intent(out) :: x(:,:)
    integer, intent(out) :: rodadas
    real(r8) :: b(t, nreb+n), dg(t, nreb+n), r(t, nreb+n), zz(t, nreb+n), p(t, nreb+n), qq(t, nreb+n)
    real(r8) :: al, rz, rzn, nb, dd
    integer :: i, c, j
    b = 0; dg = 0
    do i = n / 10 + 1, n
       b(:, reb(i)) = b(:, reb(i)) + matmul(rinv, yy(:, i)); b(:, nreb + i) = b(:, nreb + i) + matmul(rinv, yy(:, i))
       do j = 1, t
          dg(j, reb(i)) = dg(j, reb(i)) + rinv(j,j); dg(j, nreb + i) = dg(j, nreb + i) + rinv(j,j)
       end do
    end do
    do i = 1, n
       dd = 1; c = 0
       if (pai(i) > 0) then; dd = dd - 0.25_r8; c = c + 1; end if
       if (mae(i) > 0) then; dd = dd - 0.25_r8; c = c + 1; end if
       do j = 1, t
          dg(j, nreb + i) = dg(j, nreb + i) + ginv(j,j) / dd
          if (pai(i) > 0) dg(j, nreb + pai(i)) = dg(j, nreb + pai(i)) + 0.25_r8 * ginv(j,j) / dd
          if (mae(i) > 0) dg(j, nreb + mae(i)) = dg(j, nreb + mae(i)) + 0.25_r8 * ginv(j,j) / dd
       end do
    end do
    x = 0; r = b; nb = sqrt(sum(b**2))
    zz = r / dg; p = zz; rz = sum(r * zz)
    do rodadas = 1, 10000
       call produto(t, rinv, ginv, p, qq)
       al = rz / sum(p * qq)
       x = x + al * p; r = r - al * qq
       if (sqrt(sum(r**2)) / nb < 1e-12_r8) exit
       zz = r / dg; rzn = sum(r * zz)
       p = zz + rzn / rz * p; rz = rzn
    end do
  end subroutine
end program canonica
