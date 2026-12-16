! Aula 12.1 - da matriz A para G e H: single-step na Fazenda-Escola (modelo da Aula 5.3)
! le genotipos.txt (animal e numero de copias do alelo de referencia em cada SNP),
! pesos.txt e pedigree.txt; calcula p, Z = M - 2p, G = ZZ'/[2 soma p(1-p)];
! compara com A22; ajusta a escala (G* = a + b G, medias da diagonal e de fora da
! diagonal iguais as de A22); mistura Gw = 0,95 G* + 0,05 A22; monta
! H^-1 = A^-1 + [0 0; 0 Gw^-1 - A22^-1] e resolve as MME com alfa = 3.
program ssgblup
  implicit none
  integer, parameter :: r8 = selected_real_kind(15), nreb = 2, na = 6, ng = 4, nsnp = 6
  real(r8), parameter :: alfa = 3
  integer :: gen(ng), pai(na), mae(na), i, j, k, st, animal, reb, sexo
  real(r8) :: m(ng, nsnp), p(nsnp), z(ng, nsnp), g(ng, ng), a(na, na), a22(ng, ng), ainv(na, na)
  real(r8) :: gs(ng, ng), gw(ng, ng), dif(ng, ng), c(nreb+na, nreb+na), rhs(nreb+na), sol(2, nreb+na)
  real(r8) :: escala, dg, og, da, oa, b, a0, y, d, cf(3)
  integer :: ind(3), nc, modo
  ! ---- genotipos ----
  open(10, file='genotipos.txt', status='old')
  do i = 1, ng
     read(10, *) gen(i), m(i, :)
  end do
  close(10)
  p = sum(m, 1) / (2 * ng)                     ! frequencia do alelo de referencia
  do j = 1, nsnp
     z(:, j) = m(:, j) - 2 * p(j)
  end do
  escala = 2 * sum(p * (1 - p))
  !$omp parallel do private(j)
  do i = 1, ng                                 ! G = Z Z' / escala (linhas independentes)
     do j = 1, ng
        g(i, j) = dot_product(z(i, :), z(j, :)) / escala
     end do
  end do
  !$omp end parallel do
  ! ---- pedigree: A (metodo tabular) e A^-1 (regras de Henderson) ----
  open(10, file='pedigree.txt', status='old')
  do i = 1, na
     read(10, *) animal, pai(i), mae(i)
  end do
  close(10)
  a = 0; ainv = 0
  do i = 1, na
     do j = 1, i - 1
        a(i, j) = 0.5_r8 * (val(j, pai(i)) + val(j, mae(i))); a(j, i) = a(i, j)
     end do
     a(i, i) = 1
     if (pai(i) > 0 .and. mae(i) > 0) a(i, i) = 1 + 0.5_r8 * a(pai(i), mae(i))
     nc = 1; ind(1) = i; cf(1) = 1; d = 1
     if (pai(i) > 0) then; nc = nc + 1; ind(nc) = pai(i); cf(nc) = -0.5_r8; d = d - 0.25_r8; end if
     if (mae(i) > 0) then; nc = nc + 1; ind(nc) = mae(i); cf(nc) = -0.5_r8; d = d - 0.25_r8; end if
     do j = 1, nc
        do k = 1, nc
           ainv(ind(j), ind(k)) = ainv(ind(j), ind(k)) + cf(j) * cf(k) / d
        end do
     end do
  end do
  a22 = a(gen, gen)                            ! bloco dos genotipados, na ordem de genotipos.txt
  print '(a,6f7.3)', 'p = ', p
  print '(a,f7.4)', '2 soma p(1-p) = ', escala
  call mostra('Z = M - 2p', z, ng, nsnp)
  call mostra('G', g, ng, ng)
  call mostra('A22', a22, ng, ng)
  dg = media_diag(g); og = media_fora(g); da = media_diag(a22); oa = media_fora(a22)
  print '(a,2f8.4,a,2f8.4)', 'medias diagonal / fora:  G ', dg, og, '   A22 ', da, oa
  b = (da - oa) / (dg - og); a0 = da - b * dg  ! G* = a0 + b G
  print '(a,f7.4,a,f7.4,a)', 'ajuste: G* = ', a0, ' + ', b, ' G'
  gs = a0 + b * g
  gw = 0.95_r8 * gs + 0.05_r8 * a22
  call mostra('Gw = 0,95 G* + 0,05 A22', gw, ng, ng)
  dif = inversa(gw, ng) - inversa(a22, ng)
  call mostra('Gw^-1 - A22^-1 (somado ao bloco dos genotipados)', dif, ng, ng)
  ! ---- MME: BLUP (A^-1) e single-step (H^-1) ----
  do modo = 1, 2
     c = 0; rhs = 0
     open(10, file='pesos.txt', status='old')
     do
        read(10, *, iostat=st) animal, reb, sexo, y
        if (st /= 0) exit
        ind(1:2) = [reb, nreb + animal]
        do j = 1, 2
           rhs(ind(j)) = rhs(ind(j)) + y
           do k = 1, 2
              c(ind(j), ind(k)) = c(ind(j), ind(k)) + 1
           end do
        end do
     end do
     close(10)
     c(nreb+1:, nreb+1:) = c(nreb+1:, nreb+1:) + alfa * ainv
     if (modo == 2) c(nreb + gen, nreb + gen) = c(nreb + gen, nreb + gen) + alfa * dif
     sol(modo, :) = matmul(inversa(c, nreb + na), rhs)
  end do
  print '(a)', 'efeito        BLUP   single-step'
  do i = 1, nreb + na
     print '(a,i1,2f12.2)', merge('reb  ', 'anim ', i <= nreb), merge(i, i - nreb, i <= nreb), sol(:, i)
  end do
contains
  real(r8) function val(j, s)                  ! A(j, s), zero se o pai e desconhecido
    integer, intent(in) :: j, s
    val = 0
    if (s > 0) val = a(j, s)
  end function
  real(r8) function media_diag(x)
    real(r8), intent(in) :: x(ng, ng)
    integer :: l
    media_diag = 0
    do l = 1, ng
       media_diag = media_diag + x(l, l) / ng
    end do
  end function
  real(r8) function media_fora(x)
    real(r8), intent(in) :: x(ng, ng)
    media_fora = (sum(x) - ng * media_diag(x)) / (ng * (ng - 1))
  end function
  function inversa(x, nn) result(xi)           ! Gauss-Jordan (matrizes pequenas)
    integer, intent(in) :: nn
    real(r8), intent(in) :: x(nn, nn)
    real(r8) :: xi(nn, nn), t(nn, 2 * nn), piv
    integer :: l, r
    t = 0; t(:, 1:nn) = x
    do l = 1, nn
       t(l, nn + l) = 1
    end do
    do l = 1, nn
       piv = t(l, l); t(l, :) = t(l, :) / piv
       do r = 1, nn
          if (r /= l) t(r, :) = t(r, :) - t(r, l) * t(l, :)
       end do
    end do
    xi = t(:, nn+1:)
  end function
  subroutine mostra(nome, x, nl, ncol)
    character(len=*), intent(in) :: nome
    integer, intent(in) :: nl, ncol
    real(r8), intent(in) :: x(nl, ncol)
    integer :: l
    print '(a)', nome
    do l = 1, nl
       print '(i4,6f9.4)', gen(l), anint(x(l, :) * 1e4_r8) / 1e4_r8 + 0.0_r8
    end do
  end subroutine
end program ssgblup
