! Aula 12.1 - resposta do exercicio 11.1: estabilidade da transformacao canonica
! Para G0 com covariancia 40 (correlacao genetica 0,28) e 127,28 (0,9), calcula Q e D,
! soma 1 a variancia genetica da caracteristica 1 (um erro de 1% na estimativa) e mede quanto
! os autovetores W giram e quanto Q muda.
! LIGAR: -llapack -lblas
program estabilidade_q
  implicit none
  integer, parameter :: r8 = selected_real_kind(15)
  real(r8) :: r0(2,2), covs(2), q(2,2), qp(2,2), d(2), dp(2), w(2,2), wp(2,2), ang, rel
  integer :: k
  r0 = reshape([300.0_r8, 150.0_r8, 150.0_r8, 600.0_r8], [2,2])
  covs = [40.0_r8, 127.28_r8]
  print '(a)', 'cov12   r_g    d1      d2     d2-d1   giro de W (sa1 + 1)   mudanca relativa de Q'
  do k = 1, 2
     call transformar(covs(k), 0.0_r8, q, d, w)
     call transformar(covs(k), 1.0_r8, qp, dp, wp)
     ang = acos(min(1.0_r8, abs(dot_product(w(:,1), wp(:,1))))) * 180 / acos(-1.0_r8)
     rel = maxval(abs(abs(qp) - abs(q))) / maxval(abs(q))
     print '(f7.2,f6.2,3f8.4,f12.2,a,f15.1,a)', covs(k), covs(k) / sqrt(2.0e4_r8), d, d(2) - d(1), ang, ' graus', 100 * rel, ' %'
  end do
contains
  subroutine transformar(c12, erro, qq, dd, ww)
    real(r8), intent(in) :: c12, erro
    real(r8), intent(out) :: qq(2,2), dd(2), ww(2,2)
    real(r8) :: g0(2,2), v(2,2), lam(2), rmh(2,2), trab(20)
    integer :: info
    g0 = reshape([100.0_r8 + erro, c12, c12, 200.0_r8], [2,2])
    v = r0; call dsyev('V', 'U', 2, v, 2, lam, trab, 20, info)
    rmh = matmul(v, matmul(reshape([1 / sqrt(lam(1)), 0.0_r8, 0.0_r8, 1 / sqrt(lam(2))], [2,2]), transpose(v)))
    ww = matmul(rmh, matmul(g0, rmh)); call dsyev('V', 'U', 2, ww, 2, dd, trab, 20, info)
    qq = matmul(transpose(ww), rmh)
  end subroutine
end program estabilidade_q
