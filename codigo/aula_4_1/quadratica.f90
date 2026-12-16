! Aula 4.1 - resposta do exercicio 3.2
! peso = rebanho + sexo + b1*idade + b2*idade**2, com e sem centralizar a idade
! LIGAR: -llapack -lblas
program quadratica
  implicit none
  integer, parameter :: r8 = selected_real_kind(15)
  real(r8) :: dados(6, 5), xtx(5, 5), xty(5), x(5), c
  integer :: i, caso
  open(10, file='pesos.txt', status='old')
  do i = 1, 6
     read(10, *) dados(i, :)
  end do
  close(10)
  print '(a)', '              cond(X''X)      h1       h2       M      b1       b2'
  do caso = 1, 2
     c = 0
     if (caso == 2) c = sum(dados(:, 5)) / 6          ! idade media = 200 dias
     xtx = 0; xty = 0
     do i = 1, 6                                       ! F e a restricao (coluna omitida)
        x = 0
        x(nint(dados(i, 2))) = 1                       ! rebanho 1 ou 2
        if (nint(dados(i, 3)) == 1) x(3) = 1           ! macho
        x(4) = dados(i, 5) - c
        x(5) = (dados(i, 5) - c)**2
        xtx = xtx + spread(x, 2, 5) * spread(x, 1, 5)
        xty = xty + x * dados(i, 4)
     end do
     if (caso == 1) then
        write(*, '(a)', advance='no') 'idade bruta  '
     else
        write(*, '(a)', advance='no') 'centralizada '
     end if
     write(*, '(es9.1)', advance='no') condicao(xtx)
     call resolver(xtx, xty)
     print '(3f9.2,f8.2,f9.4)', xty
  end do
contains
  real(r8) function condicao(m)              ! maior / menor autovalor
    real(r8), intent(in) :: m(:,:)
    real(r8) :: v(size(m,1), size(m,1)), w(size(m,1)), trab(100)
    integer :: info
    v = m
    call dsyev('N', 'L', size(m,1), v, size(m,1), w, trab, size(trab), info)
    condicao = w(size(w)) / w(1)
  end function condicao

  subroutine resolver(a, b)
    real(r8), intent(in) :: a(:,:)
    real(r8), intent(inout) :: b(:)
    real(r8) :: c(size(b), size(b))
    integer :: info
    c = a
    call dposv('L', size(b), 1, c, size(b), b, size(b), info)
    if (info /= 0) stop 'sistema singular'
  end subroutine resolver
end program quadratica
