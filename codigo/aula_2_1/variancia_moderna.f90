! Aula 2.1 - resposta do exercicio da Aula 1.5: o trecho F77 da variancia modernizado
program testev
  implicit none
  real :: p(6) = [250., 230., 260., 210., 245., 220.]
  write(*, '(a,f10.4)') ' VARIANCIA: ', varia(p)
contains
  pure function varia(x) result(v)
    real, intent(in) :: x(:)
    real :: v, xm
    xm = sum(x) / size(x)
    v = sum((x - xm)**2) / (size(x) - 1)
  end function varia
end program testev
