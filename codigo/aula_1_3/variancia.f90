! Aula 1.3 - resposta da pausa: variancia amostral usando so funcoes intrinsecas
program teste_variancia
  implicit none
  integer, parameter :: r8 = selected_real_kind(15)
  real(r8) :: peso(6) = [250, 230, 260, 210, 245, 220]
  print '(a,f10.4)', 'media:     ', sum(peso) / size(peso)
  print '(a,f10.4)', 'variancia: ', variancia(peso)
contains
  pure function variancia(x) result(v)
    real(r8), intent(in) :: x(:)
    real(r8) :: v
    v = sum((x - sum(x) / size(x))**2) / (size(x) - 1)
  end function variancia
end program teste_variancia
