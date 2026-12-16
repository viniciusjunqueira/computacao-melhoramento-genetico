! Aula 1.4 - interface generica (um nome, varios tipos) e funcao elemental
module genericos
  implicit none
  integer, parameter :: r4 = selected_real_kind(6), r8 = selected_real_kind(15)
  interface somar
     module procedure somar_r4, somar_r8
  end interface somar
contains
  pure function somar_r4(x) result(s)
    real(r4), intent(in) :: x(:)
    real(r4) :: s
    s = sum(x)
  end function somar_r4
  pure function somar_r8(x) result(s)
    real(r8), intent(in) :: x(:)
    real(r8) :: s
    s = sum(x)
  end function somar_r8
  ! amostragem mendeliana (sem endogamia do animal): escalar ou array
  elemental function var_mendel(fp, fm) result(d)
    real(r8), intent(in) :: fp, fm
    real(r8) :: d
    d = 0.5_r8 - 0.25_r8 * (fp + fm)
  end function var_mendel
end module genericos

program usa_genericos
  use genericos
  implicit none
  real(r4) :: a(3) = [1.5, 2.5, 3.0]
  real(r8) :: b(3) = [1.5_r8, 2.5_r8, 3.0_r8]
  print '(a,f6.2)', 'somar real(4): ', somar(a)
  print '(a,f6.2)', 'somar real(8): ', somar(b)
  print '(a,f8.4)', 'd com pais nao endogamicos:  ', var_mendel(0.0_r8, 0.0_r8)
  print '(a,3f8.4)', 'd para tres pares de pais:  ', &
        var_mendel([0.0_r8, 0.125_r8, 0.0_r8], [0.0_r8, 0.0_r8, 0.25_r8])
end program usa_genericos
