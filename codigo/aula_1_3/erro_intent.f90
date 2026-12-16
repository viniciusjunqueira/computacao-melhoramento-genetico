! Aula 1.3 - erro comum: modificar um argumento intent(in) (o compilador recusa)
program erro_intent
  implicit none
  real :: x = 1.0
  call dobrar(x)
contains
  subroutine dobrar(a)
    real, intent(in) :: a
    a = 2 * a
  end subroutine dobrar
end program erro_intent
