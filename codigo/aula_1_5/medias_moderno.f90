! Aula 1.5 - o mesmo programa modernizado: modulo, implicit none, alocaveis, do/exit
module dados_rebanho
  implicit none
  integer, parameter :: r8 = selected_real_kind(15)
  integer,  allocatable :: rebanho(:)
  real(r8), allocatable :: peso(:)
contains
  subroutine ler(arquivo)
    character(len=*), intent(in) :: arquivo
    integer :: n, i, status, animal, sexo
    real(r8) :: idade
    open(10, file=arquivo, status='old')
    n = 0
    do
       read(10, *, iostat=status)
       if (status /= 0) exit
       n = n + 1
    end do
    allocate(rebanho(n), peso(n))
    rewind(10)
    do i = 1, n
       read(10, *) animal, rebanho(i), sexo, peso(i), idade
    end do
    close(10)
  end subroutine ler
end module dados_rebanho

program medias
  use dados_rebanho
  implicit none
  integer :: k
  call ler('pesos.txt')
  do k = 1, maxval(rebanho)
     if (count(rebanho == k) == 0) cycle
     print '(i7,i4,f10.2)', k, count(rebanho == k), sum(peso, mask = rebanho == k) / count(rebanho == k)
  end do
end program medias
