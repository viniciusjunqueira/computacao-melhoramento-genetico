! Aula 6.2 - custo da tabela hash conforme ela enche (enderecamento aberto linear)
! insere chaves (i, j) aleatorias numa tabela de m = 1 000 003 posicoes
! uso: ./fator_carga 0.7      (fracao final de posicoes ocupadas)
program fator_carga
  implicit none
  integer, parameter :: i8 = selected_int_kind(18), r8 = selected_real_kind(15)
  integer, parameter :: m = 1000003
  integer, allocatable :: ci(:), cj(:)
  integer :: n, k, i, j, tent, e
  integer(i8) :: semente, total, ultimos
  real(r8) :: carga, teoria
  character(len=20) :: arg
  call get_command_argument(1, arg); read(arg, *) carga
  allocate(ci(0:m-1), cj(0:m-1)); ci = 0; cj = 0
  semente = 12345
  n = int(carga * m)
  total = 0; ultimos = 0
  do k = 1, n
     i = 1 + int(aleatorio() * 1000000); j = 1 + int(aleatorio() * 1000000)
     e = int(mod(2654435761_i8 * i + 40503_i8 * j, int(m, i8)))
     tent = 1
     do while (ci(e) /= 0)
        if (ci(e) == i .and. cj(e) == j) exit
        e = e + 1; if (e == m) e = 0
        tent = tent + 1
     end do
     ci(e) = i; cj(e) = j
     total = total + tent
     if (k > n - n / 100) ultimos = ultimos + tent
  end do
  teoria = 0.5_r8 * (1 + 1 / (1 - carga)**2)
  print '(a,i9,a,f5.2)', 'chaves inseridas:', n, '   fator de carga final:', carga
  print '(a,f10.2)', 'tentativas por insercao (media geral):   ', real(total, r8) / n
  print '(a,f10.2)', 'tentativas por insercao (ultimo 1%):     ', real(ultimos, r8) / (n / 100)
  print '(a,f10.2)', 'teoria para uma insercao nessa carga:    ', teoria
contains
  real(r8) function aleatorio()
    semente = mod(16807_i8 * semente, 2147483647_i8)
    aleatorio = real(semente, r8) / 2147483647.0_r8
  end function
end program fator_carga
