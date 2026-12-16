! Aula 1.3 - programa principal curto: toda a logica esta no modulo estatisticas
! LIGAR: estatisticas.f90
program medias_modulo
  use estatisticas
  implicit none
  integer,  allocatable :: rebanho(:), sexo(:), n(:)
  real(r8), allocatable :: peso(:), media(:)

  call ler_dados('pesos.txt', rebanho, sexo, peso)

  call media_por_nivel(rebanho, peso, n, media)
  call imprimir('Rebanho   N   Media (kg)', n, media)

  call media_por_nivel(sexo, peso, n, media)
  call imprimir('Sexo      N   Media (kg)', n, media, casas=1)
end program medias_modulo
