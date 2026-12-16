! Aula 1.3 - erro comum: indice fora dos limites (rodar com -fcheck=bounds)
program erro_limites
  implicit none
  integer :: n(2), rebanho
  n = 0
  rebanho = 3                 ! um codigo que o programa nao esperava
  n(rebanho) = n(rebanho) + 1
  print *, n
end program erro_limites
