! Aula 1.2 - Erro comum: formato estreito demais imprime asteriscos.
program estreito
  implicit none
  print '(a,f6.2)', 'cabe:     ', 246.67
  print '(a,f6.2)', 'nao cabe: ', 2466.67
end program estreito
