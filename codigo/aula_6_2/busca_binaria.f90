! Aula 6.2 - busca linear x busca binaria num vetor ordenado de 16 chaves
! uso: ./busca_binaria      (mostra o caminho da busca de 23 e conta comparacoes)
program busca_binaria
  implicit none
  integer, parameter :: n = 16
  integer :: v(n) = [2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53]
  integer :: k, c, pior_bin, pior_lin, soma_bin, soma_lin, pos
  print '(a,16i4)', 'vetor: ', v
  pos = binaria(23, c, .true.)
  print '(a,i3,a,i2,a)', 'achou 23 na posicao', pos, ' com', c, ' comparacoes'
  pos = binaria(24, c, .true.)
  print '(a,i3,a,i2,a)', '24: resultado', pos, ' (nao existe) com', c, ' comparacoes'
  pior_bin = 0; pior_lin = 0; soma_bin = 0; soma_lin = 0
  do k = 1, n                       ! buscar cada chave que existe
     pos = binaria(v(k), c, .false.)
     pior_bin = max(pior_bin, c); soma_bin = soma_bin + c
     pior_lin = max(pior_lin, k); soma_lin = soma_lin + k     ! linear: k comparacoes
  end do
  print '(a)', '                 media   pior caso'
  print '(a,f6.2,i8)', 'linear:       ', real(soma_lin) / n, pior_lin
  print '(a,f6.2,i8)', 'binaria:      ', real(soma_bin) / n, pior_bin
contains
  integer function binaria(chave, comp, mostrar)   ! devolve a posicao, ou 0
    integer, intent(in) :: chave
    integer, intent(out) :: comp
    logical, intent(in) :: mostrar
    integer :: ini, fim, meio
    ini = 1; fim = n; comp = 0; binaria = 0
    do while (ini <= fim)
       meio = (ini + fim) / 2
       comp = comp + 1
       if (mostrar) print '(a,i3,a,i3,a,i3,a,i3)', '  ini', ini, '  fim', fim, '  meio', meio, '  v(meio)', v(meio)
       if (v(meio) == chave) then
          binaria = meio; return
       else if (v(meio) < chave) then
          ini = meio + 1
       else
          fim = meio - 1
       end if
    end do
  end function
end program busca_binaria
