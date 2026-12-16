! Aula 6.2 - tabela hash de 11 posicoes, h = mod(31 i + j, 11), enderecamento aberto
! uso: ./hash_exemplo      (insere 5 pares e mostra a colisao)
program hash_exemplo
  implicit none
  integer, parameter :: m = 11
  integer :: ti(0:m-1), tj(0:m-1), pares(2, 6), k, e, tent
  pares = reshape([1,1, 1,3, 3,3, 3,5, 5,5, 5,3], [2, 6])
  ti = 0; tj = 0                        ! 0 = posicao livre
  do k = 1, 6
     call inserir(pares(1, k), pares(2, k), e, tent)
  end do
  print '(a)', 'tabela final (endereco: par)'
  do e = 0, m - 1
     if (ti(e) > 0) then
        print '(i4,a,i1,a,i1,a)', e, ':  (', ti(e), ',', tj(e), ')'
     else
        print '(i4,a)', e, ':  livre'
     end if
  end do
  print '(a,f5.2)', 'fator de carga: ', count(ti > 0) / real(m)
contains
  subroutine inserir(i0, j0, e, tent)
    integer, intent(in) :: i0, j0
    integer, intent(out) :: e, tent
    integer :: i, j
    i = min(i0, j0); j = max(i0, j0)    ! simetrica: guardar so (min, max)
    e = mod(31 * i + j, m); tent = 1
    do
       if (ti(e) == 0) then             ! livre: guarda aqui
          ti(e) = i; tj(e) = j
          print '(a,i1,a,i1,a,i3,a,i2,a)', '(', i0, ',', j0, ')  h =', mod(31 * i + j, m), '  -> endereco ', e, '  (novo)'
          return
       else if (ti(e) == i .and. tj(e) == j) then   ! ja existe: somaria o valor
          print '(a,i1,a,i1,a,i3,a,i2,a)', '(', i0, ',', j0, ')  h =', mod(31 * i + j, m), '  -> endereco ', e, '  (ja existe)'
          return
       end if
       print '(a,i1,a,i1,a,i3,a,i1,a,i1,a)', '(', i0, ',', j0, ')  colisao no endereco', e, ' ocupado por (', ti(e), ',', tj(e), ')'
       e = mod(e + 1, m); tent = tent + 1   ! tenta o proximo (volta ao 0 no fim)
    end do
  end subroutine
end program hash_exemplo
