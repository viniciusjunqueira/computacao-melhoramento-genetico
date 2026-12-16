! Aula 13.1 - ordenar (merge sort, O(n log n)) e juntar dois arquivos ordenados numa passada.
! Junta os pesos brutos com o pedigree bruto pela identificacao do animal, como o comando join.
! uso: ./juntar pesos_brutos.txt pedigree_bruto.txt     (junta e conta as comparacoes)
!      ./juntar N                                       (so ordena N codigos sorteados: custo)
program juntar
  implicit none
  integer, parameter :: tam = 20, i8 = selected_int_kind(18), r8 = selected_real_kind(15)
  character(len=tam), allocatable :: chave_a(:), chave_b(:), cod(:)
  character(len=200), allocatable :: linha_a(:), linha_b(:)
  integer, allocatable :: ord_a(:), ord_b(:), idx(:)
  integer(i8) :: comparacoes, semente
  character(len=200) :: arg1, arg2
  integer :: na, nb, i, j, n, k, juntos
  call get_command_argument(1, arg1)
  if (command_argument_count() == 1) then          ! custo da ordenacao com N codigos
     read(arg1, *) n
     allocate(cod(n), idx(n)); semente = 2024
     do i = 1, n
        write(cod(i), '(a,i2.2,a,i6.6)') 'BR-', 1 + int(sorteio() * 27), '-', int(sorteio() * 999999)
     end do
     idx = [(i, i = 1, n)]; comparacoes = 0
     call ordenar(cod, idx, n)
     do i = 2, n
        if (cod(idx(i)) < cod(idx(i-1))) stop 'nao ordenou'
     end do
     print '(a,i9,a,i12,a,es10.2,a,es10.2)', 'N =', n, '   comparacoes:', comparacoes, &
          '   N log2 N:', n * log(real(n, r8)) / log(2.0_r8), '   N^2/2:', real(n, r8)**2 / 2
     stop
  end if
  call get_command_argument(2, arg2)
  call ler(trim(arg1), linha_a, chave_a, na); call ler(trim(arg2), linha_b, chave_b, nb)
  allocate(ord_a(na), ord_b(nb)); ord_a = [(i, i = 1, na)]; ord_b = [(i, i = 1, nb)]
  comparacoes = 0
  call ordenar(chave_a, ord_a, na); call ordenar(chave_b, ord_b, nb)
  print '(a,i3,a,i3,a,i5)', 'ordenados: ', na, ' + ', nb, ' linhas, comparacoes: ', comparacoes
  ! juncao: dois ponteiros andam juntos pelos dois arquivos ordenados
  comparacoes = 0; i = 1; j = 1; juntos = 0
  print '(a)', 'animal rebanho sexo peso idade | pai mae'
  do while (i <= na .and. j <= nb)
     comparacoes = comparacoes + 1
     if (chave_a(ord_a(i)) == chave_b(ord_b(j))) then
        k = index(linha_b(ord_b(j)), ' ')
        print '(a,a,a)', trim(linha_a(ord_a(i))), ' | ', trim(adjustl(linha_b(ord_b(j))(k:)))
        juntos = juntos + 1; i = i + 1; j = j + 1
     else if (chave_a(ord_a(i)) < chave_b(ord_b(j))) then
        print '(a,a)', trim(linha_a(ord_a(i))), ' | (nao esta no pedigree)'
        i = i + 1
     else
        j = j + 1
     end if
  end do
  do while (i <= na)
     print '(a,a)', trim(linha_a(ord_a(i))), ' | (nao esta no pedigree)'; i = i + 1
  end do
  print '(a,i3,a,i3,a)', 'juntos: ', juntos, ' em uma passada, ', comparacoes, ' comparacoes'
contains
  real(r8) function sorteio()
    semente = mod(16807_i8 * semente, 2147483647_i8)
    sorteio = real(semente, r8) / 2147483647.0_r8
  end function
  subroutine ler(arq, linha, chave, n)
    character(len=*), intent(in) :: arq
    character(len=200), allocatable, intent(out) :: linha(:)
    character(len=tam), allocatable, intent(out) :: chave(:)
    integer, intent(out) :: n
    character(len=200) :: buf
    integer :: st
    n = 0
    open(10, file=arq, status='old')
    do
       read(10, '(a)', iostat=st) buf
       if (st /= 0) exit
       if (len_trim(buf) > 0) n = n + 1
    end do
    rewind(10); allocate(linha(n), chave(n))
    do st = 1, n
       read(10, '(a)') linha(st)
       read(linha(st), *) chave(st)
    end do
    close(10)
  end subroutine
  subroutine ordenar(c, ord, n)                    ! merge sort de ord pelos codigos c(ord)
    character(len=tam), intent(in) :: c(:)
    integer, intent(inout) :: ord(:)
    integer, intent(in) :: n
    integer :: aux(n), largura, ini, meio, fim, p, q, r
    largura = 1
    do while (largura < n)                          ! junta blocos de 1, 2, 4, ... ja ordenados
       ini = 1
       do while (ini <= n)
          meio = min(ini + largura - 1, n); fim = min(ini + 2 * largura - 1, n)
          p = ini; q = meio + 1; r = ini
          do while (p <= meio .and. q <= fim)
             comparacoes = comparacoes + 1
             if (c(ord(q)) < c(ord(p))) then
                aux(r) = ord(q); q = q + 1
             else
                aux(r) = ord(p); p = p + 1
             end if
             r = r + 1
          end do
          do while (p <= meio); aux(r) = ord(p); p = p + 1; r = r + 1; end do
          do while (q <= fim);  aux(r) = ord(q); q = q + 1; r = r + 1; end do
          ini = ini + 2 * largura
       end do
       ord(1:n) = aux
       largura = 2 * largura
    end do
  end subroutine
end program
