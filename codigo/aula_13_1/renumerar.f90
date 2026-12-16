! Aula 13.1 - renumerador: identificacoes alfanumericas -> 1, 2, 3, ... com pais antes dos filhos.
! Le um pedigree bruto (animal pai mae; "0" = desconhecido) e um arquivo de pesos bruto
! (animal rebanho sexo(M/F) peso idade). Codigo -> numero por tabela hash (Aula 6.2).
! Passos: 1) pedigree: todo codigo novo (animal ou pai) ganha um numero provisorio, na ordem em que
! aparece; pais que nao aparecem como animais entram como fundadores. 2) pesos: controle de
! qualidade. 3) sexo dos pais. 4) geracao de cada animal por busca em profundidade; um animal que
! e ancestral de si mesmo interrompe tudo. 5) numero final: por geracao, e dentro dela pela ordem
! de aparecimento. 6) arquivos numerados e tabelas de correspondencia.
! uso: ./renumerar pedigree_bruto.txt pesos_brutos.txt
!      escreve pedigree_num.txt, pesos_num.txt, tabela_animais.txt e tabela_rebanhos.txt
module tabela_codigos
  implicit none
  integer, parameter :: tam = 20                 ! tamanho maximo de um codigo
  type tabela
     integer :: m = 0, n = 0
     character(len=tam), allocatable :: chave(:)  ! posicao na tabela -> codigo
     integer, allocatable :: valor(:)             ! posicao na tabela -> numero (0 = livre)
     character(len=tam), allocatable :: codigo(:) ! numero -> codigo (para devolver os resultados)
  end type
contains
  subroutine criar(t, m)
    type(tabela), intent(out) :: t
    integer, intent(in) :: m
    t%m = m; t%n = 0
    allocate(t%chave(m), t%valor(m), t%codigo(m)); t%valor = 0
  end subroutine
  integer function endereco(c, m)               ! h = (31 h + caractere) mod m, letra a letra
    character(len=*), intent(in) :: c
    integer, intent(in) :: m
    integer :: k
    endereco = 0
    do k = 1, len_trim(c)
       endereco = mod(31 * endereco + ichar(c(k:k)), m)
    end do
    endereco = endereco + 1
  end function
  integer function numero(t, c, novo)           ! numero do codigo; se nao existe, cria (novo = .true.)
    type(tabela), intent(inout) :: t
    character(len=*), intent(in) :: c
    logical, intent(out) :: novo
    integer :: h
    h = endereco(c, t%m); novo = .false.
    do while (t%valor(h) /= 0)                   ! enderecamento aberto linear
       if (t%chave(h) == c) then
          numero = t%valor(h); return
       end if
       h = mod(h, t%m) + 1
    end do
    if (t%n + 1 > 0.7 * t%m) stop 'tabela cheia demais: aumente m'
    t%n = t%n + 1; t%chave(h) = c; t%valor(h) = t%n; t%codigo(t%n) = c
    numero = t%n; novo = .true.
  end function
end module

program renumerar
  use tabela_codigos
  implicit none
  integer, parameter :: maxa = 1000
  type(tabela) :: animais, rebanhos
  character(len=200) :: arq_ped, arq_pes
  character(len=tam) :: ca, cp, cm, creb
  character(len=4) :: csexo
  integer :: pai(maxa), mae(maxa), sexo(maxa), ger(maxa), estado(maxa), novo_num(maxa), ordem(maxa)
  logical :: no_pedigree(maxa), com_registro(maxa), usado_pai(maxa), usado_mae(maxa)
  integer :: reg_animal(maxa), reg_reb(maxa), reg_sexo(maxa), nreg, nped
  real :: reg_peso(maxa), peso
  integer :: idade, reg_idade(maxa), st, i, a, g, k, nger, problemas, ciclo
  logical :: novo
  call get_command_argument(1, arq_ped); call get_command_argument(2, arq_pes)
  call criar(animais, 2 * maxa + 1); call criar(rebanhos, 101)
  pai = 0; mae = 0; sexo = 0; no_pedigree = .false.; com_registro = .false.
  usado_pai = .false.; usado_mae = .false.; problemas = 0
  ! 1) pedigree
  open(10, file=trim(arq_ped), status='old'); nped = 0
  do
     read(10, *, iostat=st) ca, cp, cm
     if (st /= 0) exit
     nped = nped + 1
     a = numero(animais, ca, novo)
     if (no_pedigree(a)) then
        print '(3a)', 'AVISO: animal repetido no pedigree: ', trim(ca), ' (fica a primeira linha)'
        cycle
     end if
     no_pedigree(a) = .true.
     if (cp /= '0') then
        pai(a) = numero(animais, cp, novo); usado_pai(pai(a)) = .true.
     end if
     if (cm /= '0') then
        mae(a) = numero(animais, cm, novo); usado_mae(mae(a)) = .true.
     end if
  end do
  close(10)
  print '(a,i4,a,i4,a)', 'pedigree: ', nped, ' linhas, ', animais%n, ' animais (com os pais)'
  k = 0
  do i = 1, animais%n
     if (.not. no_pedigree(i)) k = k + 1
  end do
  print '(a,i4,a)', '   pais que nao aparecem como animais: ', k, ' (entram como fundadores)'
  ! 2) pesos: controle de qualidade de cada registro
  open(11, file=trim(arq_pes), status='old'); nreg = 0
  do
     read(11, *, iostat=st) ca, creb, csexo, peso, idade
     if (st /= 0) exit
     a = numero(animais, ca, novo)
     if (novo) print '(3a)', 'AVISO: ', trim(ca), ' tem registro mas nao esta no pedigree (entra como fundador)'
     if (com_registro(a)) then
        print '(3a)', 'ERRO: registro repetido de ', trim(ca), ' (descartado)'; problemas = problemas + 1; cycle
     end if
     if (csexo /= 'M' .and. csexo /= 'F') then
        print '(5a)', 'ERRO: sexo invalido "', trim(csexo), '" em ', trim(ca), ' (registro descartado)'
        problemas = problemas + 1; cycle
     end if
     if (peso < 50 .or. peso > 500) then
        print '(3a,f8.1,a)', 'ERRO: peso fora do intervalo em ', trim(ca), ':', peso, ' kg (registro descartado)'
        problemas = problemas + 1; cycle
     end if
     com_registro(a) = .true.; sexo(a) = 1; if (csexo == 'F') sexo(a) = 2
     nreg = nreg + 1
     reg_animal(nreg) = a; reg_reb(nreg) = numero(rebanhos, creb, novo); reg_sexo(nreg) = sexo(a)
     reg_peso(nreg) = peso; reg_idade(nreg) = idade
  end do
  close(11)
  print '(a,i4,a,i3,a)', 'pesos: ', nreg, ' registros validos em ', rebanhos%n, ' rebanhos'
  ! 3) sexo dos pais
  do i = 1, animais%n
     if (usado_pai(i) .and. usado_mae(i)) then
        print '(3a)', 'ERRO: ', trim(animais%codigo(i)), ' aparece como pai e como mae'; problemas = problemas + 1
     else if (usado_pai(i) .and. sexo(i) == 2) then
        print '(3a)', 'ERRO: ', trim(animais%codigo(i)), ' e femea mas aparece como pai'; problemas = problemas + 1
     else if (usado_mae(i) .and. sexo(i) == 1) then
        print '(3a)', 'ERRO: ', trim(animais%codigo(i)), ' e macho mas aparece como mae'; problemas = problemas + 1
     end if
  end do
  ! 4) geracoes por busca em profundidade; estado: 0 = nao visitado, 1 = em visita, 2 = pronto
  estado = 0; ger = 0; ciclo = 0
  do i = 1, animais%n
     if (estado(i) == 0) call visitar(i)
     if (ciclo > 0) exit
  end do
  if (ciclo > 0) then
     print '(3a)', 'ERRO GRAVE: ', trim(animais%codigo(ciclo)), ' e ancestral de si mesmo; renumeracao interrompida'
     stop
  end if
  ! 5) numero final: por geracao, e na geracao pela ordem de aparecimento
  nger = maxval(ger(1:animais%n)); k = 0
  do g = 1, nger
     do i = 1, animais%n
        if (ger(i) == g) then
           k = k + 1; novo_num(i) = k; ordem(k) = i
        end if
     end do
  end do
  print '(a,i3)', 'geracoes: ', nger
  ! 6) arquivos numerados
  open(20, file='pedigree_num.txt', status='replace')
  open(21, file='tabela_animais.txt', status='replace')
  do k = 1, animais%n
     i = ordem(k)
     write(20, '(3i6)') k, num(pai(i)), num(mae(i))
     write(21, '(i6,2x,a,i4)') k, trim(animais%codigo(i)), ger(i)
  end do
  close(20); close(21)
  open(22, file='pesos_num.txt', status='replace')
  do k = 1, animais%n                            ! registros na ordem dos novos numeros
     do i = 1, nreg
        if (novo_num(reg_animal(i)) == k) write(22, '(3i6,f8.1,i6)') k, reg_reb(i), reg_sexo(i), reg_peso(i), reg_idade(i)
     end do
  end do
  close(22)
  open(23, file='tabela_rebanhos.txt', status='replace')
  do k = 1, rebanhos%n
     write(23, '(i6,2x,a)') k, trim(rebanhos%codigo(k))
  end do
  close(23)
  print '(a,i3)', 'problemas encontrados: ', problemas
  print '(a)', 'novo   codigo        geracao   pai   mae'
  do k = 1, animais%n
     i = ordem(k)
     print '(i4,3x,a12,i8,2i6)', k, animais%codigo(i), ger(i), num(pai(i)), num(mae(i))
  end do
contains
  integer function num(i)                        ! numero novo de um pai (0 = desconhecido)
    integer, intent(in) :: i
    num = 0
    if (i > 0) num = novo_num(i)
  end function
  recursive subroutine visitar(i)
    integer, intent(in) :: i
    integer :: gp, gm
    estado(i) = 1; gp = 0; gm = 0
    if (pai(i) > 0) then
       if (estado(pai(i)) == 1) then; ciclo = i; return; end if
       if (estado(pai(i)) == 0) call visitar(pai(i))
       if (ciclo > 0) return
       gp = ger(pai(i))
    end if
    if (mae(i) > 0) then
       if (estado(mae(i)) == 1) then; ciclo = i; return; end if
       if (estado(mae(i)) == 0) call visitar(mae(i))
       if (ciclo > 0) return
       gm = ger(mae(i))
    end if
    ger(i) = 1 + max(gp, gm); estado(i) = 2
  end subroutine
end program
