! Aula 6.1 - acumular as MME em listas ligadas (uma lista por linha, colunas em ordem)
! os "ponteiros" sao um vetor de inteiros: prox(k) = posicao do proximo no da linha
! uso: ./lista_ligada      (mostra cada operacao na linha 3 e as listas finais)
program lista_ligada
  implicit none
  integer, parameter :: r8 = selected_real_kind(15), nreb = 2, maxn = 100, neq = 8
  real(r8), parameter :: alfa = 3
  integer :: cabeca(neq), col(maxn), prox(maxn), nnos, i, k, animal, reb, sexo, status
  integer :: pai(6), mae(6)
  real(r8) :: val(maxn), y
  cabeca = 0; nnos = 0
  open(10, file='pesos.txt', status='old')
  do
     read(10, *, iostat=status) animal, reb, sexo, y
     if (status /= 0) exit
     call somar(reb, reb, 1.0_r8); call somar(reb, nreb + animal, 1.0_r8)
     call somar(nreb + animal, nreb + animal, 1.0_r8)
  end do
  close(10)
  open(10, file='pedigree.txt', status='old')
  do i = 1, 6
     read(10, *) animal, pai(i), mae(i)
  end do
  close(10)
  do i = 1, 6
     call pacote(i, pai(i), mae(i))
  end do
  print '(a)', 'listas finais (coluna:valor  [posicao do no na memoria])'
  do i = 1, neq
     write(*, '(a,i1,a)', advance='no') 'linha ', i, ': '
     k = cabeca(i)
     do while (k /= 0)
        write(*, '(i1,a,f5.1,a,i2,a)', advance='no') col(k), ':', val(k), ' [', k, ']  '
        k = prox(k)
     end do
     print *
  end do
  print '(a,i3)', 'nos usados: ', nnos
contains
  subroutine somar(i0, j0, v)
    integer, intent(in) :: i0, j0
    real(r8), intent(in) :: v
    integer :: i, j, k, ant
    i = min(i0, j0); j = max(i0, j0)
    ant = 0; k = cabeca(i)
    do while (k /= 0)                    ! anda ate a coluna j ou a primeira maior
       if (col(k) >= j) exit
       ant = k; k = prox(k)
    end do
    if (k /= 0) then
       if (col(k) == j) then             ! ja existe: so soma
          val(k) = val(k) + v
          if (i == 3) print '(a,i1,a,f5.1,a,f5.1)', '  (3,', j, ') existe: soma ', v, ' -> ', val(k)
          return
       end if
    end if
    nnos = nnos + 1                      ! novo no no fim da memoria...
    col(nnos) = j; val(nnos) = v; prox(nnos) = k
    if (ant == 0) then                   ! ...ligado no inicio da lista
       cabeca(i) = nnos
    else                                 ! ...ou entre 'ant' e 'k'
       prox(ant) = nnos
    end if
    if (i == 3) print '(a,i1,a,f5.1,a,i2)', '  (3,', j, ') novo: valor ', v, ' no ', nnos
  end subroutine
  subroutine pacote(i, p, m)
    integer, intent(in) :: i, p, m
    integer :: ind(3), n, k1, k2
    real(r8) :: v(3), d
    n = 1; ind(1) = nreb + i; v(1) = 1; d = 1
    if (p > 0) then; n = n + 1; ind(n) = nreb + p; v(n) = -0.5_r8; d = d - 0.25_r8; end if
    if (m > 0) then; n = n + 1; ind(n) = nreb + m; v(n) = -0.5_r8; d = d - 0.25_r8; end if
    do k1 = 1, n
       do k2 = k1, n
          call somar(ind(k1), ind(k2), alfa / d * v(k1) * v(k2))
       end do
    end do
  end subroutine
end program lista_ligada
