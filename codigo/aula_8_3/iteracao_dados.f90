! Aula 8.3 - iteracao nos dados: PCG sem montar a matriz
! O produto M p e acumulado lendo os registros (pesos.txt) e o pedigree (pedigree.txt)
! a cada rodada: M = X'X (registros) + alfa A^-1 (pedigree). Modelo da Aula 5.3.
! uso: ./iteracao_dados           (resolve)
!      ./iteracao_dados coluna    (M p com p = e1 e p = e3: colunas da matriz)
program iteracao_dados
  implicit none
  integer, parameter :: r8 = selected_real_kind(15), nreb = 2, n = 8
  real(r8), parameter :: alfa = 3
  real(r8) :: b(n), diag(n), x(n), r(n), z(n), p(n), q(n), al, rz, rzn, normb
  integer :: rodada, leituras, j
  character(len=10) :: arg
  call get_command_argument(1, arg)
  leituras = 0
  if (arg == 'coluna') then
     do j = 1, 3, 2
        p = 0; p(j) = 1
        call produto(p, q)
        print '(a,i1,a,8f6.1)', 'M e', j, ' = ', q
     end do
     stop
  end if
  call preparar()                                 ! uma passada: b e a diagonal
  print '(a,8f7.2)', 'diagonal: ', diag
  x = 0; r = b; normb = sqrt(sum(b**2))
  z = r / diag; p = z; rz = dot_product(r, z)
  do rodada = 1, 100
     call produto(p, q)                           ! le os arquivos de novo
     al = rz / dot_product(p, q)
     x = x + al * p; r = r - al * q
     if (sqrt(sum(r**2)) / normb < 1e-10_r8) exit
     z = r / diag; rzn = dot_product(r, z)
     p = z + rzn / rz * p; rz = rzn
  end do
  print '(a,i3,a)', 'convergiu em ', rodada, ' rodadas'
  print '(a,i4,a)', 'linhas lidas dos arquivos: ', leituras, ' (registros + pedigree, todas as rodadas)'
  print '(a)', 'solucao:'
  print '(8f8.2)', x
contains
  subroutine produto(v, w)                        ! w = M v somando contribuicoes
    real(r8), intent(in) :: v(:)
    real(r8), intent(out) :: w(:)
    integer :: animal, reb, sexo, pai, mae, k, st, c, ind(3)
    real(r8) :: y, s, d, cf(3)
    w = 0
    open(10, file='pesos.txt', status='old')
    do                                            ! registro: x = e_reb + e_animal
       read(10, *, iostat=st) animal, reb, sexo, y
       if (st /= 0) exit
       leituras = leituras + 1
       k = nreb + animal
       s = v(reb) + v(k)                          ! x'v
       w(reb) = w(reb) + s; w(k) = w(k) + s       ! x (x'v)
    end do
    close(10)
    open(10, file='pedigree.txt', status='old')
    do                                            ! animal: alfa/d * c c'
       read(10, *, iostat=st) animal, pai, mae
       if (st /= 0) exit
       leituras = leituras + 1
       call coeficientes(animal, pai, mae, c, ind, cf, d)
       s = sum(cf(1:c) * v(ind(1:c)))
       do k = 1, c
          w(ind(k)) = w(ind(k)) + alfa / d * cf(k) * s
       end do
    end do
    close(10)
  end subroutine
  subroutine coeficientes(i, pai, mae, c, ind, cf, d)
    integer, intent(in) :: i, pai, mae
    integer, intent(out) :: c, ind(3)
    real(r8), intent(out) :: cf(3), d
    c = 1; ind(1) = nreb + i; cf(1) = 1; d = 1
    if (pai > 0) then; c = c + 1; ind(c) = nreb + pai; cf(c) = -0.5_r8; d = d - 0.25_r8; end if
    if (mae > 0) then; c = c + 1; ind(c) = nreb + mae; cf(c) = -0.5_r8; d = d - 0.25_r8; end if
  end subroutine
  subroutine preparar()
    integer :: animal, reb, sexo, pai, mae, k, st, c, ind(3)
    real(r8) :: y, d, cf(3)
    b = 0; diag = 0
    open(10, file='pesos.txt', status='old')
    do
       read(10, *, iostat=st) animal, reb, sexo, y
       if (st /= 0) exit
       k = nreb + animal
       b(reb) = b(reb) + y; b(k) = b(k) + y
       diag(reb) = diag(reb) + 1; diag(k) = diag(k) + 1
    end do
    close(10)
    open(10, file='pedigree.txt', status='old')
    do
       read(10, *, iostat=st) animal, pai, mae
       if (st /= 0) exit
       call coeficientes(animal, pai, mae, c, ind, cf, d)
       diag(ind(1:c)) = diag(ind(1:c)) + alfa / d * cf(1:c)**2
    end do
    close(10)
  end subroutine
end program iteracao_dados
