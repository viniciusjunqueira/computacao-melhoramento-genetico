! Aula 5.2 - Etapa 2: A-inversa COM endogamia dos pais e verificacao A * A-inversa = I.
! A e F vem do metodo tabular (Aula 5.1) - adequado so para pedigrees pequenos.
! Uso: ./ainv_etapa2 pedigree7.txt
program ainv_etapa2
  implicit none
  integer, parameter :: r8 = selected_real_kind(15)
  integer, allocatable :: pai(:), mae(:)
  real(r8), allocatable :: a(:,:), ainv(:,:), f(:), prod(:,:)
  integer :: n, i, j
  character(len=200) :: arquivo

  call get_command_argument(1, arquivo)
  if (len_trim(arquivo) == 0) arquivo = 'pedigree.txt'
  call ler_pedigree(trim(arquivo), n, pai, mae)

  ! --- A e F pelo metodo tabular ---
  allocate(a(n,n), f(n));  a = 0
  do i = 1, n
     do j = 1, i-1
        a(i,j) = 0.5_r8*(parente(j, pai(i)) + parente(j, mae(i)))
        a(j,i) = a(i,j)
     end do
     a(i,i) = 1
     if (pai(i) > 0 .and. mae(i) > 0) a(i,i) = 1 + 0.5_r8*a(pai(i), mae(i))
     f(i) = a(i,i) - 1
  end do

  ! --- A-inversa pelas regras, usando a endogamia dos PAIS ---
  allocate(ainv(n,n));  ainv = 0
  print '(a)', 'animal  pai  mae       F         d         k'
  do i = 1, n
     call contribuicao(i, pai(i), mae(i), f, ainv)
  end do

  print '(/a)', 'A-inversa (com endogamia):'
  do i = 1, n
     print '(*(f9.4))', ainv(i,:)
  end do

  allocate(prod(n,n));  prod = matmul(a, ainv)
  do i = 1, n
     prod(i,i) = prod(i,i) - 1
  end do
  print '(/a,es10.2)', 'Maior desvio de A*A-inversa em relacao a I: ', maxval(abs(prod))

contains

  real(r8) function parente(j, p)      ! a(j,p), valendo 0 se o pai e desconhecido
    integer, intent(in) :: j, p
    parente = 0
    if (p > 0) parente = a(j, p)
  end function parente

  subroutine ler_pedigree(nome, n, pai, mae)
    character(*), intent(in) :: nome
    integer, intent(out) :: n
    integer, allocatable, intent(out) :: pai(:), mae(:)
    integer :: animal, p, m, status
    n = 0
    open(10, file=nome, status='old', action='read')
    do
       read(10, *, iostat=status) animal, p, m
       if (status /= 0) exit
       n = n + 1
    end do
    allocate(pai(n), mae(n))
    rewind(10)
    do i = 1, n
       read(10, *) animal, pai(animal), mae(animal)
    end do
    close(10)
  end subroutine ler_pedigree

  subroutine contribuicao(animal, p, m, f, ainv)
    integer, intent(in) :: animal, p, m
    real(r8), intent(in) :: f(:)
    real(r8), intent(inout) :: ainv(:,:)
    integer :: ind(3), k1, k2, nind
    real(r8) :: coef(3), d, k
    nind = 1
    ind(1) = animal;  coef(1) = 1
    if (p > 0) then
       nind = nind + 1
       ind(nind) = p;  coef(nind) = -0.5_r8
    end if
    if (m > 0) then
       nind = nind + 1
       ind(nind) = m;  coef(nind) = -0.5_r8
    end if
    if (p > 0 .and. m > 0) then
       d = 0.5_r8 - 0.25_r8*(f(p) + f(m))
    else if (p > 0) then
       d = 0.75_r8 - 0.25_r8*f(p)
    else if (m > 0) then
       d = 0.75_r8 - 0.25_r8*f(m)
    else
       d = 1
    end if
    k = 1/d
    print '(i6,2i5,3f10.4)', animal, p, m, f(animal), d, k
    do k1 = 1, nind                     ! produto externo
       do k2 = 1, nind
          ainv(ind(k1),ind(k2)) = ainv(ind(k1),ind(k2)) &
                                + k*coef(k1)*coef(k2)
       end do
    end do
  end subroutine contribuicao

end program ainv_etapa2
