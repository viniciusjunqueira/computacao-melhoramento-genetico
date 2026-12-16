! Aula 5.2 - Etapa 1: A-inversa pelas regras de contribuicao, SEM endogamia.
! Uso: ./ainv_etapa1 pedigree.txt
program ainv_etapa1
  implicit none
  integer, parameter :: r8 = selected_real_kind(15)
  integer, allocatable :: pai(:), mae(:)
  real(r8), allocatable :: ainv(:,:)
  integer :: n, i
  character(len=200) :: arquivo

  call get_command_argument(1, arquivo)
  if (len_trim(arquivo) == 0) arquivo = 'pedigree.txt'
  call ler_pedigree(trim(arquivo), n, pai, mae)

  allocate(ainv(n,n));  ainv = 0
  do i = 1, n
     call contribuicao(i, pai(i), mae(i), ainv)
  end do

  print '(a)', 'A-inversa (regras sem endogamia):'
  do i = 1, n
     print '(*(f9.4))', ainv(i,:)
  end do

contains

  subroutine ler_pedigree(nome, n, pai, mae)
    character(*), intent(in) :: nome
    integer, intent(out) :: n
    integer, allocatable, intent(out) :: pai(:), mae(:)
    integer :: animal, p, m, status
    n = 0
    open(10, file=nome, status='old', action='read')
    do                                  ! 1a leitura: contar animais
       read(10, *, iostat=status) animal, p, m
       if (status /= 0) exit
       n = n + 1
    end do
    allocate(pai(n), mae(n))
    rewind(10)
    do i = 1, n                         ! 2a leitura: guardar pais
       read(10, *) animal, pai(animal), mae(animal)
    end do
    close(10)
  end subroutine ler_pedigree

  subroutine contribuicao(animal, p, m, ainv)
    integer, intent(in) :: animal, p, m
    real(r8), intent(inout) :: ainv(:,:)
    integer :: ind(3), k1, k2, nind
    real(r8) :: coef(3), k
    ! lista: o proprio animal e os pais conhecidos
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
    select case (nind)                  ! k = 1/d
    case (1);  k = 1
    case (2);  k = 4._r8/3
    case (3);  k = 2
    end select
    do k1 = 1, nind                     ! produto externo
       do k2 = 1, nind
          ainv(ind(k1),ind(k2)) = ainv(ind(k1),ind(k2)) &
                                + k*coef(k1)*coef(k2)
       end do
    end do
  end subroutine contribuicao

end program ainv_etapa1
