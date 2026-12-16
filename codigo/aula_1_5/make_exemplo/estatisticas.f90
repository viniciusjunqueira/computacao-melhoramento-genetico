! Aula 1.3 - modulo com as rotinas de leitura e de medias por nivel
module estatisticas
  implicit none
  integer, parameter :: r8 = selected_real_kind(15)
contains

  subroutine ler_dados(arquivo, rebanho, sexo, peso)
    character(len=*), intent(in) :: arquivo
    integer,  allocatable, intent(out) :: rebanho(:), sexo(:)
    real(r8), allocatable, intent(out) :: peso(:)
    integer :: n, i, animal, status
    real(r8) :: idade
    open(10, file=arquivo, status='old')
    n = 0
    do
       read(10, *, iostat=status)
       if (status /= 0) exit
       n = n + 1
    end do
    allocate(rebanho(n), sexo(n), peso(n))
    rewind(10)
    do i = 1, n
       read(10, *) animal, rebanho(i), sexo(i), peso(i), idade
    end do
    close(10)
  end subroutine ler_dados

  ! funciona para qualquer numero de niveis: o maior codigo define o tamanho
  subroutine media_por_nivel(nivel, y, n, media)
    integer,  intent(in) :: nivel(:)
    real(r8), intent(in) :: y(:)
    integer,  allocatable, intent(out) :: n(:)
    real(r8), allocatable, intent(out) :: media(:)
    integer :: k
    allocate(n(maxval(nivel)), media(maxval(nivel)))
    do k = 1, size(n)
       n(k) = count(nivel == k)
       media(k) = sum(y, mask = nivel == k) / n(k)
    end do
  end subroutine media_por_nivel

  subroutine imprimir(titulo, n, media, casas)
    character(len=*), intent(in) :: titulo
    integer,  intent(in) :: n(:)
    real(r8), intent(in) :: media(:)
    integer,  intent(in), optional :: casas
    character(len=20) :: fmt
    integer :: k, d
    d = 2
    if (present(casas)) d = casas
    write(fmt, '(a,i0,a)') '(i7,i4,f13.', d, ')'
    print '(a)', titulo
    do k = 1, size(n)
       print fmt, k, n(k), media(k)
    end do
  end subroutine imprimir

end module estatisticas
