! Aula 1.4 - tipo pedigree: le o arquivo e verifica se os pais vem antes dos filhos
module mod_pedigree
  implicit none
  type pedigree
     integer :: n = 0
     integer, allocatable :: id(:), pai(:), mae(:)
   contains
     procedure :: ler
     procedure :: verificar
  end type pedigree
contains
  subroutine ler(p, arquivo)
    class(pedigree), intent(inout) :: p
    character(len=*), intent(in) :: arquivo
    integer :: i, status
    open(10, file=arquivo, status='old')
    p%n = 0
    do
       read(10, *, iostat=status)
       if (status /= 0) exit
       p%n = p%n + 1
    end do
    allocate(p%id(p%n), p%pai(p%n), p%mae(p%n))
    rewind(10)
    do i = 1, p%n
       read(10, *) p%id(i), p%pai(i), p%mae(i)
    end do
    close(10)
  end subroutine ler

  ! devolve o numero de problemas; pos(id) = linha em que o animal aparece
  function verificar(p) result(erros)
    class(pedigree), intent(in) :: p
    integer :: erros, i
    integer, allocatable :: pos(:)
    allocate(pos(maxval(p%id)))
    pos = 0
    erros = 0
    do i = 1, p%n
       pos(p%id(i)) = i
    end do
    do i = 1, p%n
       call conferir(i, p%pai(i), 'pai')
       call conferir(i, p%mae(i), 'mae')
    end do
  contains
    subroutine conferir(i, pai, quem)
      integer, intent(in) :: i, pai
      character(len=*), intent(in) :: quem
      if (pai == 0) return
      if (pai > size(pos)) then
         erros = erros + 1
         print '(a,i0,3a,i0,a)', 'animal ', p%id(i), ': ', quem, ' ', pai, ' nao esta no arquivo'
      else if (pos(pai) == 0) then
         erros = erros + 1
         print '(a,i0,3a,i0,a)', 'animal ', p%id(i), ': ', quem, ' ', pai, ' nao esta no arquivo'
      else if (pos(pai) > i) then
         erros = erros + 1
         print '(a,i0,3a,i0,a,i0)', 'animal ', p%id(i), ': ', quem, ' ', pai, ' so aparece na linha ', pos(pai)
      end if
    end subroutine conferir
  end function verificar
end module mod_pedigree
