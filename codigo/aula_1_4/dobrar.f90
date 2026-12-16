! Aula 1.4 - resposta da pausa: dobrar um vetor alocavel com move_alloc
program dobrar_vetor
  implicit none
  integer, allocatable :: v(:)
  v = [10, 20, 30]
  call dobrar(v)
  print '(a,i0)', 'tamanho: ', size(v)
  print '(a,*(i4))', 'inicio:  ', v(1:3)
contains
  subroutine dobrar(v)
    integer, allocatable, intent(inout) :: v(:)
    integer, allocatable :: t(:)
    allocate(t(2 * size(v)))
    t = 0
    t(1:size(v)) = v
    call move_alloc(t, v)      ! v passa a ser t; t fica desalocado
  end subroutine dobrar
end program dobrar_vetor
