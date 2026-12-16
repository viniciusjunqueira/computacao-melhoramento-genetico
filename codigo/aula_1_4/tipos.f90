! Aula 1.4 - tipo derivado animal e um vetor desse tipo
program tipos
  implicit none
  integer, parameter :: r8 = selected_real_kind(15)
  type animal
     integer  :: id, pai = 0, mae = 0
     real(r8) :: f = 0
  end type animal
  type(animal), allocatable :: ped(:)
  integer :: i
  integer, allocatable :: ids(:)
  ped = [animal(1), animal(2), animal(3, 1, 2), animal(4, 1), &
         animal(5, 3, 4), animal(6, 3, 2)]
  ped(5)%f = 0.125_r8
  print '(a)', '  id pai mae      F'
  do i = 1, size(ped)
     print '(3i4,f7.3)', ped(i)
  end do
  print '(a,i0)', 'filhos do touro 3: ', count(ped%pai == 3)
  ids = ped%id
  print '(a,*(i3))', 'animais com os dois pais: ', pack(ids, ped%pai > 0 .and. ped%mae > 0)
end program tipos
