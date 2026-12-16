! Aula 7.2 - preenchimento (fill-in) ao fatorar a matriz "flecha"
! ordem ruim: a linha cheia primeiro; ordem boa: a linha cheia por ultimo
! uso: ./preenchimento n ruim     ou     ./preenchimento n boa
program preenchimento
  implicit none
  integer, parameter :: r8 = selected_real_kind(15)
  real(r8), allocatable :: m(:,:), l(:,:)
  integer :: n, i, j, cheia, nnz_m, nnz_l
  character(len=10) :: arg, ordem
  call get_command_argument(1, arg); read(arg, *) n
  call get_command_argument(2, ordem)
  allocate(m(n, n), l(n, n)); m = 0
  cheia = 1; if (ordem == 'boa') cheia = n        ! posicao da equacao ligada a todas
  do i = 1, n
     m(i, i) = n; m(i, cheia) = 1; m(cheia, i) = 1
  end do
  m(cheia, cheia) = n
  l = 0
  do j = 1, n                                     ! Cholesky
     l(j, j) = sqrt(m(j, j) - sum(l(j, 1:j-1)**2))
     do i = j + 1, n
        l(i, j) = (m(i, j) - sum(l(i, 1:j-1) * l(j, 1:j-1))) / l(j, j)
     end do
  end do
  nnz_m = 0; nnz_l = 0
  print '(a,a)', 'ordem: ', trim(ordem)
  print '(a)', 'M (triangulo inferior)        L'
  do i = 1, n
     do j = 1, n
        if (j <= i) then
           write(*, '(a2)', advance='no') merge(' x', ' .', abs(m(i, j)) > 0)
           if (abs(m(i, j)) > 0) nnz_m = nnz_m + 1
        else
           write(*, '(a2)', advance='no') '  '
        end if
     end do
     write(*, '(a)', advance='no') '      '
     do j = 1, i
        if (abs(l(i, j)) > 1e-12_r8) then
           nnz_l = nnz_l + 1
           write(*, '(a2)', advance='no') merge(' x', ' *', abs(m(i, j)) > 0)   ! * = preenchimento
        else
           write(*, '(a2)', advance='no') ' .'
        end if
     end do
     print *
  end do
  print '(a,i3,a,i3,a,i3)', 'nao nulos: M', nnz_m, '   L', nnz_l, '   preenchimento', nnz_l - nnz_m
end program preenchimento
