! Aula 1.4 - programa principal: nome do arquivo na linha de comando
! LIGAR: pedigree_mod.f90
program verifica_pedigree
  use mod_pedigree
  implicit none
  type(pedigree) :: ped
  character(len=200) :: arquivo
  integer :: erros
  call get_command_argument(1, arquivo)
  if (len_trim(arquivo) == 0) stop 'uso: verifica_pedigree <arquivo>'
  call ped%ler(trim(arquivo))
  erros = ped%verificar()
  print '(a,a,i0,a,i0,a)', trim(arquivo), ': ', ped%n, ' animais, ', erros, ' problema(s)'
end program verifica_pedigree
