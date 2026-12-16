! Aula 1.2 - Controle de fluxo: do, select case, if, exit e cycle.
program controle
  implicit none
  integer :: animal, rebanho, sexo, status
  real :: peso, idade

  open(10, file='pesos.txt', status='old')
  do
     read(10, *, iostat=status) animal, rebanho, sexo, peso, idade
     if (status /= 0) exit                ! fim do arquivo: sai do laco
     if (rebanho /= 1) cycle              ! so o rebanho 1: pula os outros
     select case (sexo)
     case (1)
        print '(a,i0,a,f6.1)', 'animal ', animal, ' macho, peso ', peso
     case (2)
        print '(a,i0,a,f6.1)', 'animal ', animal, ' femea, peso ', peso
     case default
        print '(a,i0,a)', 'animal ', animal, ' sexo desconhecido'
     end select
  end do
  close(10)
end program controle
