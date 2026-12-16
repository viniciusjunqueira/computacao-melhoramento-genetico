! Aula 9.1 - resposta do exercicio 8.3: ler os dados em texto x binario
! grava N registros (animal, rebanho, y) nos dois formatos e le cada arquivo 10 vezes,
! como faria a iteracao nos dados em 10 rodadas.
! uso: ./binario N          (acrescente "tempo" para ver os tempos)
program binario
  implicit none
  integer, parameter :: i8 = selected_int_kind(18), r8 = selected_real_kind(15), rodadas = 10
  integer :: n, i, k, animal, reb, u
  integer(i8) :: semente, tam_txt, tam_bin
  real(r8) :: y, soma_txt, soma_bin, t0, t1, t2
  character(len=20) :: arg
  logical :: tempo
  call get_command_argument(1, arg); read(arg, *) n
  call get_command_argument(2, arg); tempo = (arg == 'tempo')
  semente = 12345
  open(newunit=u, file='dados_tmp.txt', status='replace')
  do i = 1, n
     write(u, '(i9,i7,f10.2)') i, 1 + int(aleatorio() * (n / 100 + 1)), 200 + 100 * aleatorio()
  end do
  close(u)
  open(newunit=u, file='dados_tmp.txt', status='old')   ! o binario guarda exatamente os mesmos numeros
  open(newunit=k, file='dados_tmp.bin', access='stream', form='unformatted', status='replace')
  do i = 1, n
     read(u, *) animal, reb, y
     write(k) animal, reb, y
  end do
  close(u); close(k)
  inquire(file='dados_tmp.txt', size=tam_txt); inquire(file='dados_tmp.bin', size=tam_bin)
  call cpu_time(t0)
  soma_txt = 0
  do k = 1, rodadas
     open(newunit=u, file='dados_tmp.txt', status='old')
     do i = 1, n
        read(u, *) animal, reb, y
        soma_txt = soma_txt + y
     end do
     close(u)
  end do
  call cpu_time(t1)
  soma_bin = 0
  do k = 1, rodadas
     open(newunit=u, file='dados_tmp.bin', access='stream', form='unformatted', status='old')
     do i = 1, n
        read(u) animal, reb, y
        soma_bin = soma_bin + y
     end do
     close(u)
  end do
  call cpu_time(t2)
  print '(a,i10)', 'registros: ', n
  print '(a,i12,a,f6.1,a)', 'texto:   ', tam_txt, ' bytes (', real(tam_txt) / n, ' por registro)'
  print '(a,i12,a,f6.1,a)', 'binario: ', tam_bin, ' bytes (', real(tam_bin) / n, ' por registro)'
  print '(a,l2)', 'mesma soma de y nas 10 leituras: ', abs(soma_txt - soma_bin) < 1e-6_r8 * soma_txt
  if (tempo) then
     print '(a,f8.3,a)', 'texto,   10 leituras: ', t1 - t0, ' s'
     print '(a,f8.3,a)', 'binario, 10 leituras: ', t2 - t1, ' s'
     print '(a,f6.1,a)', 'binario e ', (t1 - t0) / max(t2 - t1, 1e-6_r8), ' vezes mais rapido'
  end if
  open(newunit=u, file='dados_tmp.txt'); close(u, status='delete')
  open(newunit=u, file='dados_tmp.bin'); close(u, status='delete')
contains
  real(r8) function aleatorio()
    semente = mod(16807_i8 * semente, 2147483647_i8)
    aleatorio = real(semente, r8) / 2147483647.0_r8
  end function
end program binario
