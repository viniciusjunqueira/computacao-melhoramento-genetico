! Aula 2.1 - G = Z Z' (base da matriz genomica) com OpenMP e com BLAS
! uso: ./zzt n m          (confere: traco e soma de G)
!      ./zzt n m tempos   (mede 1, 2, 4 e 8 threads, static x dynamic, e dsyrk)
! LIGAR: -fopenmp -llapack -lblas
program zzt
  use omp_lib
  implicit none
  integer, parameter :: r8 = selected_real_kind(15)
  real(r8), allocatable :: z(:,:), zt(:,:), g(:,:)
  integer :: n, m, nt, k
  integer :: threads(4) = [1, 2, 4, 8]
  character(len=20) :: arg
  real(r8) :: t0, ts, td, t1thread
  call get_command_argument(1, arg); read(arg, *) n
  call get_command_argument(2, arg); read(arg, *) m
  call get_command_argument(3, arg)
  allocate(z(n, m), g(n, n))
  call simular(z)
  zt = transpose(z)                       ! zt(:, i) = linha i de Z, contigua na memoria

  if (arg /= 'tempos') then
     call omp_set_num_threads(4)
     call montar(.true.)
     print '(a,i0,a,i0,a)', 'G = Z Z'' com ', n, ' animais e ', m, ' SNPs'
     print '(a,f16.4)', 'traco(G): ', sum([(g(k, k), k = 1, n)])
     print '(a,f16.4)', 'soma(G):  ', sum(g)
     stop
  end if

  print '(a,i0,a,i0,a)', 'G = Z Z'' com ', n, ' animais e ', m, ' SNPs'
  print '(a)', 'threads   static (s)   dynamic (s)   ganho   eficiencia'
  do k = 1, size(threads)
     nt = threads(k)
     call omp_set_num_threads(nt)
     t0 = omp_get_wtime(); call montar(.false.); ts = omp_get_wtime() - t0
     t0 = omp_get_wtime(); call montar(.true.);  td = omp_get_wtime() - t0
     if (k == 1) t1thread = td
     print '(i7,2f13.3,f8.1,a,f10.0,a)', nt, ts, td, t1thread / td, 'x', 100 * t1thread / td / nt, ' %'
  end do
  t0 = omp_get_wtime()
  call dsyrk('L', 'N', n, m, 1.0_r8, z, n, 0.0_r8, g, n)
  print '(a,f8.3,a)', 'BLAS dsyrk (Accelerate, varias threads): ', omp_get_wtime() - t0, ' s'
contains
  ! genotipos 0, 1, 2 de um gerador simples (igual em qualquer compilador), centrados
  subroutine simular(z)
    real(r8), intent(out) :: z(:,:)
    integer(8) :: x
    integer :: i, j
    x = 12345
    do j = 1, size(z, 2)
       do i = 1, size(z, 1)
          x = mod(1103515245_8 * x + 12345_8, 2147483648_8)
          z(i, j) = real(mod(x / 65536, 3_8), r8) - 1
       end do
    end do
  end subroutine simular

  ! triangulo inferior: a linha i custa i produtos -> custos diferentes por iteracao
  subroutine montar(dinamico)
    logical, intent(in) :: dinamico
    integer :: i, j
    if (dinamico) then
       !$omp parallel do schedule(dynamic) default(none) shared(g, zt, n) private(i, j)
       do i = 1, n
          do j = 1, i
             g(i, j) = dot_product(zt(:, i), zt(:, j))
          end do
       end do
       !$omp end parallel do
    else
       !$omp parallel do schedule(static) default(none) shared(g, zt, n) private(i, j)
       do i = 1, n
          do j = 1, i
             g(i, j) = dot_product(zt(:, i), zt(:, j))
          end do
       end do
       !$omp end parallel do
    end if
    do j = 2, n                 ! completa o triangulo superior
       do i = 1, j - 1
          g(i, j) = g(j, i)
       end do
    end do
  end subroutine montar
end program zzt
