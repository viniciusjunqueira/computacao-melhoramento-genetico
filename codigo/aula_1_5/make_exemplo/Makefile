# Aula 1.5 - resposta da pausa: Makefile para o modulo estatisticas + programa
FC     = gfortran
FFLAGS = -O2 -Wall

medias: estatisticas.o medias_modulo.o
	$(FC) $(FFLAGS) -o medias estatisticas.o medias_modulo.o

estatisticas.o: estatisticas.f90
	$(FC) $(FFLAGS) -c estatisticas.f90

medias_modulo.o: medias_modulo.f90 estatisticas.o
	$(FC) $(FFLAGS) -c medias_modulo.f90

limpar:
	rm -f *.o *.mod medias
