C     EXERCICIO (ESCRITO PARA O CURSO): VARIANCIA NO ESTILO FORTRAN 77
      PROGRAM TESTEV
      DIMENSION P(6)
      DATA P /250., 230., 260., 210., 245., 220./
      CALL VARIA(P, 6, V)
      WRITE(*,'(A,F10.4)') ' VARIANCIA: ', V
      END

      SUBROUTINE VARIA(X, N, V)
      DIMENSION X(*)
      S = 0.
      DO 10 I = 1, N
   10 S = S + X(I)
      XM = S / N
      V = 0.
      I = 1
   20 IF (I .GT. N) GOTO 30
      V = V + (X(I) - XM)**2
      I = I + 1
      GOTO 20
   30 V = V / (N - 1)
      RETURN
      END
