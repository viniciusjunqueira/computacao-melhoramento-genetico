# Métodos computacionais no melhoramento genético

Código e dados das videoaulas do curso **Métodos computacionais no melhoramento genético**:
programação em Fortran, álgebra matricial e genética quantitativa aplicadas à avaliação genética
animal, do primeiro programa até o single-step genômico.

Todos os programas foram escritos do zero para o curso. Cada um reproduz exatamente os números
mostrados nos slides, e todos são testados com gfortran (e com o Intel ifort).

## Organização

```
codigo/            um diretório por aula (aula_X_Y/), com programas, dados de entrada e saídas conferidas
codigo/LEIAME.md   o que cada programa faz e como rodar, aula por aula
codigo/testar.sh   compila e confere os programas de uma aula
dados/             a "Fazenda-Escola": pesos.txt, pedigree.txt e snps.txt (dados fictícios)
```

Formato dos dados:

| arquivo | colunas |
|---|---|
| `pesos.txt` | animal, rebanho, sexo (1 = macho, 2 = fêmea), peso ao desmame (kg), idade ao desmame (dias) |
| `pedigree.txt` | animal, pai, mãe (0 = desconhecido) |
| `snps.txt` | animal e genótipos (0/1/2) de 6 SNPs, animais 3 a 6 |

## Como compilar e testar

Precisa de um compilador Fortran (gfortran 10 ou mais novo) e, a partir do Módulo 7, de LAPACK e BLAS.

```bash
# Ubuntu/Debian
sudo apt install gfortran liblapack-dev libblas-dev
# macOS (Homebrew)
brew install gcc
export SDKROOT=$(xcrun --show-sdk-path)
```

Um programa:

```bash
cd codigo/aula_0_1
gfortran -Wall -fcheck=all -o ola_rebanho ola_rebanho.f90
./ola_rebanho
```

Os programas que usam LAPACK, OpenMP ou mais de um arquivo trazem nas primeiras linhas um
comentário `! LIGAR:` com as opções de ligação (por exemplo `-llapack -lblas` ou `-fopenmp`).

Todos os programas de uma aula, comparando com as saídas conferidas:

```bash
cd codigo
./testar.sh aula_5_3
```

## As aulas

| Módulo | Aulas |
|---|---|
| 0. Introdução | 0.1 Por que computação no melhoramento |
| 1. Fortran e engenharia de software | 1.1 Engenharia de software para pesquisadores · 1.2 Fortran 90 básico I · 1.3 Fortran 90 básico II · 1.4 Fortran 95 e 2003 · 1.5 Compilação, depuração e migração do Fortran 77 |
| 2. Paralelismo | 2.1 Usando vários núcleos com OpenMP |
| 3. Modelos lineares | 3.1 Das observações às equações normais · 3.2 Covariáveis e covariáveis aninhadas |
| 4. Várias características | 4.1 Equações para várias características · 4.2 Características ausentes e modelos diferentes |
| 5. Modelo animal | 5.1 Efeitos aleatórios e a matriz A · 5.2 Construindo A⁻¹ diretamente · 5.3 O modelo animal completo |
| 6. Armazenamento e busca | 6.1 Formatos de armazenamento esparso · 6.2 Algoritmos de busca e tabelas hash |
| 7. Métodos diretos | 7.1 Eliminação de Gauss e Cholesky · 7.2 Fatoração esparsa, inversão esparsa e precisão numérica |
| 8. Métodos iterativos | 8.1 Jacobi, Gauss-Seidel e SOR · 8.2 Convergência e gradiente conjugado · 8.3 Iteração nos dados |
| 9. Componentes de variância | 9.1 REML e o algoritmo EM · 9.2 EM, Newton, scoring e AI-REML · 9.3 Método R |
| 10. Métodos bayesianos | 10.1 Do teorema de Bayes ao amostrador de Gibbs · 10.2 Usando o amostrador na prática |
| 11. Modelos multicaracterísticas | 11.1 Transformação canônica e representação implícita |
| 12. Genômica | 12.1 Da matriz A para G e H · 12.2 Ajustes finos e o algoritmo APY |
| 13. Manipulação de dados | 13.1 Renumeração, ordenação e ferramentas Unix |

As videoaulas estão na playlist do curso no YouTube (link em breve).

## Licença

Código sob a licença MIT (arquivo `LICENSE`). Os dados da Fazenda-Escola são fictícios e podem
ser usados livremente.
