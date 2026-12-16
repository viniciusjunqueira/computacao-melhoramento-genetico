# Código Fortran das aulas (escrito do zero para o curso)

Cada pasta `aula_X_Y/` traz os programas, os dados de entrada e as saídas conferidas
(`saida_*.txt`), que são as mesmas mostradas nos slides.

## Compilar (macOS com gfortran do Homebrew)
No macOS o ligador precisa saber onde está o SDK; sem isso aparece
`ld: library 'System' not found`. Rode uma vez por terminal (ou ponha no ~/.zshrc):

    export SDKROOT=$(xcrun --show-sdk-path)

Depois:

    gfortran -Wall -fcheck=all -o ola_rebanho ola_rebanho.f90
    ./ola_rebanho

## Compilar com o Intel ifort (opcional)
O curso usa o gfortran (gratuito e atual). Todos os programas também foram testados com o
ifort 2021.9 instalado neste Mac. Como o ifort é x86_64 e roda via Rosetta num Mac com
processador Apple, ele falha ao ligar o programa porque o `xcrun` do sistema só existe em
arm64. O script `ferramentas/xcrun` resolve isso respondendo as perguntas que o ifort faz
(caminho do SDK e do `ld`). Basta colocá-lo antes no PATH:

    export PATH="$PWD/ferramentas:$PATH"     # rodar dentro de codigo_fortran/
    ifort -warn all -check all,noarg_temp_created -o ola_rebanho ola_rebanho.f90

Avisos de `ld` sobre `-keep_dwarf_unwind` e `libsvml.a` duplicada são inofensivos.
Com `-check all` (sem `noarg_temp_created`) o ifort avisa quando cria arrays temporários,
por exemplo ao imprimir uma linha de matriz `ainv(i,:)`; o resultado não muda.
Diferenças na última casa de números da ordem de 1E-16 entre compiladores são normais.

## Aula 0.1
- `ola_rebanho.f90` — conta os registros de `pesos.txt`.

## Aula 1.4
- `colunas.f90` — resposta do exercício 1.3: `./colunas 3 5` (efeito e característica na linha de comando).
- `tipos.f90` — tipo derivado `animal` e vetor de animais.
- `genericos.f90` — interface genérica `somar` (real 4 e 8) e função elemental `var_mendel`.
- `esparsa.f90` — tipo `matriz_esparsa` (triplas, `move_alloc`, operador `*`); monta A⁻¹ do pedigree de 6 animais.
- `dobrar.f90` — resposta da pausa (dobrar vetor com `move_alloc`).
- `pedigree_mod.f90` + `verifica_pedigree.f90` — tipo `pedigree` que verifica se os pais vêm antes dos filhos:
  `gfortran pedigree_mod.f90 verifica_pedigree.f90 -o verifica_pedigree && ./verifica_pedigree pedigree_fora_ordem.txt`

## Aula 1.5
- `registro.f90` — resposta do exercício 1.4 (vetor do tipo `registro`).
- `medias_antigo.f` (estilo Fortran 77, fictício) e `medias_moderno.f90` — mesma saída (`saida_medias.txt`).
- `associatividade.f90` — a ordem das somas muda o resultado.
- `regressao_lapack.f90` — equações normais pela fórmula 2×2 e pela LAPACK (`-llapack -lblas`; no macOS vem do Accelerate).
- `tempo_matriz.f90` — laços × matmul × dgemm (tempos em `saida_tempo_matriz.txt`, medidos neste Mac; não entra nos testes).
- `bug_init.f90`, `fpe.f90` — erros que `-Wall`, `-finit-real=snan` e `-ffpe-trap` encontram (saídas capturadas).
- `make_exemplo/Makefile` — resposta da pausa. `exercicio_variancia.f` — trecho F77 do exercício.

## Aula 2.1 (compilar com -fopenmp; ifort: -qopenmp)
- `variancia_moderna.f90` — resposta do exercício 1.5.
- `ola_threads.f90` — parallel do e omp_get_thread_num. `amdahl.f90` — tabela da lei de Amdahl.
- `corrida.f90` — `./corrida corrida` mostra a condição de corrida; reduction, atomic e critical (execuções em `saida_corrida_execucoes.txt`).
- `zzt.f90` — G = ZZ′ com OpenMP (static × dynamic) e BLAS dsyrk: `./zzt 200 500` confere; `./zzt 2000 5000 tempos` mede (`saida_zzt_tempos.txt`).

## Aula 3.1 (ligar com -llapack -lblas)
- `medias_paralelo.f90` — resposta do exercício 2.1: médias por rebanho com OpenMP; `./medias_paralelo 10000000 tempos` compara o laço com a leitura do arquivo (`saida_medias_tempos.txt`).
- `monta_fixo.f90` — monta X′X e X′y direto dos registros (`pesos.txt`), posto, solução por restrição e por inversa generalizada, funções estimáveis.

## Aula 3.2 (ligar com -llapack -lblas)
- `monta_modelo.f90` — tabela de efeitos com deslocamentos; argumentos `ano`, `cov`, `cov_c` (centralizada) e `aninhada`.
- `precisao.f90` — covariável em precisão simples e dupla, com e sem centralização.

## Aula 4.1 (quadratica: ligar com -llapack -lblas)
- `quadratica.f90` — resposta do exercício 3.2: regressão quadrática na idade, número de condição com e sem centralização.
- `kronecker.f90` — produto de Kronecker e R = I ⊗ R₀.
- `monta_mc.f90` — equações para 2 características (`completos.txt`, animais 1, 2, 4 e 5); `./monta_mc efeito` ou `./monta_mc caract`.

## Aula 4.2 (ligar com -llapack -lblas)
- `resolve_mc.f90` — resposta do exercício 4.1: análise conjunta = cada característica sozinha (dados completos).
- `ausentes.f90` — registros com características ausentes (`dados_mc.txt`, 0 = não medido), tabela de inversas por padrão, equações vazias; `./ausentes mesmo` ou `./ausentes idade`.

## Aula 5.1 (padroes3: ligar com -llapack -lblas)
- `padroes3.f90` — resposta do exercício 4.2: os 7 padrões de presença com 3 características.
- `encolhimento.f90` — efeito aleatório não correlacionado (+ α na diagonal) e o encolhimento das soluções.
- `tabular.f90` — matriz A pelo método tabular e endogamia: `./tabular pedigree.txt` (ou `pedigree7.txt`).

## Aula 5.2
- `ainv_etapa1.f90` — A⁻¹ pelas regras sem endogamia.
- `ainv_etapa2.f90` — A⁻¹ com endogamia dos pais + verificação A·A⁻¹ = I.
- `pedigree.txt` (6 animais) e `pedigree7.txt` (com o animal 7, filho de 5 e 6).

## Aula 5.3 (ligar com -llapack -lblas)
- `modelo_animal.f90` — modelo animal: registros + α·A⁻¹, soluções, PEV e acurácia: `./modelo_animal 3 pedigree.txt` (ou `1.5`, ou `pedigree7.txt`).
- `contrib_g0.f90` — contribuição de um animal com G0 (2 efeitos correlacionados: direto e materno).

## Aula 6.1
- `triplas.f90` — MME do modelo animal como triplas não ordenadas → ordenar e juntar → IJA; busca de elementos.
- `produto_ija.f90` — módulo `matriz_esparsa` (tipo `matriz_ija`, conversão de triplas, produto com a parte simétrica).
- `lista_ligada.f90` — montagem em listas ligadas por linha (vetor `prox` como ponteiro).
- `esparsidade.f90` — pedigree simulado: não nulos de A⁻¹ por linha: `./esparsidade 1000` (ou `1000000`).

## Aula 6.2
- `busca_binaria.f90` — busca linear × binária em 16 chaves (caminho e número de comparações).
- `hash_exemplo.f90` — tabela de 11 posições, h = (31 i + j) mod 11, colisão e endereçamento aberto.
- `hash_mme.f90` — módulo `hash_matriz` (`somar`, `extrair_ija`): `./hash_mme ainv` (resposta do exercício 6.1) ou `./hash_mme mme`.
- `fator_carga.f90` — tentativas por inserção × fator de carga (m = 1 000 003): `./fator_carga 0.7`.

## Aula 7.1
- `gauss.f90` — eliminação de Gauss passo a passo; multiplicadores = L, pivôs = diagonal de U.
- `cholesky.f90` — módulo `fatoracao` (Cholesky com pivô zero → linha zerada; solução em duas etapas): `./cholesky exemplo`, `mme` ou `posto`.
- `custo_cholesky.f90` — tempo: laço simples × LAPACK `dpotrf` (ligar com -llapack -lblas); não entra no teste automático porque os tempos variam. Tempos medidos: `saida_custo_tempos.txt`.

## Aula 7.2 (condicao: ligar com -llapack -lblas)
- `ldl.f90` — resposta do exercício 7.1: LDL′ das MME, √D = diagonal de Cholesky, log |M|.
- `preenchimento.f90` — matriz flecha: `./preenchimento 5 ruim` ou `./preenchimento 5 boa` (exercício: n = 6).
- `grau_minimo.f90` — grafo das MME, preenchimento na ordem natural, grau mínimo e inversa.
- `inversa_esparsa.f90` — recursão de Takahashi no padrão de L; diagonal = PEV da Aula 5.3.
- `condicao.f90` — número de condição e solução em precisão simples × dupla (o caso idade² em simples difere entre compiladores: é o ponto da aula).

## Aula 8.1
- `iterativos.f90` — Jacobi, Gauss-Seidel e SOR sobre as MME guardadas em IJA (linha completa, diagonal à parte): `./iterativos jacobi`, `./iterativos gs`, `./iterativos sor 1.2`; com `historico` imprime o critério de cada rodada (exercício: varrer ω de 1,0 a 1,9).

## Aula 8.2 (raio_espectral: ligar com -llapack -lblas)
- `iterativos.f90` — cópia da Aula 8.1 para a resposta do exercício: `./iterativos sor 1.4` (12 rodadas, o mínimo) e `./iterativos sor 1.9` (92).
- `raio_espectral.f90` — matrizes de iteração de Jacobi e SOR, autovalores (LAPACK `dgeev`), rodadas por dígito, ω ótimo pela teoria e estimado pela taxa de Gauss-Seidel.
- `pcg.f90` — gradiente conjugado pré-condicionado sobre IJA; a matriz só entra no produto M p: `./pcg` ou `./pcg sem` (sem pré-condicionador).

## Aula 8.3
- `gs_pcg.f90` — resposta do exercício 8.2: rebanho simulado (pedigree da Aula 6.1, h² = 0,25), MME por triplas → IJA, Gauss-Seidel × PCG: `./gs_pcg 10000` (acrescente `tempo`). Tempos medidos até 1 milhão de animais: `saida_tempos.txt` (fora do teste automático).
- `iteracao_dados.f90` — PCG sem matriz: M p acumulado lendo `pesos.txt` e `pedigree.txt` a cada rodada; `./iteracao_dados coluna` confere as colunas de M.

## Aula 9.1 (em_reml e logvero: ligar com -llapack -lblas)
- `binario.f90` — resposta do exercício 8.3: os mesmos registros em texto e binário (stream), 10 leituras de cada: `./binario 100000` (acrescente `tempo`). Tempos medidos: `saida_tempos_binario.txt`.
- `em_reml.f90` — EM-REML no exemplo da Aula 5.3 a partir de 100/300; trajetória e log-verossimilhança REML: `./em_reml` ou `./em_reml 1000`.
- `logvero.f90` — rebanho simulado: log-verossimilhança REML perfilada contra h²: `./logvero 2000 0.3`.

## Aula 9.2 (ligar com -llapack -lblas)
- `reml_sim.f90` — EM-REML × AI-REML no rebanho simulado da Aula 9.1 (resposta do exercício 9.1): `./reml_sim 2000 0.3 em` ou `ai`; o AI imprime os erros-padrão (inversa da matriz AI; h² pelo método delta). A rodada `2000 0.3 em` leva ≈ 3 min e fica fora do teste automático: `saida_em_2000.txt`.

## Aula 9.3
- `em_acelerado.f90` (ligar com -llapack -lblas) — resposta do exercício 9.2: EM-REML com extrapolação de Aitken a cada 3 rodadas: `./em_acelerado 2000 0.3 aitken` (21 rodadas contra 314 do EM; 300 animais: 16 contra 297). Aceita também `em` e `ai`.
- `metodo_r.f90` — Método R no mesmo rebanho: PCG com o produto calculado dos registros e do pedigree, regressão completo/parcial (50% dos registros sorteados), bisseção em h² até r = 1 em cada amostra: `./metodo_r 2000 0.3 [amostras]`.

## Aula 10.1
- `metodo_r.f90` — resposta do exercício 9.3: a fração retirada vira o 4.º argumento: `./metodo_r 2000 0.3 50 0.75`.
- `gibbs_exemplo.f90` — Gibbs com variâncias fixas nas MME da Aula 5.3 (lê `pesos.txt` e `pedigree.txt`): primeira equação passo a passo; média posterior × BLUP e desvio posterior × √PEV: `./gibbs_exemplo [rodadas]`.
- `gibbs_sim.f90` — Gibbs completo (efeitos + σ²ₐ e σ²ₑ por qui-quadrado inversa) no rebanho simulado, matriz em CSR com parte dos registros e parte de A⁻¹: `./gibbs_sim 2000 0.3 [rodadas]`.

## Aula 10.2
- `gibbs_diag.f90` — resposta do exercício 10.1 e diagnósticos: três cadeias de Gibbs (partidas 100/300, 10/1000, 600/50; sementes 1001, 2002, 3003) no rebanho simulado; aquecimento, autocorrelação, tamanho efetivo, erro de Monte Carlo, espaçamento, R de Gelman e Rubin, média/mediana/moda/IC 95%: `./gibbs_diag 2000 0.3 [rodadas]` (≈ 15 s).

## Aula 11.1 (canonica: ligar com -llapack -lblas)
- `gibbs_ess.f90` — resposta do exercício 10.2: tamanho efetivo de σ²ₐ, σ²ₑ e h² na cadeia 1 da Aula 10.2: `./gibbs_ess 2000 0.3`.
- `canonica.f90` — Q por autovalores (LAPACK dsyev), verificação de Q R₀ Q′ = I e Q G₀ Q′ = D; rebanho simulado com duas características; análise bicaracterística direta (representação implícita de G₀⁻¹ ⊗ A⁻¹) × duas canônicas, e volta com Q⁻¹: `./canonica [N] [cov12] [tempo]`. Tempos: `saida_tempos_canonica.txt`.

## Aula 12.1 (estabilidade_q: ligar com -llapack -lblas)
- `estabilidade_q.f90` — resposta do exercício 11.1: perturba σ²ₐ₁ em +1 e mede a rotação dos autovetores (W) e a mudança de Q, para r_g = 0,28 e 0,90: `./estabilidade_q`.
- `ssgblup.f90` — exemplo da Aula 5.3 com 4 animais genotipados (`genotipos.txt`, 6 SNPs): frequências, Z, G, A22, ajuste de G à escala de A22 e mistura com 5% de A22, H⁻¹ = A⁻¹ + [Gw⁻¹ − A22⁻¹], BLUP × ssGBLUP: `./ssgblup`.

## Aula 12.2 (ligar com -llapack -lblas)
- `g_e_a.f90` — resposta do exercício 12.1: rebanho simulado com genoma (5 cromossomos de 1 Morgan, meiose com recombinação de Haldane; pedigree e genoma em sequências aleatórias separadas), G × A: correlações, regressão e desvio de G por classe de A: `./g_e_a 500 5000` (troque o número de SNPs: 500, 50000).
- `apy.f90` — autovalores de G (quantos explicam 90–99%), inversa exata de Gw = 0,95 G + 0,05 A × inversa APY com núcleo ao acaso; correlação e regressão com a solução exata e com o valor verdadeiro: `./apy 2000 5000 0.3 [núcleo] [tempo]`. A rodada com 4000 animais (≈ 12 s) fica fora do teste automático: `saida_apy_4000.txt`.
- Resposta do exercício 12.2: `./apy 2000 5000 0.3 100` (200, 400): `saida_apy_100.txt`, `saida_apy_200.txt`, `saida_apy_400.txt`.

## Aula 13.1
- `renumerar.f90` — renumerador: códigos alfanuméricos → 1..n por tabela hash, pais que só aparecem como pais entram como fundadores, controle de qualidade dos registros (repetidos, peso fora do intervalo, sexo inválido, sexo dos pais), gerações por busca em profundidade (detecta animal ancestral de si mesmo), números por geração; escreve `pedigree_num.txt`, `pesos_num.txt`, `tabela_animais.txt`, `tabela_rebanhos.txt`: `./renumerar pedigree_bruto.txt pesos_brutos.txt` (com erros: `pedigree_erros.txt pesos_erros.txt`). Os arquivos numerados rodam no `modelo_animal` da Aula 5.3 (copie `pesos_num.txt` como `pesos.txt`).
- `juntar.f90` — merge sort com contagem de comparações e junção de dois arquivos ordenados numa passada: `./juntar pesos_brutos.txt pedigree_bruto.txt`; custo com N códigos sorteados: `./juntar 100000`.
- `comandos_unix.sh` — wc, sort, awk, cut, uniq, join e grep nos arquivos da Fazenda-Escola: `./comandos_unix.sh > saida_unix.txt`.
