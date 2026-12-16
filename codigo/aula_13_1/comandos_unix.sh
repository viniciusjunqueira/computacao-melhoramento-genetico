#!/bin/bash
# Aula 13.1 - ferramentas Unix nos arquivos da Fazenda-Escola (rodar dentro de aula_13_1/)
# uso: ./comandos_unix.sh > saida_unix.txt
export LC_ALL=C
mostra() { echo "\$ $1"; bash -c "$1"; echo; }
mostra "wc -l pesos.txt"
mostra "sort -k2,2n -k4,4nr pesos.txt"
mostra "awk '{s[\$2]+=\$4; n[\$2]++} END{for(h in s) print h, s[h]/n[h]}' pesos.txt | sort -n"
mostra "cut -d' ' -f1,4 pesos.txt"
mostra "awk '{print \$3}' pesos.txt | sort | uniq -c"
mostra "join <(sort -k1,1 pesos.txt) <(sort -k1,1 pedigree.txt)"
mostra "awk '\$2 > 0 {print \$2}' pedigree.txt | sort | uniq -c"
mostra "grep ' 2 ' pesos.txt | wc -l"
mostra "printf '9\n10\n2\n' | sort"
mostra "printf '9\n10\n2\n' | sort -n"
