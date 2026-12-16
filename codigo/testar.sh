#!/bin/bash
# Compila e testa os programas de uma aula com gfortran e (se houver) ifort.
# Uso: ./testar.sh aula_1_2        (lê aula_1_2/testes.txt)
# testes.txt: uma linha por teste:  programa.f90 | argumentos | arquivo_de_saida_esperada
# Linhas "gerar" no início (opcional) apenas regeram as saídas com gfortran:  ./testar.sh aula_1_2 gerar
set -u
DIR="$(cd "$(dirname "$0")" && pwd)"; AULA="$DIR/$1"; MODO="${2:-testar}"
export SDKROOT=$(xcrun --show-sdk-path 2>/dev/null)
TMP=$(mktemp -d); falhas=0
cd "$AULA"
while IFS='|' read -r prog args saida; do
  prog=$(echo $prog); args=$(echo $args); saida=$(echo $saida)
  [ -z "$prog" ] && continue; [[ "$prog" == \#* ]] && continue
  exe="${prog%.f90}"
  extra=$(grep -h "^! *LIGAR:" "$prog" | sed 's/^! *LIGAR://')
  gfortran -Wall -fcheck=all -J "$TMP" -o "$TMP/g_$exe" $extra "$prog" 2>"$TMP/gerr" || { echo "ERRO gfortran $prog"; cat "$TMP/gerr"; falhas=1; continue; }
  if [ "$MODO" = gerar ]; then "$TMP/g_$exe" $args > "$saida" 2>&1; echo "gerada $saida"; continue; fi
  if diff -q <("$TMP/g_$exe" $args 2>&1) "$saida" >/dev/null; then echo "gfortran $prog $args: ok"; else echo "gfortran $prog $args: DIFERENTE"; diff <("$TMP/g_$exe" $args 2>&1) "$saida" | head; falhas=1; fi
  if command -v ifort >/dev/null; then
    iextra=$(echo "$extra" | sed 's/-fopenmp/-qopenmp/g')
    PATH="$DIR/ferramentas:$PATH" ifort -warn all -check all,noarg_temp_created -module "$TMP" -o "$TMP/i_$exe" $iextra "$prog" >/dev/null 2>"$TMP/ierr" || { echo "ERRO ifort $prog"; grep -i error "$TMP/ierr" | head; falhas=1; continue; }
    if diff -q <("$TMP/i_$exe" $args 2>&1) "$saida" >/dev/null; then echo "ifort    $prog $args: ok"; else echo "ifort    $prog $args: difere (ver abaixo)"; diff <("$TMP/i_$exe" $args 2>&1) "$saida" | head -6; fi
  fi
done < testes.txt
rm -rf "$TMP"; exit $falhas
