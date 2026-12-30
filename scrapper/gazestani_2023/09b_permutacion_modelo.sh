#!/usr/bin/env bash
# 09b_permutacion_modelo.sh
# Alba Pintado
# Test de permutación con el MISMO modelo por núcleo (beta ordenada, modelo A
# de 04) sobre el ruido Scallop propio (08a): se barajan las condiciones entre
# donantes N veces y se cuenta cuántos contrastes salen con FDR < 0,1.
# Uso: bash 09b_permutacion_modelo.sh [N=200]   (unos 1-2 min por permutación)
# Después: Rscript 09c_resumen_permutacion.R y 09d_permutacion_por_contraste.R
#
# Referencias: Phipson B, Smyth GK 2010. Permutation p-values should never be
#   zero. Stat Appl Genet Mol Biol 9:39. https://doi.org/10.2202/1544-6115.1585
#   Kubinec R 2023. Ordered beta regression. https://doi.org/10.1017/pan.2022.20
#   Brooks ME et al. 2017. glmmTMB. https://doi.org/10.32614/RJ-2017-066
N=${1:-200}
cd ~/Documentos/proyectos/alzheimer_tn
for s in $(seq 1 "$N"); do
  d=results/05_ruido/Gazestani_NPH/scallop_perm/$s
  [ -f "$d/resumen_A_subpoblaciones.csv" ] && continue   # permite reanudar
  RUIDO_PROPIO=1 PERMUTAR=$s Rscript scrapper/gazestani_2023/04_gazestani_ruido_scallop.R > /dev/null 2>&1
  echo "$(date +%H:%M) permutación $s"
done
