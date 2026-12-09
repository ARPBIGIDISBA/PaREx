#!/usr/bin/env bash
# Actualización de las herramientas de terceros de la imagen Docker. Proceso completo: docs/UPDATING.md
#
#   docker/update.sh check                       versiones fijadas vs lo último publicado
#   docker/update.sh set CLAVE=VALOR [...]       cambia un ARG del Dockerfile (p. ej. SPADES_VERSION=4.2.0)
#   docker/update.sh validate [PROYECTO_REF] [-j N]
#        construye parex:candidate, pasa pytest y, si se da PROYECTO_REF (carpeta en Projects con
#        SAMPLES_LIST y denovo_assemblies_SPAdes), lo reanaliza como PROYECTO_REF_candidate y compara.
set -euo pipefail

HERE="$(cd "$(dirname "$0")" && pwd)"
REPO="$(dirname "$HERE")"
DOCKERFILE="$HERE/Dockerfile"
IMAGE="parex:candidate"

# clave ARG | repo git | regex de tags "de release" (vacío = solo HEAD)
COMPONENTS=(
  "SPADES_VERSION|https://github.com/ablab/spades.git|^v[0-9]+\.[0-9]+\.[0-9]+$"
  "RESFINDER_REF|https://bitbucket.org/genomicepidemiology/resfinder.git|^[0-9]+\.[0-9]+\.[0-9]+$"
  "KMA_REF|https://bitbucket.org/genomicepidemiology/kma.git|^[0-9]+\.[0-9]+\.[0-9]+$"
  "RESFINDER_DB_REF|https://bitbucket.org/genomicepidemiology/resfinder_db.git|"
  "POINTFINDER_DB_REF|https://bitbucket.org/genomicepidemiology/pointfinder_db.git|"
  "SNIPPY_REF|https://github.com/tseemann/snippy.git|^v[0-9]+\.[0-9]+\.[0-9]+$"
  "MLST_REF|https://github.com/tseemann/mlst.git|^v[0-9]+\.[0-9]+\.[0-9]+$"
  "ANY2FASTA_REF|https://github.com/tseemann/any2fasta.git|^v[0-9]+\.[0-9]+(\.[0-9]+)?$"
)

die() { echo "update.sh: $*" >&2; exit 1; }
current() { sed -nE "s/^ARG $1=(.*)$/\1/p" "$DOCKERFILE"; }

cmd_check() {
  printf "%-20s %-12s %-14s %-9s %s\n" ARG FIJADO "ÚLTIMO TAG" HEAD ESTADO
  printf "%-20s %-12s %-14s %-9s %s\n" UBUNTU_VERSION "$(current UBUNTU_VERSION)" "-" "-" "LTS: revisar a mano"
  printf "%-20s %-12s %-14s %-9s %s\n" TRIMMOMATIC_VERSION "$(current TRIMMOMATIC_VERSION)" "-" "-" "sin repo git (0.39 es la última)"
  for c in "${COMPONENTS[@]}"; do
    IFS='|' read -r key url rx <<<"$c"
    cur="$(current "$key")"
    head="$(timeout 30 git ls-remote "$url" HEAD 2>/dev/null | head -1 | cut -c1-7)" || true
    tag="-"
    if [ -n "$rx" ]; then
      tag="$(timeout 30 git ls-remote --tags --refs "$url" 2>/dev/null | sed 's|.*refs/tags/||' \
             | grep -E "$rx" | sort -V | tail -1)" || true
    fi
    [ -z "$head" ] && { printf "%-20s %-12s %s\n" "$key" "$cur" "sin acceso a $url"; continue; }
    if [ "$key" = SPADES_VERSION ]; then cmp_tag="v$cur"; else cmp_tag="$cur"; fi
    if [ "$cmp_tag" = "$tag" ] || [[ "$head" == "$cur"* ]] || [[ "$cur" == "$head"* ]]; then st="al día"
    else st="HAY NOVEDADES"; fi
    printf "%-20s %-12s %-14s %-9s %s\n" "$key" "$cur" "${tag:--}" "$head" "$st"
  done
  echo
  echo "Paquetes apt (BLAST, samtools...) dependen de UBUNTU_VERSION; pip, de requirements.txt y del Dockerfile."
}

cmd_set() {
  [ $# -gt 0 ] || die "uso: set CLAVE=VALOR [...]"
  for kv in "$@"; do
    key="${kv%%=*}"; val="${kv#*=}"
    [ -n "$(current "$key")" ] || die "no existe 'ARG $key=' en el Dockerfile"
    sed -i -E "s|^ARG $key=.*$|ARG $key=$val|" "$DOCKERFILE"
    echo "$key: -> $val"
  done
  echo "Siguiente: docker/update.sh validate <PROYECTO_REF>"
}

env_path() {  # lee PROJECTS_DIR/DATABASES_DIR de docker/.env (mismos defaults que docker-compose.yml)
  local key="$1" def="$2" v
  v="$(sed -nE "s/^$key=(.*)$/\1/p" "$HERE/.env" 2>/dev/null | tail -1)"
  v="${!key:-${v:-$def}}"
  (cd "$HERE" && cd "$v" && pwd)
}

cmd_validate() {
  local ref="" jobs=4
  while [ $# -gt 0 ]; do
    case "$1" in -j) jobs="$2"; shift 2;; *) ref="$1"; shift;; esac
  done
  local uid gid; uid="$(id -u)"; gid="$(id -g)"

  echo "== 1/4 build $IMAGE"
  docker build -f "$DOCKERFILE" -t "$IMAGE" "$REPO"
  echo "== versiones candidata vs actual (parex:$(current UBUNTU_VERSION))"
  diff <(docker run --rm "parex:$(current UBUNTU_VERSION)" cat /opt/programs/VERSIONS 2>/dev/null || true) \
       <(docker run --rm "$IMAGE" cat /opt/programs/VERSIONS) || true

  echo "== 2/4 pytest"
  docker run --rm "$IMAGE" python3 -m pytest -q

  [ -n "$ref" ] || { echo "Sin PROYECTO_REF: no se valida con datos reales."; return; }
  local projects dbs cand="${ref}_candidate"
  projects="$(env_path PROJECTS_DIR ../../Projects)"
  dbs="$(env_path DATABASES_DIR ../../parex-databases)"
  local src="$projects/$ref" dst="$projects/$cand"
  [ -d "$src/ANALYSIS_$ref/denovo_assemblies_SPAdes" ] || die "$src no tiene ANALYSIS_$ref/denovo_assemblies_SPAdes"
  [ -e "$dst" ] && die "$dst ya existe: bórralo o renómbralo antes de validar"

  echo "== 3/4 reanálisis $ref -> $cand (ensamblados de la referencia)"
  mkdir -p "$dst/ANALYSIS_$cand" "$dst/FASTQ_$cand" "$dst/Logs"
  cp "$src/SAMPLES_LIST_$ref" "$dst/SAMPLES_LIST_$cand"
  cp -r "$src/ANALYSIS_$ref/denovo_assemblies_SPAdes" "$dst/ANALYSIS_$cand/"
  find "$dst" -name '*:Zone.Identifier' -delete
  run() { docker run --rm -u "$uid:$gid" -v "$projects:/data/Projects" -v "$dbs:/data/PaREX-databases:ro" "$IMAGE" "$@"; }
  run python3 parex.py "$cand" resfinder,oprD,PDC,mlst,gene_absence,piuAD,generate_excel -j "$jobs"

  echo "== 4/4 comparación (informe en $dst/update_report.txt)"
  { echo "# $(date -Iseconds) $IMAGE vs referencia $ref"; docker run --rm "$IMAGE" cat /opt/programs/VERSIONS
    run python3 docker/compare_results.py "/data/Projects/$ref" "/data/Projects/$cand"; } \
    | tee "$dst/update_report.txt" && echo "Sin diferencias." || echo "HAY DIFERENCIAS: revisar antes de aceptar."
}

case "${1:-}" in
  check) shift; cmd_check "$@";;
  set) shift; cmd_set "$@";;
  validate) shift; cmd_validate "$@";;
  *) sed -n '2,9p' "$0" | sed 's/^# \{0,1\}//'; exit 1;;
esac
