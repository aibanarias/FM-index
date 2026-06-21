#!/usr/bin/env bash
# ═══════════════════════════════════════════════════════════════════════════
# run_all.sh — Reproducción completa del proyecto
# Mapeo eficiente de lecturas de ADN mediante BWT/FM-index
#
# Uso: bash run_all.sh
# Debe ejecutarse desde la raíz del repositorio.
#
# Este script usa la configuración DEMO (rápida, ~40 s total):
#   - Referencia oficial: E. coli K-12 MG1655, NC_000913.3, 50,000 bp
#   - Benchmark: configs/demo_config.json (37 experimentos)
# Para el benchmark completo ver: configs/full_benchmark_config.json
# ═══════════════════════════════════════════════════════════════════════════

set -e   # Salir si cualquier comando falla
set -o pipefail

# ─────────────────────────────────────────────────────────────────────────
# Helpers de output
# ─────────────────────────────────────────────────────────────────────────
BOLD='\033[1m'
GREEN='\033[0;32m'
YELLOW='\033[1;33m'
RED='\033[0;31m'
CYAN='\033[0;36m'
NC='\033[0m'

section() {
    echo -e "\n${BOLD}${CYAN}═══════════════════════════════════════════════${NC}"
    echo -e "${BOLD}${CYAN}  $1${NC}"
    echo -e "${BOLD}${CYAN}═══════════════════════════════════════════════${NC}"
}
ok()   { echo -e "  ${GREEN}[OK]${NC}  $1"; }
warn() { echo -e "  ${YELLOW}[!]${NC}  $1"; }
info() { echo -e "     $1"; }
fail() { echo -e "  ${RED}[X]${NC}  $1" >&2; }

REPO_ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
cd "$REPO_ROOT"

T_START=$(date +%s)

echo ""
echo -e "${BOLD}  Mapeo eficiente de lecturas de ADN mediante BWT/FM-index${NC}"
echo -e "${BOLD}  Reproducción completa — configuración demo${NC}"
echo ""

# ─────────────────────────────────────────────────────────────────────────
# PASO 0 — Detectar Python
# ─────────────────────────────────────────────────────────────────────────
section "0. Entorno Python"

# Preferir python3 del venv si existe
if [ -f "venv/bin/python3" ]; then
    PYTHON="venv/bin/python3"
    PIP="venv/bin/pip"
    ok "Entorno virtual detectado: venv/"
    # Activar para que pytest y otros comandos del PATH funcionen
    # shellcheck source=/dev/null
    source venv/bin/activate 2>/dev/null || true
else
    PYTHON="python3"
    PIP="pip3"
    warn "No se encontró venv/ — usando python3 del sistema."
    info "Para usar entorno virtual:"
    info "  python3 -m venv venv && source venv/bin/activate && pip install -r requirements.txt"
fi

# Verificar versión de Python
PYVER=$($PYTHON -c "import sys; print(f'{sys.version_info.major}.{sys.version_info.minor}')" 2>/dev/null || echo "0.0")
if python3 -c "import sys; sys.exit(0 if sys.version_info >= (3,10) else 1)" 2>/dev/null; then
    ok "Python $PYVER — OK"
else
    fail "Se requiere Python 3.10+, encontrado: $PYVER"
    exit 1
fi

# Verificar dependencias críticas
MISSING_DEPS=0
for DEP in numpy matplotlib pytest; do
    if ! $PYTHON -c "import $DEP" 2>/dev/null; then
        warn "Dependencia faltante: $DEP"
        MISSING_DEPS=1
    fi
done

if [ "$MISSING_DEPS" -eq 1 ]; then
    info "Instalando dependencias desde requirements.txt ..."
    $PIP install -r requirements.txt --quiet || {
        fail "No se pudieron instalar dependencias."
        info "Ejecutar manualmente: pip install -r requirements.txt"
        exit 1
    }
fi
ok "Dependencias OK (numpy, matplotlib, pytest)"

# ─────────────────────────────────────────────────────────────────────────
# PASO 1 — Crear estructura de directorios
# ─────────────────────────────────────────────────────────────────────────
section "1. Estructura de directorios"

mkdir -p data/reference
mkdir -p data/synthetic
mkdir -p results/index
mkdir -p results/mappings
mkdir -p results/logs
mkdir -p results/plots

ok "Directorios creados/verificados:"
info "  data/reference/   data/synthetic/"
info "  results/index/    results/mappings/"
info "  results/logs/     results/plots/"

# ─────────────────────────────────────────────────────────────────────────
# PASO 2 — Preparar dataset oficial
# ─────────────────────────────────────────────────────────────────────────
section "2. Dataset — E. coli K-12 MG1655 (NC_000913.3)"

REFERENCE="data/reference/ecoli_k12_mg1655_NC_000913_3.fasta"

if [ -f "$REFERENCE" ]; then
    REF_LEN=$($PYTHON -c "
f=open('$REFERENCE')
seq=''.join(l.strip() for l in f if not l.startswith('>'))
print(len(seq))
" 2>/dev/null || echo "?")
    ok "Referencia ya existe: $REFERENCE  ($REF_LEN bp)"
else
    info "Descargando NC_000913.3 desde NCBI RefSeq (truncado a 50,000 bp)..."
    $PYTHON scripts/prepare_dataset.py \
        --output "$REFERENCE" \
        --max-length 50000 \
        --email anonymous@example.com \
        --timeout 120 || {
        fail "La descarga falló. Descarga manual:"
        info "  curl -o $REFERENCE \\"
        info "    'https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&id=NC_000913.3&rettype=fasta&retmode=text'"
        info "Luego ejecuta de nuevo: bash run_all.sh"
        exit 1
    }
    ok "Referencia descargada: $REFERENCE"
fi

# ─────────────────────────────────────────────────────────────────────────
# PASO 3 — Generar reads sintéticas demo
# ─────────────────────────────────────────────────────────────────────────
section "3. Reads sintéticas demo (100 reads × 100 bp, error_rate=0.0)"

$PYTHON scripts/simulate_reads.py \
    --reference     "$REFERENCE" \
    --max-length    5000 \
    --num-reads     100 \
    --read-length   100 \
    --error-rate    0.0 \
    --seed          42 \
    --output-fastq  data/synthetic/demo_reads.fastq \
    --output-truth  data/synthetic/demo_truth.csv

ok "Reads generadas:"
info "  FASTQ: data/synthetic/demo_reads.fastq"
info "  Ground truth: data/synthetic/demo_truth.csv"

# ─────────────────────────────────────────────────────────────────────────
# PASO 4 — Construir índice FM demo
# ─────────────────────────────────────────────────────────────────────────
section "4. Índice FM-index demo (primeros 5,000 bp)"

$PYTHON scripts/build_index.py \
    --reference  "$REFERENCE" \
    --max-length 5000 \
    --output     results/index/demo_fm_index.pkl \
    --log        results/logs/demo_build_index_log.json

BUILD_TIME=$($PYTHON -c "
import json
d=json.load(open('results/logs/demo_build_index_log.json'))
print(f\"{d['build_time_seconds']:.4f}s\")
" 2>/dev/null || echo "?")

ok "Índice construido en $BUILD_TIME:"
info "  results/index/demo_fm_index.pkl"
info "  results/logs/demo_build_index_log.json"

# ─────────────────────────────────────────────────────────────────────────
# PASO 5 — Mapear reads demo
# ─────────────────────────────────────────────────────────────────────────
section "5. Mapeo demo con evaluación"

$PYTHON scripts/map_reads.py \
    --index        results/index/demo_fm_index.pkl \
    --reads        data/synthetic/demo_reads.fastq \
    --output       results/mappings/demo_mapping_results.csv \
    --log          results/logs/demo_map_reads_log.json \
    --ground-truth data/synthetic/demo_truth.csv \
    --evaluation   results/logs/demo_evaluation.json

RECALL=$($PYTHON -c "
import json
d=json.load(open('results/logs/demo_evaluation.json'))
print(f\"{d['recall']:.4f}\")
" 2>/dev/null || echo "?")
F1=$($PYTHON -c "
import json
d=json.load(open('results/logs/demo_evaluation.json'))
print(f\"{d['f1']:.4f}\")
" 2>/dev/null || echo "?")

ok "Mapeo completado — recall=$RECALL  F1=$F1"
info "  results/mappings/demo_mapping_results.csv"
info "  results/logs/demo_map_reads_log.json"
info "  results/logs/demo_evaluation.json"

# ─────────────────────────────────────────────────────────────────────────
# PASO 6 — Benchmark reproducible (configuración demo)
# ─────────────────────────────────────────────────────────────────────────
section "6. Benchmark FM-index vs naive (configs/demo_config.json)"

$PYTHON scripts/run_benchmark.py \
    --reference "$REFERENCE" \
    --config    configs/demo_config.json \
    --output    results/logs/benchmark_results.csv \
    --summary   results/logs/benchmark_summary.md

N_ROWS=$($PYTHON -c "
import csv
rows=list(csv.reader(open('results/logs/benchmark_results.csv')))
print(len(rows)-1)
" 2>/dev/null || echo "?")
SPEEDUP_MEAN=$($PYTHON -c "
import csv
rows=list(csv.DictReader(open('results/logs/benchmark_results.csv')))
sp=[float(r['speedup']) for r in rows if float(r['speedup'])>0]
print(f'{sum(sp)/len(sp):.1f}' if sp else '?')
" 2>/dev/null || echo "?")

ok "Benchmark completado ($N_ROWS experimentos, speed-up medio ~${SPEEDUP_MEAN}×):"
info "  results/logs/benchmark_results.csv"
info "  results/logs/benchmark_summary.md"

# ─────────────────────────────────────────────────────────────────────────
# PASO 7 — Generar gráficas
# ─────────────────────────────────────────────────────────────────────────
section "7. Gráficas para presentación"

$PYTHON scripts/plot_results.py \
    --input  results/logs/benchmark_results.csv \
    --output results/plots/

N_PLOTS=$(ls results/plots/*.png 2>/dev/null | wc -l || echo "0")
ok "$N_PLOTS gráficas PNG generadas en results/plots/"
info "  results/plots/README.md — descripción de cada gráfica"

# ─────────────────────────────────────────────────────────────────────────
# PASO 8 — Tests
# ─────────────────────────────────────────────────────────────────────────
section "8. Tests automatizados"

$PYTHON -m pytest tests/ -q --tb=short 2>&1 | tee /tmp/_pytest_out.txt || {
    fail "Algunos tests fallaron. Ver salida anterior."
    exit 1
}

N_PASSED=$(grep -oP '\d+ passed' /tmp/_pytest_out.txt | grep -oP '\d+' | tail -1 || echo "?")
ok "$N_PASSED tests pasaron"

# ─────────────────────────────────────────────────────────────────────────
# RESUMEN FINAL
# ─────────────────────────────────────────────────────────────────────────
T_END=$(date +%s)
DURATION=$((T_END - T_START))

echo ""
echo -e "${BOLD}${GREEN}═══════════════════════════════════════════════${NC}"
echo -e "${BOLD}${GREEN}  REPRODUCCIÓN COMPLETA — OK  (${DURATION}s)${NC}"
echo -e "${BOLD}${GREEN}═══════════════════════════════════════════════${NC}"
echo ""
echo -e "  ${BOLD}Dataset${NC}"
echo    "    $REFERENCE"
echo    "    Genoma: E. coli K-12 MG1655, NC_000913.3 (NCBI RefSeq)"
echo ""
echo -e "  ${BOLD}Pipeline demo${NC}"
echo    "    data/synthetic/demo_reads.fastq        — 100 reads sintéticas"
echo    "    results/index/demo_fm_index.pkl         — índice FM"
echo    "    results/mappings/demo_mapping_results.csv — mapeos"
echo    "    results/logs/demo_evaluation.json       — recall=$RECALL  F1=$F1"
echo ""
echo -e "  ${BOLD}Benchmark${NC}"
echo    "    results/logs/benchmark_results.csv     — $N_ROWS experimentos × 23 col."
echo    "    results/logs/benchmark_summary.md      — resumen con speed-up ~${SPEEDUP_MEAN}×"
echo ""
echo -e "  ${BOLD}Gráficas${NC}"
echo    "    results/plots/  ($N_PLOTS archivos PNG + README.md)"
echo ""
echo -e "  ${BOLD}Tests${NC}"
echo    "    $N_PASSED tests pasan"
echo ""
echo -e "  ${BOLD}Para benchmark completo (>30 min)${NC}"
echo    "    python3 scripts/run_benchmark.py \\"
echo    "      --reference $REFERENCE \\"
echo    "      --config    configs/full_benchmark_config.json \\"
echo    "      --output    results/logs/full_benchmark_results.csv \\"
echo    "      --summary   results/logs/full_benchmark_summary.md"
echo ""
