# Mapeo eficiente de lecturas de ADN mediante BWT/FM-index

Proyecto académico de Bioinformática — implementación de un mapeador exacto de short reads
basado en BWT/FM-index con benchmark reproducible sobre referencias NCBI RefSeq.

---

## Descripción del proyecto

Este mapeador implementa el pipeline clásico de alineamiento de short reads:

```
Genoma FASTA → Suffix Array → BWT → FM-index → Búsqueda exacta → CSV de mapeos
```

El objetivo es doble:

1. **Mapeador funcional**: dado un genoma de referencia y un conjunto de lecturas
   cortas (Illumina, 75–300 bp), encontrar todas las ocurrencias exactas de cada
   lectura en el genoma (hebra directa y complementaria reversa).

2. **Benchmark reproducible**: comparar el mapeador basado en FM-index con una
   búsqueda ingenua (fuerza bruta O(n·m)), midiendo tiempo, memoria y escalabilidad
   sobre datos sintéticos con posiciones conocidas.

---

## Estructura del repositorio

```
entrega_publica_fmindex/
├── src/                          ← Módulos Python del proyecto
│   ├── suffix_array.py           ← Construcción del Suffix Array  O(n² log n)
│   ├── bwt.py                    ← Burrows-Wheeler Transform       O(n)
│   ├── fm_index.py               ← FM-index y backward search      O(m)
│   ├── mapper.py                 ← Mapeador exacto (fwd + RC)
│   ├── naive.py                  ← Búsqueda naive O(n·m) de referencia
│   ├── simulator.py              ← Generador de reads sintéticas con ground truth
│   ├── benchmark.py              ← Medición de tiempo y memoria
│   ├── metrics.py                ← Precisión, recall, F1, multi-hit
│   ├── io_utils.py               ← Parsers FASTA/FASTQ
│   └── utils.py                  ← Helpers compartidos
│
├── scripts/                      ← Scripts ejecutables de alto nivel
│   ├── simulate_reads.py         ← Generar reads sintéticas
│   ├── build_index.py            ← Indexar un genoma
│   ├── map_reads.py              ← Mapear lecturas contra el índice
│   ├── run_benchmark.py          ← Benchmark completo FM-index vs naive
│   ├── run_multi_reference_benchmark.py ← Benchmark sobre múltiples referencias
│   ├── plot_results.py           ← Generar gráficas desde los CSV
│   ├── prepare_dataset.py        ← Descargar referencias de NCBI
│   ├── prepare_real_reads.py     ← Descargar reads reales de SRA/ENA (opcional)
│   └── real_reads_smoke_test.py  ← Validación cualitativa con reads reales
│
├── tests/                        ← Tests unitarios e integración (pytest)
│
├── data/
│   ├── references_manifest.json  ← Manifest de referencias para multi-referencia
│   └── DATASET.md                ← Documentación del dataset
│
├── configs/
│   ├── demo_config.json          ← Configuración del benchmark demo (~37 experimentos)
│   └── full_benchmark_config.json ← Configuración completa (>30 min)
│
├── results/
│   ├── logs/                     ← CSVs y summaries del benchmark
│   └── plots/                    ← Gráficas PNG generadas
│
├── run_all.sh                    ← Reproducción completa en un comando
├── requirements.txt
└── .gitignore
```

---

## Instalación

```bash
git clone <repo-url> fmindex-mapper
cd fmindex-mapper

python3 -m venv venv
source venv/bin/activate
pip install -r requirements.txt
```

---

## Reproducción completa en un comando

```bash
bash run_all.sh
```

El script realiza automáticamente:

| Paso | Acción |
|---|---|
| 0 | Detecta Python (venv o sistema) e instala dependencias si faltan |
| 1 | Crea la estructura de directorios |
| 2 | Descarga la referencia NC_000913.3 si no existe (`--max-length 50000`) |
| 3 | Genera 100 reads sintéticas × 100 bp con `seed=42`, `error_rate=0.0` |
| 4 | Construye el FM-index (primeros 5.000 bp) |
| 5 | Mapea las reads y evalúa contra el ground truth |
| 6 | Ejecuta el benchmark completo (37 experimentos) |
| 7 | Genera las gráficas PNG en `results/plots/` |
| 8 | Ejecuta todos los tests (`pytest`) |

**Tiempo estimado: < 60 s** (configuración demo, referencia de 5 Kbp).

---

## Pipeline paso a paso

### 1. Preparar el dataset

```bash
python scripts/prepare_dataset.py \
    --output data/reference/ecoli_k12_mg1655_NC_000913_3.fasta \
    --max-length 50000
```

### 2. Generar reads sintéticas

```bash
python scripts/simulate_reads.py \
    --reference data/reference/ecoli_k12_mg1655_NC_000913_3.fasta \
    --max-length 5000 \
    --num-reads 200 \
    --read-length 100 \
    --error-rate 0.0 \
    --seed 42 \
    --output-fastq data/synthetic/reads.fastq \
    --output-truth data/synthetic/ground_truth.csv
```

`--max-length` trunca la referencia a N bp (recomendado con el SA académico O(n² log n)).

### 3. Construir el FM-index

```bash
python scripts/build_index.py \
    --reference data/reference/ecoli_k12_mg1655_NC_000913_3.fasta \
    --max-length 5000 \
    --output results/index/fm_index.pkl \
    --log results/logs/build_index_log.json
```

### 4. Mapear lecturas

```bash
python scripts/map_reads.py \
    --index results/index/fm_index.pkl \
    --reads data/synthetic/reads.fastq \
    --output results/mappings/mapping_results.csv \
    --log results/logs/map_reads_log.json
```

### 5. Evaluar contra ground truth (opcional)

```bash
python scripts/map_reads.py \
    --index results/index/fm_index.pkl \
    --reads data/synthetic/reads.fastq \
    --output results/mappings/mapping_results.csv \
    --ground-truth data/synthetic/ground_truth.csv \
    --evaluation results/logs/evaluation.json \
    --log results/logs/map_reads_log.json
```

---

## Benchmark FM-index vs naive

```bash
# Benchmark demo (37 experimentos, ~11 s):
python scripts/run_benchmark.py \
    --reference data/reference/ecoli_k12_mg1655_NC_000913_3.fasta \
    --config configs/demo_config.json \
    --output results/logs/benchmark_results.csv \
    --summary results/logs/benchmark_summary.md
```

Genera:
- `results/logs/benchmark_results.csv` — una fila por experimento con 23 columnas
- `results/logs/benchmark_summary.md` — resumen con speed-up, tablas de recall/build-time

Para el benchmark completo (puede tardar >30 min):

```bash
python scripts/run_benchmark.py \
    --reference data/reference/ecoli_k12_mg1655_NC_000913_3.fasta \
    --config configs/full_benchmark_config.json \
    --output results/logs/full_benchmark_results.csv \
    --summary results/logs/full_benchmark_summary.md
```

### Configuración del benchmark demo

| Parámetro | Valores |
|---|---|
| `reference_lengths` | 1.000 / 2.500 / 5.000 bp |
| `num_reads` | 20 / 50 / 100 |
| `read_lengths` | 50 / 100 bp |
| `error_rates` | 0.0 / 0.02 |
| `seed` | 42 (fijo) |
| Experimentos | 36 grid + 1 repetitivo = **37** |

---

## Benchmark multi-referencia

```bash
# Descargar referencias complementarias (una sola vez):
python scripts/prepare_dataset.py --accession NC_001422.1 \
    --output data/reference/phix174_NC_001422_1.fasta

python scripts/prepare_dataset.py --accession NC_001416.1 \
    --output data/reference/lambda_NC_001416_1.fasta --max-length 5000

# Ejecutar benchmark multi-referencia (~12 s):
python scripts/run_multi_reference_benchmark.py \
    --manifest data/references_manifest.json \
    --output results/logs/multi_reference_benchmark.csv \
    --summary results/logs/multi_reference_summary.md
```

| Referencia | Accession | Longitud usada |
|---|---|---:|
| *E. coli* K-12 MG1655 | NC_000913.3 | 5.000 bp (prefijo) |
| Fago PhiX174 | NC_001422.1 | 5.386 bp (completo) |
| Fago lambda | NC_001416.1 | 5.000 bp (prefijo de 48.502 bp) |

---

## Tests

```bash
pytest tests/ -v
```

**237 tests — 100% pasan.**

Los tests cubren: SA, BWT, FM-index, backward search, mapper, naive, simulador,
métricas, I/O, scripts CLI, benchmark multi-referencia, reads reales (opcional).

---

## Dataset

### Referencia principal

| Campo | Valor |
|---|---|
| Organismo | *Escherichia coli* K-12 MG1655 |
| Accession | NC_000913.3 |
| Fuente | NCBI RefSeq (dominio público) |
| Longitud | 4.641.652 bp (prefijos 1K–5K bp en el benchmark) |
| GC% | 50,8% |
| Bases ambiguas | 0 (100% ACGT) |

Los datos de referencia no se incluyen en el repositorio (están en `.gitignore`).
Se descargan automáticamente con `bash run_all.sh` o con `prepare_dataset.py`.
Ver `data/DATASET.md` para documentación completa.

### Reads sintéticas

Generadas con `scripts/simulate_reads.py` a partir de prefijos controlados del
genoma. El simulador produce FASTQ con calidades sintéticas y un CSV de ground truth
con la posición y hebra exactas de cada lectura. La semilla `--seed 42` garantiza
reproducibilidad total.

### Reads reales (opcional)

SRR826444 (*E. coli* Illumina, NCBI SRA) puede usarse para validación cualitativa
mediante `scripts/prepare_real_reads.py` y `scripts/real_reads_smoke_test.py`.
Las reads reales **no tienen ground truth** — solo se reporta la tasa de mapeo,
sin precisión/recall/F1.

---

## Resultados principales

Los resultados están pre-generados en `results/` y se versionan con el repositorio.

| Artefacto | Descripción |
|---|---|
| `results/logs/benchmark_results.csv` | 37 experimentos × 23 columnas |
| `results/logs/benchmark_summary.md` | Resumen automático con tablas |
| `results/logs/multi_reference_benchmark.csv` | 12 experimentos multi-referencia |
| `results/logs/multi_reference_summary.md` | Resumen multi-referencia |
| `results/plots/` | 19 gráficas PNG |

**Resumen cuantitativo** (E. coli K-12 MG1655, prefijos 1K–5K bp, seed=42):

| Métrica | Valor |
|---|---|
| Experimentos principales | 37 |
| Experimentos multi-referencia | 12 |
| **Total de experimentos** | **49** |
| Speed-up FM-index vs naive (medio) | **~89×** |
| Speed-up FM-index vs naive (máximo) | **~232×** |
| Recall con `error_rate=0.0` | **1,0000** — perfecto |
| Recall con `error_rate=0.02` | **~0,36** — caída esperada (búsqueda exacta) |
| Multi-hit rate en genoma repetitivo | **1,0000** |
| Correctitud FM vs naive | Verificada en todos los experimentos |
| Tests | **237 / 237** |

La caída de recall con `error_rate > 0` es una **limitación esperada y documentada**
del mapper exacto — no es un bug. Ver sección de limitaciones.

### Gráficas generadas (`results/plots/`)

Ver `results/plots/README.md` para la descripción de cada una de las 19 gráficas.

---

## Complejidad algorítmica

| Operación | Complejidad | Nota |
|---|---|---|
| Construcción Suffix Array | O(n² log n) | Implementación académica, límite ~50 Kbp |
| Construcción BWT desde SA | O(n) | Una pasada lineal |
| Tabla OCC | O(n · \|Σ\|) | \|Σ\|=5 con alfabeto DNA+$ |
| Array C | O(n) | Suma acumulativa por orden lex. |
| Búsqueda naive (baseline) | O(q · n · m) | Sliding window, sin índice |
| Backward search (FM-index) | **O(m)** | Independiente de n |

donde n = longitud de la referencia, m = longitud de la lectura, q = número de lecturas.

---

## Limitaciones

1. **Búsqueda exacta**: lecturas con sustituciones no se mapean. El recall cae con
   `error_rate > 0`. Solución futura: backward search con k mismatches acotados.
2. **SA O(n² log n)**: límite práctico ~50 Kbp en Python. Solución industrial: SA-IS.
3. **Sin indels ni gaps**: solo sustituciones documentadas.
4. **OCC densa**: O(n · \|Σ\|) memoria. Solución: OCC muestreada O(n/k · \|Σ\|).
5. **Reads reales**: SRR826444 solo como smoke test cualitativo (sin P/R/F1).

---

## Autor

Iván Arias García, 2026.
Proyecto académico de Bioinformática — implementación de mapeador exacto de
short reads mediante BWT/FM-index con benchmark reproducible sobre dataset NCBI RefSeq.
