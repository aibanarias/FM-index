# Dataset del proyecto

## Dataset principal: Escherichia coli K-12 MG1655

| Campo | Valor |
|---|---|
| Organismo | *Escherichia coli* str. K-12 substr. MG1655 |
| Accession | NC_000913.3 |
| Fuente | NCBI RefSeq |
| Tipo | Cromosoma completo (circular) |
| Longitud | 4,641,652 bp |
| GC% | 50.8% |
| Bases ambiguas | 0 (100% ACGT) |
| Anotación | Gold standard — completamente anotado |
| Ruta local | `data/reference/ecoli_k12_mg1655_NC_000913_3.fasta` |

### Justificación

*E. coli* K-12 MG1655 (NC_000913.3) se eligió como dataset principal por cinco razones:

1. **Estándar de facto**: es el genoma de referencia usado en los papers originales de
   BWA, Bowtie y HISAT2 para benchmarks de mapeadores de short reads.
2. **Sin bases ambiguas**: todas las posiciones son ACGT (no hay Ns). La búsqueda exacta
   del FM-index no necesita tratar casos especiales por ambigüedad.
3. **Tamaño representativo**: 4.6 Mbp es suficientemente grande para capturar la
   complejidad de un genoma bacteriano real y suficientemente pequeño para
   que los experimentos sean computacionalmente viables.
4. **Ground truth verificable**: se pueden generar reads sintéticos con posición real
   conocida y medir P/R/F1 con certeza absoluta.
5. **Acceso público sin restricciones**: disponible en NCBI RefSeq bajo dominio público.

### Descarga

```bash
# Automático (requiere conexión a internet):
python scripts/prepare_dataset.py

# Manual — desde NCBI:
# 1. Ir a https://www.ncbi.nlm.nih.gov/nuccore/NC_000913.3
# 2. Menú "Send to" → "File" → Format: FASTA → "Create File"
# 3. Guardar como: data/reference/ecoli_k12_mg1655_NC_000913_3.fasta

# Manual — con curl (si está disponible):
curl -o data/reference/ecoli_k12_mg1655_NC_000913_3.fasta \
  "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&id=NC_000913.3&rettype=fasta&retmode=text"
```

### Uso en el proyecto — prefijos controlados

La construcción del Suffix Array es O(n² log n) (implementación académica deliberada,
no optimizada). Para el cromosoma completo (4.6 Mbp) el tiempo de indexación sería
inviable. Los experimentos del proyecto usan **prefijos controlados** del genoma:

| Escenario | Prefijo (bp) | Tiempo de indexación | Descripción |
|---|---|---|---|
| Demo inmediata | 5,000 | < 0.01 s | Validación del pipeline |
| Benchmark pequeño | 10,000 | < 0.1 s | Lecturas cortas típicas |
| Benchmark medio | 50,000 | ~ 1–2 s | Región representativa |
| Benchmark grande | 100,000 | ~ 5–10 s | Análisis de escalabilidad |
| Benchmark máximo | 500,000 | ~ 100–200 s | Límite práctico O(n² log n) |

En todos los casos se usa la opción `--max-length N` de `build_index.py` y
`simulate_reads.py`. El ground truth se genera siempre a partir del mismo prefijo.

---

## Dataset de reads: sintético derivado

Las lecturas se generan con `scripts/simulate_reads.py` aplicado sobre el genoma
descargado. El simulador extrae ventanas aleatorias del genoma y produce:

- **FASTQ**: lecturas con calidades sintéticas (`I` = Phred 40)
- **CSV ground truth**: posición real, hebra y longitud de cada lectura

La semilla aleatoria `--seed 42` garantiza reproducibilidad total.

### Parámetros de los experimentos

| Parámetro | Rango de valores | Valor por defecto |
|---|---|---|
| Longitud de lectura | 50, 75, 100, 150, 200 bp | 100 bp |
| Tasa de error | 0.0, 0.01, 0.02 | 0.0 |
| Número de reads | 100, 500, 1000, 5000 | 1000 |
| Prefijo del genoma | 5K, 10K, 50K, 100K, 500K bp | 5,000 bp |
| Semilla aleatoria | 42 | 42 |
| Búsqueda RC | activada / desactivada | activada |

### Formato del ground truth (CSV)

```
read_id,position,strand,read_length,ref_name
read_0,1523,+,100,NC_000913.3
read_1,3841,-,100,NC_000913.3
read_2,892,+,100,NC_000913.3
```

El campo `position` es el índice de inicio (base 0) de la lectura en el prefijo
del genoma de referencia. Para reads en hebra `-`, la lectura es el complemento
reverso del fragmento en esa posición.

---

## Referencias complementarias (benchmark multi-referencia)

Para reforzar la robustez experimental, se incluyen dos referencias oficiales adicionales:

### PhiX174 (NC_001422.1)

| Campo | Valor |
|---|---|
| Organismo | *Escherichia* phage phiX174 |
| Accession | NC_001422.1 |
| Fuente | NCBI RefSeq |
| Longitud | 5,386 bp |
| GC% | 44.76% |
| Bases ambiguas | 0 |
| Ruta local | `data/reference/phix174_NC_001422_1.fasta` |
| Papel | `small_complete_reference` — benchmark sobre genoma completo sin truncado |

```bash
python scripts/prepare_dataset.py \
  --accession NC_001422.1 \
  --output data/reference/phix174_NC_001422_1.fasta
```

### Fago lambda (NC_001416.1)

| Campo | Valor |
|---|---|
| Organismo | *Enterobacteria* phage lambda |
| Accession | NC_001416.1 |
| Fuente | NCBI RefSeq |
| Longitud original | 48,502 bp |
| Longitud usada | 5,000 bp (prefijo controlado de 48,502 bp — SA O(n² log n)) |
| GC% | 55.96% |
| Ruta local | `data/reference/lambda_NC_001416_1.fasta` |
| Papel | `medium_reference_controlled_prefix` |

```bash
python scripts/prepare_dataset.py \
  --accession NC_001416.1 \
  --output data/reference/lambda_NC_001416_1.fasta \
  --max-length 5000
```

### Manifest de referencias

Las tres referencias están documentadas en `data/references_manifest.json`:

```bash
# Benchmark multi-referencia (ligero, ~12 s):
python scripts/run_multi_reference_benchmark.py \
  --manifest data/references_manifest.json \
  --output results/logs/multi_reference_benchmark.csv \
  --summary results/logs/multi_reference_summary.md
```

---

## Dataset complementario (opcional): reads reales Illumina

Para validación adicional con datos reales puede usarse el dataset SRR826444
del NCBI SRA (secuenciación de *E. coli* K-12 con Illumina HiSeq 2000).

| Campo | Valor |
|---|---|
| Accession SRA | SRR826444 |
| Plataforma | Illumina HiSeq 2000 |
| Longitud de lectura | 100 bp (paired-end) |
| Organismo | *E. coli* K-12 |
| Número de reads | ~15 M pares |

**Nota importante**: los reads reales no tienen ground truth conocido. La evaluación
se limita a la tasa de mapeo (% de reads mapeadas) sin P/R/F1. La integración de
reads reales está pendiente como trabajo futuro.

---

## Distinción entre datasets

| Dataset | Posiciones reales | Evaluación P/R/F1 | Estado |
|---|---|---|---|
| Sintético (prefijo NC_000913.3) | [OK] CSV ground truth | [OK] Completa | Dataset principal |
| Sintético (prefijo example1.fasta) | [OK] CSV ground truth | [OK] Completa | Demo rápida |
| Reads reales SRR826444 | [NO] No disponibles | [NO] Solo tasa de mapeo | Trabajo futuro |

---

## Nota sobre `example1.fasta`

El archivo `example1.fasta` (contig CR543861.1, *Acinetobacter* sp. ADP1, ~730 Kbp)
es un genoma de ejemplo incluido en el repositorio para demos rápidas del pipeline, pero
**no es el dataset principal del proyecto académico**. El dataset principal es
NC_000913.3 (*E. coli* K-12 MG1655), seleccionado por ser el estándar del campo.
