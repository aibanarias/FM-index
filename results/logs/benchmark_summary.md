# Benchmark Summary — 2026-06-21 22:28:01

## Dataset

- **Referencia oficial**: *Escherichia coli* K-12 MG1655 (`NC_000913.3`)
- **Fuente**: NCBI RefSeq — `data/reference/ecoli_k12_mg1655_NC_000913_3.fasta`
- **Contig**: `NC_000913.3`
- **Longitud disponible**: 50,000 bp
- **Prefijos utilizados en el benchmark**: [1000, 2500, 5000]

## Configuración del benchmark

| Parámetro | Valores |
|---|---|
| `reference_lengths` | [1000, 2500, 5000] |
| `num_reads` | [20, 50, 100] |
| `read_lengths` | [50, 100] |
| `error_rates` | [0.0, 0.02] |
| `seeds` | [42] |
| `run_naive` | True |

## Resumen de ejecución

| Métrica | Valor |
|---|---|
| Experimentos totales | 37 |
| Cuadrícula principal | 36 |
| Especiales | 1 |
| Tiempo total | 10.9 s |
| Correctitud FM vs naive (error=0.0) | Verificada en todos |

## 1. Speed-up FM-index vs búsqueda naive

> Speed-up = naive_mapping_time / fm_mapping_time  (build time excluido)

| Métrica | Valor |
|---|---|
| Speed-up medio | **90.78×** |
| Speed-up máximo | 240.41× |
| Speed-up mínimo | 16.87× |
| Mejor caso | `grid_ref5000_nr100_rl50_er0.02_s42` |
| Peor caso (mayor overhead relativo) | `grid_ref1000_nr100_rl100_er0.0_s42` |

## 2. Tiempo de construcción del índice vs tamaño de referencia

| Longitud referencia (bp) | Build time medio (s) |
|---|---|
| 1,000 | 0.00390 |
| 2,500 | 0.01302 |
| 5,000 | 0.02991 |

> La construcción es O(n² log n) — diseño académico que prioriza claridad
> sobre escalabilidad industrial.

## 3. Impacto de la tasa de error sobre el recall

| Tasa de error | Recall medio | Nota |
|---|---|---|
| 0.0 | 1.0000 | Búsqueda exacta — recall perfecto |
| 0.02 | 0.3611 | Reads mutadas no mapeables (limitación esperada de búsqueda exacta) |

## 4. Tiempo FM-index por longitud de lectura

| Longitud de lectura (bp) | ms/read (FM-index) |
|---|---|
| 50 | 0.0438 |
| 100 | 0.0724 |

## 5. Multi-hit con genoma repetitivo

Genoma: `ATCGATCG` × 125 = 1000 bp. Read length: 8 bp.
Cada lectura de 8 bp aparece en ~124 posiciones del genoma.

| Métrica | Valor |
|---|---|
| Total reads | 20 |
| Mapeadas | 20 (100%) |
| Multi-hit rate | 1.0000 |
| Unique rate | 0.0000 |
| Speed-up FM vs naive | 80.44× |

## 6. Limitaciones observadas

1. **Búsqueda exacta**: las reads con sustituciones no se mapean.
   El recall cae con error_rate > 0. Solución futura: backward search con mismatches.
2. **SA O(n² log n)**: límite práctico ~50 Kbp. Solución industrial: SA-IS / divsufsort.
3. **Sin indels**: solo sustituciones documentadas como limitación.
4. **Build overhead**: el speed-up se amortiza con ≥ 50 reads por referencia.

---
*Generado automáticamente por `scripts/run_benchmark.py` — 2026-06-21 22:28:01*
