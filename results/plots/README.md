# Gráficas del benchmark

Generadas automáticamente por `scripts/plot_results.py` desde `results/logs/benchmark_results.csv`.

## Dataset

- **Referencia**: *E. coli* K-12 MG1655, NC_000913.3 (NCBI RefSeq)
- **Prefijos usados**: 1,000 – 5,000 bp (configuración demo)
- **Reads sintéticas** con semilla 42

## Gráficas generadas (16 archivos)

### `speedup_vs_num_reads.png`
**Speed-up FM-index vs búsqueda naive por número de reads**

Speed-up por tamaño de referencia y volumen de reads. Líneas separadas para cada longitud de referencia.

- **Conclusión principal**: A mayor referencia y más reads, el FM-index alcanza speed-ups de ~230×.
- **Uso en presentación**: Presentación — muestra el valor práctico del índice

### `speedup_vs_num_reads_slide.png`
**Speed-up FM-index vs naive — versión diapositiva (tema oscuro 16:9)**

Mismos datos que speedup_vs_num_reads.png con diseño optimizado para proyector: fondo azul oscuro, líneas más gruesas, tipografía más grande, sin márgenes blancos.

- **Conclusión principal**: Speed-up crece con el tamaño de referencia: hasta ~235× para ref=5,000 bp.
- **Uso en presentación**: Presentación — versión slide de la gráfica de speed-up

### `mapping_time_vs_num_reads.png`
**Tiempo de mapeo total vs número de reads**

Dos series: FM-index y naive. Ambas son lineales en el número de reads, pero la pendiente del FM-index es ~100× más suave.

- **Conclusión principal**: FM-index escala linealmente y mucho más rápido que naive.
- **Uso en presentación**: Presentación — escalabilidad lineal con pendiente mucho menor

### `build_time_vs_reference_length.png`
**Tiempo de construcción del índice vs longitud de referencia (SA O(n² log n))**

El build time crece cuadráticamente con la longitud de referencia. Justifica el uso de prefijos controlados.

- **Conclusión principal**: El cuello de botella es el SA. Solución industrial: SA-IS O(n log n).
- **Uso en presentación**: Presentación — análisis de complejidad y limitaciones

### `build_time_vs_reference_length_slide.png`
**Construcción del índice vs longitud de referencia — versión diapositiva (tema oscuro)**

Mismos datos que build_time_vs_reference_length.png con diseño optimizado para proyector: fondo azul oscuro, línea gruesa teal, anotaciones de valor en cada punto.

- **Conclusión principal**: Build time crece cuadráticamente con n. SA académico O(n² log n): cuello de botella de construcción.
- **Uso en presentación**: Presentación — slide de escalabilidad (construcción)

### `mean_time_per_read_vs_read_length.png`
**Tiempo de búsqueda FM-index por lectura vs longitud de read**

La búsqueda backward search es O(m): el tiempo por lectura crece linealmente con la longitud de la lectura.

- **Conclusión principal**: Confirma experimentalmente la complejidad O(m) teórica.
- **Uso en presentación**: Presentación — verificación experimental de la teoría

### `mean_time_per_read_vs_read_length_slide.png`
**Tiempo por lectura vs longitud de read — versión diapositiva (tema oscuro, 5 puntos)**

5 puntos de datos (rl=25/50/75/100/150 bp) medidos directamente vía locate() en NC_000913.3[:5000]. Diseño oscuro con línea naranja, fill_between y badge de complejidad O(m).

- **Conclusión principal**: Tiempo/read crece linealmente con m. Confirma experimentalmente la complejidad O(m) del backward search.
- **Uso en presentación**: Presentación — slide de escalabilidad (búsqueda)

### `recall_vs_error_rate.png`
**Recall vs tasa de error (búsqueda exacta)**

Con error_rate=0.0 el recall es perfecto (1.0). Con errores, las reads mutadas no pueden ser mapeadas por el mapper exacto. La caída es esperada.

- **Conclusión principal**: Búsqueda exacta: recall perfecto para reads sin errores. Con errores: recall cae (limitación conocida).
- **Uso en presentación**: Presentación — honestidad sobre limitaciones del mapper exacto

### `precision_recall_f1_vs_error_rate.png`
**Precision / Recall / F1 vs tasa de error**

Tres métricas simultáneas. La precisión se mantiene ≈1.0 (las reads que mapean, mapean en posiciones correctas). El recall cae con los errores.

- **Conclusión principal**: Precision ≈ 1.0 siempre; recall cae con error_rate. F1 refleja la caída del recall.
- **Uso en presentación**: Presentación — análisis completo de las tres métricas P/R/F1

### `precision_recall_f1_vs_error_rate_slide.png`
**Precision / Recall / F1 vs tasa de error — versión diapositiva (tema oscuro)**

Mismos datos que precision_recall_f1_vs_error_rate.png con diseño oscuro para proyector: tres series (Precision teal, Recall naranja, F1 púrpura), anotaciones de valor en cada punto, badge 'Precision = 1.0 siempre' y anotación explicando la caída del recall.

- **Conclusión principal**: Precision = 1.0 siempre; recall cae a ~0.36 con error_rate=0.02 (búsqueda exacta).
- **Uso en presentación**: Presentación — slide de métricas P/R/F1, diseño oscuro

### `multi_hit_rate_repetitive_reference.png`
**Multi-hit en genoma repetitivo (ATCGATCG × 125, read_length=8 bp)**

En un genoma con un motivo de 8 bp repetido 125 veces, cada read de 8 bp aparece en ~124 posiciones. Ilustra la ambigüedad en regiones repetitivas.

- **Conclusión principal**: El FM-index detecta y reporta todas las posiciones. En genomas reales, las regiones repetitivas generan multi-hits.
- **Uso en presentación**: Presentación — comportamiento en regiones repetitivas

### `multi_hit_rate_repetitive_reference_slide.png`
**Multi-hit en genoma repetitivo — versión diapositiva (tema oscuro)**

Distribución de mapeo en genoma ATCGATCG × 125 (1,000 bp, read_length=8 bp). Barra naranja dominante (multi-hit=100%), barras muted en 0 con etiqueta, anotación '~124 posiciones por read' con flecha.

- **Conclusión principal**: 100% de reads con multi-hit. El FM-index detecta toda la ambigüedad en regiones repetitivas.
- **Uso en presentación**: Presentación — slide de multi-hit en genoma repetitivo

### `mapped_unique_multi_unmapped_counts.png`
**Categorías de mapeo FM-index (experimento representativo, error_rate=0.0)**

Muestra cuántas reads quedan como únicas, multi-hit o no mapeadas. Usa el experimento con mayor referencia y más reads, error_rate=0.0.

- **Conclusión principal**: La mayoría de reads mapean de forma única. Los multi-hits son los ambiguos en regiones repetidas del genoma.
- **Uso en presentación**: Presentación — comprensión intuitiva de los resultados del mapper

### `memory_peak_vs_reference_length.png`
**Memoria pico (build FM-index) vs longitud de referencia**

Coste de memoria de la tabla OCC completa (sin muestreo). Crece linealmente con el tamaño del genoma.

- **Conclusión principal**: Memoria O(n·σ). Optimización posible: OCC muestreada cada k posiciones.
- **Uso en presentación**: Opcional — detalle técnico del diseño de la tabla OCC

### `speedup_distribution.png`
**Distribución del speed-up en todos los experimentos**

Histograma de speed-ups. Muestra rango y concentración. El speed-up varía con referencia, num_reads y read_length.

- **Conclusión principal**: La distribución tiene cola larga hacia valores altos (>200×). El speed-up crece con el tamaño de la referencia.
- **Uso en presentación**: Opcional — visión agregada del speed-up

### `correctness_validation_vs_naive.png`
**Validación de correctitud frente a naive (FM-index, error_rate=0.0)**

Panel de validación con estilo oscuro (alineado con la presentación). Muestra recall, precision, coincidencia con naive, discrepancias, falsos positivos, falsos negativos y tests pasados. Datos de los 18 experimentos grid con error_rate=0.0.

- **Conclusión principal**: Recall=Precision=1.0 en todos los experimentos. FM-index reproduce exactamente las posiciones de la búsqueda naive.
- **Uso en presentación**: Slide de correctitud — sustituye la gráfica de categorías de mapeo

## Limitaciones de interpretación

1. Los speed-ups se miden con el SA académico O(n² log n). Con SA-IS los build times
   serían mucho menores pero los speed-ups de búsqueda serían iguales.

2. La caída de recall con error_rate > 0 es **esperada y correcta** para un mapper exacto.
   No es un bug: es la limitación documentada de la búsqueda exacta.

3. Los experimentos de multi-hit usan un genoma artificial extremo.
   En genomas reales, la tasa de multi-hit es mucho menor.

---

*Generado automáticamente por `scripts/plot_results.py`*
