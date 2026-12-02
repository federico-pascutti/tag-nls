# Cómo funciona el análisis de TAG por barridos de pérdida neutra

Este documento explica qué hace `tagnls` (Python) y `R/tag_nls.R`, que implementan el mismo método con las mismas opciones. El método sigue a Li et al. 2014, *Plant J* 77:160, y Li, Butka & Wang 2014, *Sci Rep* 4:6581.

## Fundamento

En infusión directa con aductos de amonio, cada TAG aparece como [M+NH4]+. En el triple cuadrupolo, un barrido de pérdida neutra (NL) de *RCOOH + NH3* detecta solo los precursores que pierden ese ácido graso (AG). Un barrido por AG (NL 217 → 12:0, NL 273 → 16:0, …) da, para cada TAG C:D (carbonos acilo totales : dobles enlaces totales), la lista de AG que contiene. Con esa lista se reconstruyen las especies moleculares (p. ej. 52:2 → 16:0/18:1/18:1). La especie se informa sin posición sn, porque el método no la resuelve.

## Pasos

| # | Qué hace | Opciones |
|---|---|---|
| 1 | Tabla de TAG con su m/z [M+NH4]+, calculada desde la fórmula o leída de un CSV | `database` / `tag_db_file` |
| 2 | Lee un archivo de picos por barrido. Los barridos de especies y los que son solo del estándar interno (p. ej. NL 285 para tri17:1) van por separado | `scans`, `standard_scans` |
| 3 | Estándar interno: el pico más intenso a ±0,6 Da de la m/z de su TAG (p. ej. 51:3), dividido por su número de cadenas | `internal_standards` |
| 4 | Borra ventanas de m/z de barridos específicos | `exclusions` |
| 5 | Asigna cada pico a los TAG cuya m/z está a ±0,6 Da | `tolerance_da` |
| 6 | Descarta picos ≤ 1000 cuentas | `min_intensity` |
| 7 | Deja un pico por TAG en cada barrido (el más intenso), para que un pico de ruido nunca se use como vecino en la corrección isotópica | |
| 8 | Corrección isotópica dentro del barrido: resta al TAG C:D el M+2 del TAG C:(D+1) | `isotope.model` |
| 9 | Descarta lo que queda por debajo del 1 % del TAG más intenso del barrido | `min_rel_intensity` |
| 10 | Une los barridos | |
| 11 | Corrección isotópica entre barridos (M+2 del fragmento neutro) | `cross_scan` |
| 12 | Abundancia de cada AG en cada TAG: intensidad ÷ (EI por cadena) × cantidad de EI × AF_TAG × AF_FA | `response_factors`, `tag_response_factors` |
| 13 | Resta el blanco, TAG×AG por TAG×AG | `blank` |
| 14 | Arma las especies candidatas: tríos de AG detectados que suman el C:D del TAG | `exclude_tags` |
| 15 | Busca los AG únicos de cada candidata dentro de su TAG | |
| 16 | Cuantifica cada especie | `method` |
| 17 | Totales, % molar y cantidad por mg de muestra | `mass_mg` |
| 18 | Perfil de AG que implican los TAG | |

### Paso 8: corrección isotópica

- **`product_ion`** (Li et al. 2014, recomendado). La fracción que se resta se calcula para cada TAG con la fórmula del ion producto (el fragmento con carga), porque en un barrido NL solo se detecta el M+2 cuyos isótopos quedaron en ese fragmento. Se aplica en cascada: al TAG C:D se le resta el M+2 ya corregido del TAG C:(D+1), igual que la ecuación 2 del paper de soja. Para tus TAG la fracción ronda 7–10 %.
- **`fixed`**: resta una fracción fija (`m2_factor`, por defecto 13 %) de la señal sin corregir del vecino. Es más simple, pero en barridos NL sobrecorrige.
- **`none`**: sin corrección.

### Paso 11: corrección entre barridos

Un AG con un doble enlace más, perdido con dos átomos pesados en el neutro, tiene la misma pérdida neutra que el AG más saturado. Por ejemplo, 16:1 con dos ¹³C pierde 273 Da, igual que 16:0. Esa señal aparece en el barrido de 16:0, a la m/z del TAG con un doble enlace menos, y se resta. Es chica (≈ 2 %), pero el método publicado la hace.

### Paso 13: blanco

- **`normalized`**: el blanco lleva el estándar interno, como en Li et al. 2014. Se normaliza igual que la muestra y se resta en cantidades.
- **`intensity`**: el blanco no lleva estándar, por ejemplo un solvente. Se restan intensidades, lo que supone las mismas condiciones de adquisición.

En ambos casos el resultado nunca baja de 0.

### Paso 16: cuantificación

- **`li2014`** (recomendado). La cantidad de cada especie es el promedio, sobre sus AG únicos, de abundancia ÷ copias del AG. En el ejemplo del paper, 16:0/18:1/18:3 = (A₁₈:₁ + A₁₈:₃)/2. Las candidatas sin AG único no se ponen en 0. Del total del TAG (suma de abundancias ÷ 3) se resta lo asignado a las especies resueltas:
  - Si queda **una** candidata sin resolver, recibe esa diferencia (`by_difference`).
  - Si quedan **varias**, la diferencia se informa como un **grupo** (`group`), como hace el paper. Las cadenas de un grupo no entran en el perfil de AG.
- **`unique_fa`**: método simplificado. Usa un solo AG único, elegido por un orden de preferencia; las especies sin AG único quedan sin cuantificar y se marcan.
- **`nnls`** (solo en Python): ajusta todas las señales de AG del TAG a la vez con mínimos cuadrados no negativos. Marca los TAG en que la solución no es única (`identifiable = False`).

### Unidades

El resultado sale en la unidad en que se ingresa la cantidad de estándar interno. Si se ingresa en nmol, las cantidades son nmol de cada especie y los porcentajes son % molar. Si además se da la masa de muestra, se agrega nmol/mg.

Si el estándar se ingresa como "15 ppm", el resultado son "ppm equivalentes de tripalmitina". Una razón de intensidades es una razón molar, así que esos valores no son ppm reales de cada especie: el error por peso molecular va de −21 % a +10 % entre 36:0 y 54:3.

## Gráficos

Cada corrida genera gráficos en PNG y en un formato editable (SVG en Python, PDF en R). Se controlan con la sección `[plots]` del TOML o con las variables `make_plots`, `plot_samples` y `plot_reference` de R.

| Archivo | Gráfico | Para qué sirve |
|---|---|---|
| `species_profile` | Puntos: % molar de cada especie, un color por muestra, ordenadas por C:D | Comparar especies entre muestras con valores precisos. Las especies por debajo de `min_pct` en todas las muestras se suman en "Other" |
| `composition` | Barras por número total de carbonos y por dobles enlaces | Ver si cambia el largo de cadena o la insaturación |
| `fa_profile` | Barras por AG | El perfil de AG que implican los TAG |
| `<muestra>_tag_fa` | Heatmap de masas de TAG × barridos NL (log₁₀ de la abundancia) | Control de calidad: qué AG se detectó en cada masa. Solo muestra masas con especies candidatas |
| `log2_change` | Heatmap divergente de log₂(muestra / referencia) | Qué especies suben (rojo) o bajan (azul) respecto de la referencia. "n.d." = la especie no se cuantificó por separado en alguna de las dos muestras |

En R, cada muestra se corre por separado. Para los gráficos comparativos, se corre cada muestra y en la última se indican todas en `plot_samples`: el script lee sus resultados de `output_dir`.

## Limitación: AF_TAG

El método publicado corrige además la respuesta del equipo según la masa de cada TAG (AF_TAG). Esos factores se obtienen con curvas de TAG sintéticos medidos en el mismo equipo; según Li et al. 2014 (*Sci Rep*), esa corrección tiene más impacto que la de AF_FA. Si no se cargan (`tag_response_factors`), el programa usa AF_TAG = 1 para todos los TAG. En ese caso las cantidades son equivalentes del estándar interno corregidos por AF_FA: las comparaciones de una misma especie entre muestras no se ven afectadas, pero sí las proporciones entre especies de distinta masa.

AF_TAG es distinto de una corrección por peso molecular: corrige cuánta señal da el equipo por mol de cada TAG. El peso molecular solo importa si los resultados se expresan en masa, y eso se evita expresando en nmol.

## Recomendaciones

- Usar un estándar interno ausente de la muestra (tri17:1, tri15:0 o uno deuterado), como recomiendan Li et al. 2014 y Han et al. 2017. Con un estándar endógeno, como la tripalmitina, ese TAG no se puede medir en la muestra. Verificar con un blanco que el organismo no tenga ese AG.
- Revisar el heatmap TAG × AG y la distribución de `dif_mz` en `<muestra>_features.csv`: desvíos sistemáticos cerca de la tolerancia indican que conviene recalibrar.
- Al excluir ventanas de m/z (`exclusions`), comprobar con el estándar inyectado solo qué señal realmente le pertenece, para no borrar especies endógenas de masa parecida.

## Resultados en el dataset sintético

El dataset sintético tiene composición conocida: 9 barridos NL, una segunda muestra con más 12:0, un blanco con señal de fondo y tri17:1 como estándar (`examples/make_synthetic.py`). Error absoluto total sobre el perfil (% molar) de la primera muestra:

| Configuración | Error total (pp) |
|---|---:|
| `unique_fa`: tripalmitina como estándar, 13 % fijo, sin blanco (`config_unique_fa.toml`) | 28,2 |
| `li2014` con corrección isotópica de producto, entre barridos y blanco (`config.toml`) | 3,1 |
| `nnls` con las mismas correcciones (`config_nnls.toml`) | 2,2 |

Para `li2014`, el grupo de 44:0 se compara con la suma de sus dos especies reales. Con `li2014`, las cantidades absolutas de las especies resueltas quedan a menos de 10 % de las reales.

## Equivalencia R ↔ Python

`validation/run_parity.sh` corre las dos versiones con tres configuraciones (`validation/scenarios/`: método de Li 2014 con blanco normalizado y AF_TAG de prueba, método `unique_fa`, y blanco por intensidad). Compara todas las tablas: la diferencia relativa máxima es < 1e-14.
