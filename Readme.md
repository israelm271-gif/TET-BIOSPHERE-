# TET-Biosphere v12.5.3
<a href="https://doi.org/10.5281/zenodo.25641025"><img src="https://zenodo.org/badge/DOI/10.5281/zenodo.25641025.svg" alt="DOI"></a>

**Demo en vivo:** https://israelm271-gif.github.io/TET-BIOSPHERE-/ | **DOI (todas las versiones):** `10.5281/zenodo.25641024`

**Apoyar en itch.io:** https://tetmislas.itch.io/tet-biosphere

Microscopio virtual autónomo de vida artificial en un único archivo HTML, con física discreta conservativa, ondas hidrodinámicas tipo TET-PDE (`wave_gain` `1×–200×`), síntesis de audio procedural **TET-Acoustic**, exportación de telemetría CSV y auditoría estadística reproducible sobre **30 corridas limpias (`N = 9` semillas)**.

> **English Abstract / Overview**
> TET-Biosphere v12.5.3 is a self-contained single-file browser-based artificial life microscope featuring closed mass/energy accounting, a discrete wave field (`wave_gain` `1×–200×`), modular agents (up to 12 modules from 8 module types), a neutral shadow-model reference (Bedau-Packard / Shannon metrics), procedural Web Audio (**TET-Acoustic**), and CSV export. This release packages **30 clean matched `Estanque` CSV runs across 9 deterministic seeds** (`18` core runs `101010–606060` + `12` dose-response runs on high-obstacle `8r` seeds `900000`, `707070`, and `242424`). Across all `9` paired seeds, strong hydrodynamic forcing (`200×` vs `OFF`) increases cumulative normalized adaptive activity (`Ac_cum_norm`) in **`9/9` seeds** (mean `+107.7%`, median `+134.3%`, paired *t*-test `p = 0.0012`, Cohen's `d_z = +1.63`, exact Wilcoxon `p = 0.0039`), and reduces colony zero-collapses from `8/9` to `5/9`. Independently of waves, high-obstacle (`8r`) droplets start hyperactive in `OFF` baseline (`4/4` seeds: `369k–643k` vs `5/5` `0–4r` seeds: `93k–215k`, zero overlap). However, this dataset **does not** demonstrate increased modular complexity (`avg_modules` `+0.4%`, `p = 0.866`), open-ended evolution (OEE), origin of life, or a universal intermediate sweet spot (`25×–100×`).

## Cómo abrir el simulador

1. Abre `index.html` directamente en un navegador moderno (o visita el enlace de GitHub Pages una vez activado).
2. En móvil, puedes alternar entre **Vista Limpia** (microscopio con controles `FOCO | MAREA` y barra superior `INSP. / HUD / LAB / CINE`) y **Hub** (controles de velocidad, `Auto-pausa`, `↻ Reiniciar` con confirmación de 2 toques, bitácora y exportación CSV).

## Estructura del repositorio

```text
.
├── index.html       # TET-Biosphere v12.5.3 (archivo HTML único, autónomo)
├── audit_csv.py     # Script de auditoría reproducible (solo stdlib Python 3)
├── README.md        # Documentación y síntesis estadística verificada
├── CITATION.cff     # Metadatos de citación para GitHub / Zenodo (v1.2.0)
├── LICENSE          # Licencia MIT
└── data/            # Exactamente los 30 CSVs limpios de Estanque (ver lista)
```

*Nota de versiones:* los 30 CSVs limpios provienen de las versiones congeladas compatibles `v12.3.5.5` (pares `OFF`/`1×` del núcleo), `v12.4.1` (`200×` de `101010–303030`), `v12.5.1` (`200×` de `404040–606060` y barrido de `900000`) y `v12.5.3` (barridos de `707070` y `242424`). `v12.5.3` mantiene idéntica la física, ecuaciones de onda y telemetría CSV, añadiendo únicamente mejoras de interfaz y audio procedural.

## Hallazgos verificados (`N = 9` semillas, 30 CSVs limpios)

### Qué SÍ está demostrado

- **Integridad y conservación:** `30/30` archivos limpios con `0 NaN`, `0 Inf`, saltos exactos `oee_epoch diff = 1`, `tick diff = 40`, química neutra (`pH = 7.0`, `alcohol_pct = 0`, `chlorine_pct = 0`) y `conservation_pct` acotada entre `99.989%` y `100.944%`.
- **Aumento universal de `Ac_cum_norm` con ondas `200×` vs `OFF` (`N = 9`):**
  - `9/9` semillas positivas (`316,281.3 → 501,072.3`).
  - Media de cambio relativo: **`+107.7%`** (mediana **`+134.3%`**).
  - Diferencia media: **`+184,791.1`**.
  - Prueba *t* pareada: **`p = 0.0012`**, Cohen **`d_z = +1.63`**.
  - Prueba exacta de Wilcoxon: **`p = 0.0039`**.
- **Núcleo pareado `N = 6` (`101010–606060`):** `1×` es estadísticamente indistinguible de `OFF` (`+4.5%`, `t_p = 0.7670`), mientras `200×` salta `+157.7%` vs `OFF` (`6/6 +`, `t_p = 0.0002`, `d_z = +3.80`, Wilcoxon `p = 0.0312`) y `protists` sube `+2.4%` frente a `1×` (`6/6 +`, `t_p = 0.0379`, Wilcoxon `p = 0.0312`).
- **Reducción de colapsos coloniales (`colonies == 0`):** en `N = 9` baja de **`8/9` en `OFF`** a **`5/9` en `200×`**.
- **Efecto base por densidad de obstáculos (`OFF`, sin ondas, `N = 9`):** separación **`4/4` vs `5/5` sin solapamiento** entre semillas con `8` rocas (`369k–643k`) y semillas con `0–4` rocas (`93k–215k`):
  - `arrecife 8r` (`242424`, `n = 1`): `586,750.1` (`col 56.9`, `d_spec 3.49`, `avg_modules 5.06`).
  - `canales 8r` (`606060`, `900000`, `707070`, `n = 3`): `486,227.6` (`col 194.5`, `d_spec 1.69`, `avg_modules 4.59`).
  - `abierta 0r` (`303030`, `505050`, `n = 2`): `177,508.5` (`col 83.6`, `avg_modules 4.88`).
  - `islas 3–4r` (`101010`, `202020`, `404040`, `n = 3`): `148,693.8` (`col 62.5`, `avg_modules 4.98`).

### Limitaciones y qué NO está demostrado

- **No hay salto de complejidad modular:** `avg_modules` permanece plano (`4.83 → 4.85`, `+0.4%`, `t_p = 0.8660`, `d_z = +0.06`).
- **No demuestra evolución abierta (OEE) ni origen de la vida:** las métricas Bedau-Packard/Shannon operan sobre un espacio finito de `96` bins y genomas modulares acotados (`1–12` módulos de `8` tipos), con límites móviles en dispositivo (`680/360/10/520`).
- **Sin efectos significativos en diversidad o especiación neta (`N = 9`):** `shannon_H` (`+2.7%`, `t_p = 0.1750`), `evenness_J` (`+1.7%`, `t_p = 0.3131`), `protists` (`+0.7%`, `t_p = 0.2656`), `d_spec` (`-0.25`, `t_p = 0.5079`), `d_morph` (`-0.03`, `t_p = 0.6607`), `species_dyn` (`-2.59`, `t_p = 0.2932`), `Clase 3 %` (`-3.16 pp`, `t_p = 0.5501`) y `tardigrades` (`+0.17`, `t_p = 0.6076`).
- **Sin «sweet spot» universal en `25×–100×`:** en las `3` semillas `8r` (`900000`, `707070`, `242424`), `Ac_cum_norm` sube suavemente (`540.7k → 554.2k → 568.2k → 587.3k`, `+8.6%`) y `shannon_H` también (`2.447 → 2.495 → 2.527 → 2.583`, `+5.6%`), pero el comportamiento temporal varía según la semilla y `arrecife 8r` solo cuenta con `n = 1`.

## Archivos exactos para `data/` (30 CSVs limpios)

Copia únicamente estos **30 archivos** dentro de `data/`:

**Núcleo pareado (18 archivos, `101010–606060`):**
- `tet_biosphere_v12_3_5_5_estanque_s101010OndasOFF.csv`
- `tet_biosphere_v12_3_5_5_estanque_s101010OndasON.csv`
- `tet_biosphere_v12_4_1_estanque_s101010OndasMAX.csv`
- `tet_biosphere_v12_3_5_5_estanque_s202020OndasOFF.csv`
- `tet_biosphere_v12_3_5_5_estanque_s202020OndasON.csv`
- `tet_biosphere_v12_4_1_estanque_s202020OndasMAX.csv`
- `tet_biosphere_v12_3_5_5_estanque_s303030OndasOFF.csv`
- `tet_biosphere_v12_3_5_5_estanque_s303030OndasON.csv`
- `tet_biosphere_v12_4_1_estanque_s303030OndasMAX.csv`
- `tet_biosphere_v12_3_5_5_estanque_s404040OndasOFF.csv`
- `tet_biosphere_v12_3_5_5_estanque_s404040ondasON.csv` *(nota: `ondasON` en minúscula en el archivo original)*
- `tet_biosphere_v12_5_1_estanque_s404040OndasMAX.csv`
- `tet_biosphere_v12_3_5_5_estanque_s505050OndasOFF.csv`
- `tet_biosphere_v12_3_5_5_estanque_s505050OndasON.csv`
- `tet_biosphere_v12_5_1_estanque_s505050OndasMAX.csv`
- `tet_biosphere_v12_3_5_5_estanque_s606060OndasOFF.csv`
- `tet_biosphere_v12_3_5_5_estanque_s606060OndasON.csv`
- `tet_biosphere_v12_5_1_estanque_s606060OndasMAX.csv`

**Dosis-respuesta `8r` (12 archivos, `900000`, `707070`, `242424`):**
- `tet_biosphere_v12_5_1_estanque_s900000OndasOFF.csv`
- `tet_biosphere_v12_5_1_estanque_s900000Ondas25X.csv`
- `tet_biosphere_v12_5_1_estanque_s900000Ondas100X.csv`
- `tet_biosphere_v12_5_1_estanque_s900000Ondas200X.csv`
- `tet_biosphere_v12_5_3_estanque_s707070OndasOFF.csv`
- `tet_biosphere_v12_5_3_estanque_s707070Ondas25X.csv`
- `tet_biosphere_v12_5_3_estanque_s707070Ondas100X.csv`
- `tet_biosphere_v12_5_3_estanque_s707070Ondas200X.csv`
- `tet_biosphere_v12_5_3_estanque_s242424OndasOFF.csv`
- `tet_biosphere_v12_5_3_estanque_s242424Ondas25X.csv`
- `tet_biosphere_v12_5_3_estanque_s242424Ondas100X.csv`
- `tet_biosphere_v12_5_3_estanque_s242424Ondas200X.csv`

**8 archivos previos excluidos (NO incluir en `data/`):**
`tet_biosphere_v11_8_estanque.csv` (caída de conservación a `57.720%`), `tet_biosphere_v12_0_estanque.csv`, `tet_biosphere_v12_1_estanque.csv`, `tet_biosphere_v12_2_estanque_s599134.csv` (corridas únicas sin control pareado), `tet_biosphere_v12_3_1_saliva_s620965.csv` (muestra `saliva` + estrés químico), `tet_biosphere_v12_3_2_estanque_s101010.csv` y `tet_biosphere_v12_3_2_estanque_s544676.csv` (estrés químico activo) y `tet_biosphere_v12_4_bioma_semilla_s265222.csv` (prueba corta de 66 épocas con cloro `10.31%`).

## Reproducibilidad

`audit_csv.py` no requiere instalar paquetes externos (solo biblioteca estándar de Python 3):

```bash
python3 audit_csv.py --dir ./data
```

## Licencia y citación

Distribuido bajo licencia **MIT** (ver `LICENSE`). Para citar el software o el conjunto de datos, utiliza `CITATION.cff` o el DOI asignado por Zenodo tras publicar la versión.
