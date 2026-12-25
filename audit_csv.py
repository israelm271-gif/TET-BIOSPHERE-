#!/usr/bin/env python3
"""Auditoría reproducible para el conjunto limpio de 30 CSVs de TET-Biosphere.

Solo utiliza la biblioteca estándar de Python 3 (sin dependencias externas).
Uso:
    python3 audit_csv.py
    python3 audit_csv.py --dir ./data
"""

import argparse
import csv
import math
import statistics
from pathlib import Path

CORE_SEEDS = ["101010", "202020", "303030", "404040", "505050", "606060"]
DOSE_SEEDS = ["900000", "707070", "242424"]
ALL_SEEDS = CORE_SEEDS + DOSE_SEEDS

EVAL_METRICS = [
    "Ac_cum_norm",
    "protists",
    "evenness_J",
    "shannon_H",
    "colonies",
    "d_spec",
    "d_morph",
    "species_dyn",
    "is_c3",
    "avg_modules",
    "tardigrades",
]


def _betacf(a: float, b: float, x: float) -> float:
    """Fracción continua de Lentz para la función beta incompleta regularizada."""
    fpmin = 1e-300
    qab = a + b
    qap = a + 1.0
    qam = a - 1.0
    c = 1.0
    d = 1.0 - qab * x / qap
    if abs(d) < fpmin:
        d = fpmin
    d = 1.0 / d
    h = d
    for m in range(1, 200):
        m2 = 2 * m
        aa = m * (b - m) * x / ((qam + m2) * (a + m2))
        d = 1.0 + aa * d
        if abs(d) < fpmin:
            d = fpmin
        c = 1.0 + aa / c
        if abs(c) < fpmin:
            c = fpmin
        d = 1.0 / d
        h *= d * c
        aa = -(a + m) * (qab + m) * x / ((a + m2) * (qap + m2))
        d = 1.0 + aa * d
        if abs(d) < fpmin:
            d = fpmin
        c = 1.0 + aa / c
        if abs(c) < fpmin:
            c = fpmin
        d = 1.0 / d
        delta = d * c
        h *= delta
        if abs(delta - 1.0) < 1e-12:
            break
    return h


def betainc(a: float, b: float, x: float) -> float:
    """Función beta incompleta regularizada I_x(a, b)."""
    if x <= 0.0:
        return 0.0
    if x >= 1.0:
        return 1.0
    bt = math.exp(
        math.lgamma(a + b)
        - math.lgamma(a)
        - math.lgamma(b)
        + a * math.log(x)
        + b * math.log(1.0 - x)
    )
    if x < (a + 1.0) / (a + b + 2.0):
        return bt * _betacf(a, b, x) / a
    return 1.0 - bt * _betacf(b, a, 1.0 - x) / b


def paired_ttest(xs: list[float], ys: list[float]) -> tuple[float, float, float]:
    """Devuelve (t_stat, p_two_sided, cohens_dz) para prueba t pareada (y - x)."""
    diffs = [y - x for x, y in zip(xs, ys)]
    n = len(diffs)
    mean_d = statistics.fmean(diffs)
    sd_d = statistics.stdev(diffs)
    if sd_d == 0.0:
        return (0.0, 1.0, 0.0)
    dz = mean_d / sd_d
    t_stat = mean_d / (sd_d / math.sqrt(n))
    df = n - 1
    p_val = betainc(df / 2.0, 0.5, df / (df + t_stat * t_stat))
    return (t_stat, p_val, dz)


def wilcoxon_exact_two_sided(xs: list[float], ys: list[float]) -> float:
    """Prueba exacta de rangos con signo de Wilcoxon (bilateral, N pequeño)."""
    diffs = [y - x for x, y in zip(xs, ys) if (y - x) != 0.0]
    m = len(diffs)
    if m == 0:
        return 1.0
    indexed = sorted(enumerate(diffs), key=lambda kv: abs(kv[1]))
    ranks = [0.0] * m
    i = 0
    while i < m:
        j = i
        while j + 1 < m and abs(indexed[j + 1][1]) == abs(indexed[i][1]):
            j += 1
        avg_rank = (i + j + 2) / 2.0
        for k in range(i, j + 1):
            ranks[indexed[k][0]] = avg_rank
        i = j + 1

    w_pos = sum(r for d, r in zip(diffs, ranks) if d > 0)
    w_neg = sum(r for d, r in zip(diffs, ranks) if d < 0)
    w_obs = min(w_pos, w_neg)
    total = 1 << m
    extreme = 0
    for mask in range(total):
        s_pos = 0.0
        for bit in range(m):
            if (mask >> bit) & 1:
                s_pos += ranks[bit]
        s_neg = sum(ranks) - s_pos
        if min(s_pos, s_neg) <= w_obs + 1e-12:
            extreme += 1
    return extreme / total


def classify_csv(name: str):
    """Clasifica (seed, regime) según el nombre exacto de archivo limpio."""
    low = name.lower()
    if "_bioma_semilla_" in low or "_saliva_" in low:
        return (None, None)
    for sd in CORE_SEEDS:
        if f"_s{sd}" in low:
            if "ondasooff" in low or "ondasoff" in low:
                return (sd, "OFF")
            if "ondasmax" in low:
                return (sd, "200X")
            if "ondason" in low:
                return (sd, "1X")
    for sd in DOSE_SEEDS:
        if f"_s{sd}" in low:
            if "ondasoff" in low:
                return (sd, "OFF")
            if "ondas25x" in low:
                return (sd, "25X")
            if "ondas100x" in low:
                return (sd, "100X")
            if "ondas200x" in low:
                return (sd, "200X")
    return (None, None)


def load_and_audit(path: Path) -> tuple[list[dict], dict]:
    """Carga un CSV (ignorando comentarios '#') y verifica su integridad."""
    rows: list[dict] = []
    with path.open("r", encoding="utf-8", newline="") as f:
        filtered = (line for line in f if not line.startswith("#"))
        reader = csv.DictReader(filtered)
        fieldnames = reader.fieldnames or []
        prev_spec = 0.0
        prev_morph = 0.0
        nan_count = 0
        inf_count = 0
        for idx, raw in enumerate(reader):
            row = {}
            for k, v in raw.items():
                if k in {"sample", "biome", "optics", "oee_class"}:
                    row[k] = v
                else:
                    try:
                        val = float(v)
                    except (ValueError, TypeError):
                        val = float("nan")
                    if math.isnan(val):
                        nan_count += 1
                    elif math.isinf(val):
                        inf_count += 1
                    row[k] = val
            spec_ev = row.get("speciation_events", 0.0)
            morph_u = row.get("morph_unique", 0.0)
            row["d_spec"] = 0.0 if idx == 0 else (spec_ev - prev_spec)
            row["d_morph"] = 0.0 if idx == 0 else (morph_u - prev_morph)
            prev_spec = spec_ev
            prev_morph = morph_u
            oee_cls = str(row.get("oee_class", ""))
            row["is_c3"] = 100.0 if "Clase 3" in oee_cls else 0.0
            rows.append(row)

    ep_diffs_ok = all(
        (rows[i]["oee_epoch"] - rows[i - 1]["oee_epoch"]) == 1.0
        for i in range(1, len(rows))
    )
    tk_diffs_ok = all(
        (rows[i]["tick"] - rows[i - 1]["tick"]) == 40.0
        for i in range(1, len(rows))
    )
    cons_vals = [r["conservation_pct"] for r in rows]
    ph_vals = [r["pH"] for r in rows]
    alc_max = max(r["alcohol_pct"] for r in rows)
    chl_max = max(r["chlorine_pct"] for r in rows)
    pure_chem = all(p == 7.0 for p in ph_vals) and alc_max == 0.0 and chl_max == 0.0

    info = {
        "name": path.name,
        "rows": len(rows),
        "cols": len(fieldnames),
        "ep_max": int(rows[-1]["oee_epoch"]),
        "nan": nan_count,
        "inf": inf_count,
        "ep_ok": ep_diffs_ok,
        "tk_ok": tk_diffs_ok,
        "pure_chem": pure_chem,
        "cons_min": min(cons_vals),
        "cons_mean": statistics.fmean(cons_vals),
        "cons_max": max(cons_vals),
        "mw_mean": statistics.fmean(r["mass_waves"] for r in rows),
        "biome": str(rows[0].get("biome", "")),
        "ok": (nan_count == 0 and inf_count == 0 and ep_diffs_ok and tk_diffs_ok and pure_chem),
    }
    return rows, info


def window_summary(rows: list[dict], ep_lo: int, ep_hi: int) -> dict:
    sub = [r for r in rows if ep_lo <= r["oee_epoch"] <= ep_hi]
    rec = {m: statistics.fmean(r[m] for r in sub) for m in EVAL_METRICS}
    rec["mw"] = statistics.fmean(r["mass_waves"] for r in sub)
    zeros = [int(r["oee_epoch"]) for r in sub if r["colonies"] == 0.0]
    rec["collapse"] = 1 if zeros else 0
    rec["first_zero"] = zeros[0] if zeros else None
    rec["n_zero"] = len(zeros)
    return rec


def print_paired_table(title: str, data: dict, seeds: list[str], r_a: str, r_b: str) -> None:
    print(f"\n=== {title} ({r_b} vs {r_a}, N={len(seeds)}) ===")
    header = (
        f"{'Métrica':<13} {'Mean_'+r_a:>10} {'Mean_'+r_b:>10} "
        f"{'MeanDiff':>10} {'MeanΔ%':>8} {'MedΔ%':>8} {'Pos':>5} "
        f"{'t_p':>8} {'d_z':>7} {'Wilc_p':>8}"
    )
    print(header)
    print("-" * len(header))
    for m in EVAL_METRICS:
        xs = [data[sd][r_a][m] for sd in seeds]
        ys = [data[sd][r_b][m] for sd in seeds]
        diffs = [y - x for x, y in zip(xs, ys)]
        pcts = [(y / x - 1.0) * 100.0 for x, y in zip(xs, ys)]
        pos = sum(1 for d in diffs if d > 0)
        _, t_p, dz = paired_ttest(xs, ys)
        w_p = wilcoxon_exact_two_sided(xs, ys)
        print(
            f"{m:<13} {statistics.fmean(xs):>10.2f} {statistics.fmean(ys):>10.2f} "
            f"{statistics.fmean(diffs):>+10.2f} {statistics.fmean(pcts):>+7.1f}% "
            f"{statistics.median(pcts):>+7.1f}% {pos}/{len(seeds):>1} "
            f"{t_p:>8.4f} {dz:>+7.2f} {w_p:>8.4f}"
        )


def main() -> None:
    parser = argparse.ArgumentParser(description="Audita los 30 CSVs limpios de TET-Biosphere.")
    parser.add_argument("--dir", default="./data", help="Carpeta con los CSVs (default: ./data)")
    args = parser.parse_args()

    data_dir = Path(args.dir)
    if not data_dir.exists():
        raise SystemExit(f"Error: no existe la carpeta {data_dir}")

    csv_files = sorted(data_dir.glob("*.csv"))
    records: dict[tuple[str, str], tuple[list[dict], dict]] = {}
    all_ok = True

    print(f"=== AUDITORÍA DE INTEGRIDAD ({len(csv_files)} CSVs en {data_dir}) ===")
    for p in csv_files:
        seed, reg = classify_csv(p.name)
        if seed is None:
            print(f"  [OMITIDO] {p.name}")
            continue
        rows, info = load_and_audit(p)
        records[(seed, reg)] = (rows, info)
        status = "OK" if info["ok"] else "FALLO"
        if not info["ok"]:
            all_ok = False
        print(
            f"  [{status}] {p.name:<54} ep={info['ep_max']:>4} "
            f"cons=[{info['cons_min']:.3f},{info['cons_max']:.3f}] "
            f"mw={info['mw_mean']:.3f}"
        )

    print(f"\nArchivos clasificados limpios: {len(records)} | Integridad global: {'PASS' if all_ok else 'FAIL'}")

    # Núcleo N=6 (OFF vs 1X vs 200X)
    s6 = {}
    for sd in CORE_SEEDS:
        mep = min(records[(sd, r)][1]["ep_max"] for r in ("OFF", "1X", "200X"))
        s6[sd] = {r: window_summary(records[(sd, r)][0], 101, mep) for r in ("OFF", "1X", "200X")}
    print_paired_table("NÚCLEO N=6", s6, CORE_SEEDS, "OFF", "1X")
    print_paired_table("NÚCLEO N=6", s6, CORE_SEEDS, "OFF", "200X")
    print_paired_table("NÚCLEO N=6", s6, CORE_SEEDS, "1X", "200X")

    # Dosis-respuesta N=3 (900000, 707070, 242424)
    dr_regs = ["OFF", "25X", "100X", "200X"]
    s_dr = {}
    for sd in DOSE_SEEDS:
        mep = min(records[(sd, r)][1]["ep_max"] for r in dr_regs)
        s_dr[sd] = {r: window_summary(records[(sd, r)][0], 101, mep) for r in dr_regs}

    print("\n=== DOSIS-RESPUESTA 8r (N=3: 900000 + 707070 + 242424) ===")
    print(f"{'Métrica':<13} {'OFF':>10} {'25X':>10} {'100X':>10} {'200X':>10} | {'25X%':>7} {'100X%':>7} {'200X%':>7}")
    print("-" * 86)
    for m in ["mw", "Ac_cum_norm", "colonies", "d_spec", "species_dyn", "is_c3", "shannon_H", "evenness_J", "avg_modules", "protists", "tardigrades"]:
        means = [statistics.fmean(s_dr[sd][r][m] for sd in DOSE_SEEDS) for r in dr_regs]
        if means[0] != 0:
            ds = [f"{(means[i]/means[0]-1)*100:+.1f}%" for i in (1, 2, 3)]
        else:
            ds = ["—", "—", "—"]
        print(f"{m:<13} {means[0]:>10.2f} {means[1]:>10.2f} {means[2]:>10.2f} {means[3]:>10.2f} | {ds[0]:>7} {ds[1]:>7} {ds[2]:>7}")

    # Final N=9 (OFF vs 200X)
    s9 = {}
    for sd in ALL_SEEDS:
        mep = min(records[(sd, "OFF")][1]["ep_max"], records[(sd, "200X")][1]["ep_max"])
        s9[sd] = {
            "OFF": window_summary(records[(sd, "OFF")][0], 101, mep),
            "200X": window_summary(records[(sd, "200X")][0], 101, mep),
        }
    print_paired_table("FINAL N=9", s9, ALL_SEEDS, "OFF", "200X")
    c_off = sum(s9[sd]["OFF"]["collapse"] for sd in ALL_SEEDS)
    c_max = sum(s9[sd]["200X"]["collapse"] for sd in ALL_SEEDS)
    print(f"\nColapsos de colonias (colonies == 0) en N=9: OFF {c_off}/9 | 200X {c_max}/9")

    # Línea base geométrica OFF (N=9)
    print("\n=== LÍNEA BASE OFF POR GEOMETRÍA (N=9) ===")
    groups: dict[str, list[dict]] = {}
    for sd in ALL_SEEDS:
        terr = records[(sd, "200X")][1]["biome"].split("|")[0]
        rec = s9[sd]["OFF"]
        groups.setdefault(terr, []).append(rec)
        print(
            f"  {sd} | terr={terr:<8} | Ac_cum={rec['Ac_cum_norm']:>9.1f} | "
            f"col={rec['colonies']:>6.1f} | d_spec={rec['d_spec']:.3f} | mod={rec['avg_modules']:.3f}"
        )
    print("\nPromedios por terreno:")
    for terr, items in sorted(groups.items()):
        print(
            f"  {terr:<8} (n={len(items)}): Ac_cum={statistics.fmean(x['Ac_cum_norm'] for x in items):>9.1f} | "
            f"col={statistics.fmean(x['colonies'] for x in items):>6.1f} | "
            f"mod={statistics.fmean(x['avg_modules'] for x in items):.3f}"
        )


if __name__ == "__main__":
    main()