#!/usr/bin/env python3
"""
Supplementary table: association statistics for rs201718043 across Biobank
Japan phenotypes, with per-analysis power.

Minimum detectable effect, 80% power at alpha = 5e-8:
    NCP = 2 f (1-f) N beta^2,  80% power at 5e-8 needs NCP ~ 29.72
    beta_min = sqrt(29.72 / (2 f (1-f) N))
For binary traits N is the effective sample size 4/(1/n_case + 1/n_ctrl)
and beta is a log-odds, reported here as an odds ratio.

Usage:
  curl -s https://pheweb.jp/api/variant/6-100368868-G-A > bbj.json
  python3 make_table.py bbj.json SupplementaryTable_BBJ
"""

import csv
import json
import math
import sys

NCP80 = 29.717            # non-centrality for 80% power at alpha = 5e-8

src, out = sys.argv[1], (sys.argv[2] if len(sys.argv) > 2 else "SupplementaryTable")
phenos = json.load(open(src))["phenos"]

# PheWeb instances name the imputation metric differently; find whichever is used.
IMP_KEYS = ("r2", "rsq", "info", "imp_quality", "imputationInfo")
imp_key = next((k for k in IMP_KEYS
                if any(k in p for p in phenos)), None)
has_caseaf = any("case_af" in p for p in phenos)
has_cite = any(p.get("citation") for p in phenos)
print(f"imputation field: {imp_key or 'NOT PUBLISHED'}; "
      f"case/control AF: {has_caseaf}; citation: {has_cite}")


def min_effect(f, n):
    if not f or not n or f <= 0 or f >= 1:
        return None
    d = 2 * f * (1 - f) * n
    return math.sqrt(NCP80 / d) if d > 0 else None


rows = []
for p in phenos:
    f = p.get("af")
    ncase, nctrl = p.get("num_cases"), p.get("num_controls")
    ntot = p.get("num_samples")
    binary = ncase is not None and nctrl is not None
    neff = 4 / (1 / ncase + 1 / nctrl) if binary and ncase and nctrl else ntot
    mde = min_effect(f, neff)
    rows.append({
        "Category": p.get("category") or "",
        "Phenotype": p.get("phenostring") or p.get("phenocode") or "",
        "Trait type": "binary" if binary else "quantitative",
        "N cases": ncase if binary else "",
        "N controls": nctrl if binary else "",
        "N total": ntot or "",
        "Effective N": round(neff) if neff else "",
        "Effect allele freq": f if f is not None else "",
        "Allele count": round(f * 2 * ntot) if (f and ntot) else "",
        "Case allele freq": p.get("case_af", "") if has_caseaf else None,
        "Control allele freq": p.get("control_af", "") if has_caseaf else None,
        "Imputation quality": (p.get(imp_key) if imp_key and
                               p.get(imp_key) not in (None, "") else "NA"),
        "Effect (beta or logOR)": p.get("beta") if p.get("beta") is not None else "NA",
        "SE": p.get("sebeta") if p.get("sebeta") is not None else "NA",
        "P": p.get("pval") if p.get("pval") is not None else "NA",
        "Min detectable effect (80% power)":
            ("" if mde is None else
             (f"OR {math.exp(mde):.2f}" if binary else f"{mde:.3f} SD")),
        "Source": (p.get("citation") or "") if has_cite else None,
    })
    rows[-1] = {k: v for k, v in rows[-1].items() if v is not None}

rows.sort(key=lambda r: (r["P"] if isinstance(r["P"], float) else 1.0))
cols = list(rows[0].keys())

with open(out + ".tsv", "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=cols, delimiter="\t")
    w.writeheader()
    w.writerows(rows)
print(f"wrote {out}.tsv  ({len(rows)} phenotypes)")

try:
    from openpyxl import Workbook
    from openpyxl.styles import Font, Alignment
    wb = Workbook()
    ws = wb.active
    ws.title = "rs201718043 BBJ"
    ws.append(cols)
    for c in ws[1]:
        c.font = Font(bold=True)
        c.alignment = Alignment(wrap_text=True, vertical="bottom")
    for r in rows:
        ws.append([r[c] for c in cols])
    widths = {"Phenotype": 46, "Category": 14, "Source": 20,
              "Min detectable effect (80% power)": 16}
    for i, c in enumerate(cols, 1):
        ws.column_dimensions[ws.cell(1, i).column_letter].width = widths.get(c, 13)
    ws.freeze_panes = "A2"
    for row in ws.iter_rows(min_row=2, min_col=cols.index("P") + 1,
                            max_col=cols.index("P") + 1):
        for c in row:
            c.number_format = "0.00E+00"
    wb.save(out + ".xlsx")
    print(f"wrote {out}.xlsx")
except ImportError:
    print("openpyxl not installed - TSV only (pip install openpyxl for .xlsx)")
