#!/usr/bin/env python3
"""Round 3, Reviewer 2 major comment 5: sample-selection table for the worked example.

Builds Supplementary Table 36 from the design audit written by
02_select_samples.py (one row per candidate BioProject). Part A is the stage-wise
selection funnel; part B is the per-BioProject decision with its reason.

    python build_worked_example_selection_table.py --audit design_audit.tsv --outdir tables
"""

import argparse
import csv
import os
import re

STAGES = [
    ("1. Leaf runs annotated water deficit (PECO:0007404) or control (PECO:0001062)",
     lambda r: r["raw"] > 0, "raw", "raw"),
    ("2. Runs passing run-level quality control",
     lambda r: r["pass"] > 0, "pass", "pass"),
    ("3. BioProjects with quality-passing runs in both groups",
     lambda r: r["d_pass"] > 0 and r["c_pass"] > 0, "pass", "lib"),
    ("4. At least three libraries per group (runs collapsed to sequencing libraries)",
     lambda r: r["d_lib"] >= 3 and r["c_lib"] >= 3, "pass", "lib"),
    ("5. Genotype not confounded with treatment (final selection)",
     lambda r: r["decision"] == "included", "pass", "lib"),
]


def plain_reason(r, original):
    """Reader-facing reason built from the counts, in the manuscript's wording."""
    d, c = r["d_lib"], r["c_lib"]
    if r["decision"] == "included":
        g = int(r["n_genotypes"] or 0)
        geno = "one genotype" if g == 1 else f"{g} genotypes, each present in both groups"
        return f"Included: {d} water-deficit and {c} control libraries; {geno}."
    if r["d_pass"] == 0 and r["c_pass"] == 0:
        return "Removed at run-level quality control: no run passes."
    if r["d_pass"] == 0 or r["c_pass"] == 0:
        grp, n = ("control", c) if r["d_pass"] == 0 else ("water-deficit", d)
        missing = "water-deficit" if r["d_pass"] == 0 else "control"
        if (r["d_raw"] if r["d_pass"] == 0 else r["c_raw"]) == 0:
            return f"Removed: contains only {grp} runs ({n} {'library' if n == 1 else 'libraries'}); no {missing} group."
        return f"Removed: no {missing} run passes quality control; only {n} {grp} libraries remain."
    if d < 3 or c < 3:
        txt = f"Removed: fewer than three libraries in a group ({d} water deficit, {c} control)."
        if r["lane_split"] == "yes":
            txt += (f" The {r['pass']} quality-passing runs are lane splits of {d + c} libraries,"
                    " each deposited under two Experiment accessions.")
        return txt
    m = re.search(r"\(([^)]*)\)", original)
    detail = ""
    if m:
        detail = re.sub(r"(\d+)d/(\d+)c", r"\1 water deficit, \2 control", m.group(1))
        detail = f" Runs per genotype: {detail}."
    return "Removed: no genotype occurs in both groups, so genotype is confounded with treatment." + detail


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--audit", required=True)
    ap.add_argument("--outdir", required=True)
    a = ap.parse_args()
    os.makedirs(a.outdir, exist_ok=True)

    rows = []
    with open(a.audit, newline="", encoding="utf-8") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            i = lambda k: int(r[k] or 0)  # noqa: E731
            rows.append(dict(
                bioproject=r["bioproject"], decision=r["decision"], reason=r["reason"],
                raw=i("n_drought_raw") + i("n_control_raw"),
                d_raw=i("n_drought_raw"), c_raw=i("n_control_raw"),
                pass_=None, d_pass=i("n_drought_pass"), c_pass=i("n_control_pass"),
                d_lib=i("n_drought_lib"), c_lib=i("n_control_lib"),
                lane_split=r["lane_split"], n_genotypes=r["n_genotypes"],
                genotype_aliased=r["genotype_aliased"]))
    for r in rows:
        r["pass"] = r["d_pass"] + r["c_pass"]
        r["lib"] = r["d_lib"] + r["c_lib"]
    for r in rows:  # first stage the BioProject fails, numbered as in part A
        failed = [n for n, (_, keep, _, _) in enumerate(STAGES, 1) if not keep(r)]
        r["status"] = f"removed at stage {failed[0]}" if failed else "included"

    funnel, removed_so_far = [], set()
    for label, keep, run_col, lib_col in STAGES:
        kept = [r for r in rows if keep(r) and r["bioproject"] not in removed_so_far]
        dropped = sorted(r["bioproject"] for r in rows
                         if r["bioproject"] not in removed_so_far and not keep(r))
        removed_so_far.update(dropped)
        funnel.append({
            "stage": label,
            "bioprojects": len(kept),
            "runs": sum(r[run_col] for r in kept),
            "libraries_water_deficit": sum(r["d_lib"] for r in kept) if lib_col == "lib" else "",
            "libraries_control": sum(r["c_lib"] for r in kept) if lib_col == "lib" else "",
            "bioprojects_removed_at_this_stage": ",".join(dropped),
        })

    out_a = os.path.join(a.outdir, "SupplementaryTable36A_selection_stages.tsv")
    with open(out_a, "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(funnel[0]), delimiter="\t")
        w.writeheader()
        w.writerows(funnel)

    fields_b = ["bioproject", "runs_water_deficit", "runs_control",
                "qc_pass_runs_water_deficit", "qc_pass_runs_control",
                "libraries_water_deficit", "libraries_control", "lane_split_runs",
                "n_genotypes", "genotype_confounded_with_treatment", "decision", "reason"]
    out_b = os.path.join(a.outdir, "SupplementaryTable36B_bioproject_decisions.tsv")
    with open(out_b, "w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(fields_b)
        for r in sorted(rows, key=lambda r: (r["status"], r["bioproject"])):
            w.writerow([r["bioproject"], r["d_raw"], r["c_raw"], r["d_pass"], r["c_pass"],
                        r["d_lib"], r["c_lib"], r["lane_split"], r["n_genotypes"],
                        r["genotype_aliased"] or "", r["status"], plain_reason(r, r["reason"])])

    for f in funnel:
        print(f"{f['bioprojects']:3d} BP {f['runs']:4d} runs "
              f"libs {f['libraries_water_deficit']}/{f['libraries_control']}  {f['stage']}"
              f"  removed: {f['bioprojects_removed_at_this_stage']}")


if __name__ == "__main__":
    main()
