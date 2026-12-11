#!/usr/bin/env python3
"""Round 3, Reviewer 2 major comment 2: losses and gains at TPM > 0 and TPM >= 1.

Reuses the contrast logic of 4_comment/scripts/reference_bias_genes.py unchanged
(reliably detected = >= 90% of runs, rarely detected = <= 10%) and only swaps the
per-run detection threshold. Writes one long table with both thresholds, pooled
(each group vs R570) and within BioProject.

    python sensitivity_tpm1_genes.py --npz N.npz --annotation A.tsv \
        --script-dir ../4_comment/scripts --outdir tables
"""

import argparse
import csv
import os
import sys


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--npz", required=True)
    ap.add_argument("--annotation", required=True)
    ap.add_argument("--script-dir", required=True)
    ap.add_argument("--outdir", required=True)
    a = ap.parse_args()
    sys.path.insert(0, os.path.abspath(a.script_dir))
    import reference_bias_genes as rb  # noqa: E402

    os.makedirs(a.outdir, exist_ok=True)
    rows = []
    for label, prefix in (("TPM > 0", "gt0"), ("TPM >= 1", "ge1")):
        def freq(self, key, _p=prefix):
            i = self.index[key]
            n = int(self.d[f"n_{i}"])
            return self.d[f"{_p}_{i}"] / n, n
        rb.Store.freq = freq
        st = rb.Store(a.npz)

        for g in rb.GROUP_ORDER:
            key = f"group:{g}"
            if key == rb.REFERENCE or not st.has(key):
                continue
            c = rb.contrast(st, rb.REFERENCE, key)
            rows.append(dict(threshold=label, scope="pooled", bioproject="all",
                             baseline=rb.REFERENCE.split(":", 1)[1], group=g,
                             n_baseline=c["ref_n"], n_group=c["grp_n"],
                             reliable_in_baseline=c["reliable_in_ref"],
                             lost=c["n_lost"], gained=c["n_gained"]))
        for proj, base, g in rb.within_project_pairs(a.annotation):
            bk, gk = f"projgroup:{proj}|{base}", f"projgroup:{proj}|{g}"
            if not (st.has(bk) and st.has(gk)):
                continue
            c = rb.contrast(st, bk, gk)
            if min(c["grp_n"], c["ref_n"]) < rb.MIN_RUNS or not c["reliable_in_ref"]:
                continue
            rows.append(dict(threshold=label, scope="within", bioproject=proj,
                             baseline=base, group=g,
                             n_baseline=c["ref_n"], n_group=c["grp_n"],
                             reliable_in_baseline=c["reliable_in_ref"],
                             lost=c["n_lost"], gained=c["n_gained"]))

    for r in rows:
        r["pct_lost_of_baseline"] = round(100 * r["lost"] / r["reliable_in_baseline"], 2)
        r["lost_to_gained"] = round(r["lost"] / r["gained"], 2) if r["gained"] else ""
    out = os.path.join(a.outdir, "SupplementaryTable35E_losses_gains_by_threshold.tsv")
    with open(out, "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]), delimiter="\t")
        w.writeheader()
        w.writerows(rows)
    for r in rows:
        print(f"{r['threshold']:8s} {r['scope']:6s} {r['bioproject']:12s} "
              f"{r['group'][:30]:30s} lost={r['lost']:6d} ({r['pct_lost_of_baseline']:5.2f}%) "
              f"gained={r['gained']:5d} ratio={r['lost_to_gained']}")


if __name__ == "__main__":
    main()
