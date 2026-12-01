# 9G - filter the 9F scores down to isoform / landscape outliers, with sample QC and recurrence

import argparse
import os

import pandas as pd

from sample_alias import add_alias_map_arg, parse_alias_map, resolve_all
from transcript_outliers import QC_PASS, call_outliers, load_sample_qc


def parse_args():
    p = argparse.ArgumentParser(
        description="call isoform and isoform-mix outliers from the 9F scores. n_outlier_samples only "
                    "counts samples that passed 9F's QC")
    p.add_argument("--isoform-scores", required=True, help="isoform scores from 9F")
    p.add_argument("--landscape-scores", required=True, help="isoform-mix scores from 9F")
    p.add_argument("--padj", type=float, default=0.05, help="max padj for both")
    p.add_argument("--delta", type=float, default=0.1, help="min |delta_usage| for an isoform outlier")
    p.add_argument("--tvd", type=float, default=0.1,
                   help="min TVD to the nearest other sample for an isoform-mix outlier")
    p.add_argument("--sample-qc", default=None, help="sample QC from 9F")
    p.add_argument("--isoform-outfile", required=True)
    p.add_argument("--landscape-outfile", required=True)
    p.add_argument("--isoform-alias-outfile", required=True)
    p.add_argument("--landscape-alias-outfile", required=True)
    add_alias_map_arg(p)
    return p.parse_args()


def main():
    args = parse_args()
    iso = pd.read_csv(args.isoform_scores, sep="\t")
    land = pd.read_csv(args.landscape_scores, sep="\t")

    iso_out, land_out = call_outliers(iso, land, args.padj, args.delta, args.tvd)
    # only count QC-passing samples, or one bad sample makes everything look recurrent
    qc = load_sample_qc(args.sample_qc) if args.sample_qc and os.path.isfile(args.sample_qc) else {}
    iso_out = iso_out.assign(qc=iso_out["sample"].astype(str).map(qc).fillna(QC_PASS))
    land_out = land_out.assign(qc=land_out["sample"].astype(str).map(qc).fillna(QC_PASS))
    ok_iso = iso_out[iso_out["qc"] == QC_PASS]
    ok_land = land_out[land_out["qc"] == QC_PASS]
    iso_out = iso_out.assign(n_outlier_samples=iso_out.set_index(["gene", "transcript_id"]).index.map(
        ok_iso.groupby(["gene", "transcript_id"])["sample"].nunique()).fillna(0).astype(int))
    land_out = land_out.assign(n_outlier_samples=land_out["gene"].map(
        ok_land.groupby("gene")["sample"].nunique()).fillna(0).astype(int))
    failed = sorted({s for s, q in qc.items() if q != QC_PASS})
    if failed:
        print(f"{len(failed)} sample(s) failed isoform sample QC; their calls are kept with qc=fail: "
              + ", ".join(failed))
    alias_map = parse_alias_map(args.alias_map)
    for df, path, alias_path in ((iso_out, args.isoform_outfile, args.isoform_alias_outfile),
                                 (land_out, args.landscape_outfile, args.landscape_alias_outfile)):
        os.makedirs(os.path.dirname(os.path.abspath(path)), exist_ok=True)
        df.to_csv(path, sep="\t", index=False)
        df.assign(sample=resolve_all(df["sample"].astype(str), alias_map)).to_csv(alias_path, sep="\t", index=False)
    print(f"{len(iso_out)} isoform outlier(s) in {iso_out['sample'].nunique()} sample(s) -> {args.isoform_outfile}")
    print(f"{len(land_out)} gene isoform-mix outlier(s) in {land_out['sample'].nunique()} sample(s) "
          f"-> {args.landscape_outfile}")


if __name__ == "__main__":
    main()