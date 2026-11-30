# 2B - final variant filters (gnomAD AF, ClinVar, CADD/SpliceAI, depth, AF)

import argparse
import pandas as pd


def parse_args():
    parser = argparse.ArgumentParser(
        description="final variant filters on the 2A compiled table")
    parser.add_argument("--compiled-tsv", required=True,
        help="compiled variants from 2A")
    parser.add_argument("--outfile", required=True,
        help="filtered tsv")
    parser.add_argument("--final-gnomadAF-threshold", type=float,
        help="keep gnomAD AF <= this")
    parser.add_argument("--final-CLNSIG-filter", nargs="+",
        help="drop these CLNSIG values, e.g. Benign Likely_benign")
    parser.add_argument("--final-CADD-phred-threshold", type=int,
        help="keep CADD phred >= this (or passing SpliceAI, or no CADD score)")
    parser.add_argument("--final-SpliceAI-threshold", type=float,
        help="keep SpliceAI >= this (or passing CADD). a missing SpliceAI score doesn't pass by itself")
    parser.add_argument("--final-DP-threshold", type=int,
        help="keep DP >= this")
    parser.add_argument("--final-AF-threshold", type=float,
        help="keep AF >= this")
    parser.add_argument('--keep-CLNSIG', nargs="+",
        default=['Pathogenic', 'Likely_pathogenic', 'Pathogenic/Likely_pathogenic'],
        help="always keep these CLNSIG values, whatever the other filters say")
    return parser.parse_args()


def filter_variants(input_df, args):
    filtered_df = input_df.copy()

    if args.final_gnomadAF_threshold:
        if 'gnomAD_AF' not in filtered_df.columns:
            print("\nWARNING: gnomAD_AF column not found in DataFrame. Skipping filter.")
        else:
            gnomad_num = pd.to_numeric(filtered_df['gnomAD_AF'], errors='coerce')
            filtered_df = filtered_df[
                (gnomad_num <= args.final_gnomadAF_threshold) | filtered_df['gnomAD_AF'].isin(['.', 'fail'])
            ]

    if args.final_CLNSIG_filter:
        if 'CLNSIG' not in filtered_df.columns:
            print("\nWARNING: CLNSIG column not found in DataFrame. Skipping filter.")
        else:
            filtered_df = filtered_df[~filtered_df['CLNSIG'].isin(args.final_CLNSIG_filter)]

    # passing either score is enough. no CADD score = keep it, better safe than sorry
    if args.final_CADD_phred_threshold or args.final_SpliceAI_threshold:
        cadd_missing = pd.Series(False, index=filtered_df.index)
        cadd_high = pd.Series(False, index=filtered_df.index)
        spliceai_high = pd.Series(False, index=filtered_df.index)

        if args.final_CADD_phred_threshold:
            if 'CADD_PHRED' not in filtered_df.columns:
                print("\nWARNING: CADD_PHRED column not found in DataFrame. Skipping CADD phred filter.")
            else:
                cadd_num = pd.to_numeric(filtered_df['CADD_PHRED'], errors='coerce')
                cadd_missing = filtered_df['CADD_PHRED'].isin(['.', 'fail']) | cadd_num.isna()
                cadd_high = cadd_num >= args.final_CADD_phred_threshold

        if args.final_SpliceAI_threshold:
            if 'SpliceAI' not in filtered_df.columns:
                print("\nWARNING: SpliceAI column not found in DataFrame. Skipping SpliceAI filter.")
            else:
                thr = args.final_SpliceAI_threshold
                def _spliceai_score(x):
                    if x in ('.', 'fail', '', None):
                        return float('nan')
                    vals = [pd.to_numeric(s, errors='coerce') for s in str(x).split('|')[2:6]]
                    vals = [v for v in vals if pd.notna(v)]
                    return max(vals) if vals else float('nan')
                spliceai_num = filtered_df['SpliceAI'].apply(_spliceai_score)
                spliceai_high = spliceai_num >= thr

        if args.final_CADD_phred_threshold and args.final_SpliceAI_threshold:
            keep_mask = cadd_missing | cadd_high | spliceai_high
        elif args.final_CADD_phred_threshold:
            keep_mask = cadd_missing | cadd_high
        else:
            keep_mask = spliceai_high

        filtered_df = filtered_df[keep_mask]

    # depth / allele fraction come from the sample FORMAT fields
    if args.final_DP_threshold:
        if 'format' not in filtered_df.columns or 'value' not in filtered_df.columns:
            print("\nWARNING: format or value column not found in DataFrame. Skipping filter.")
        else:
            def _dp_ok(row):
                fmt = row['format'].split(':')
                if 'DP' not in fmt:
                    return True
                val = row['value'].split(':')[fmt.index('DP')]
                dp = pd.to_numeric(val, errors='coerce')
                return pd.isna(dp) or dp >= args.final_DP_threshold
            filtered_df = filtered_df[filtered_df.apply(_dp_ok, axis=1)]

    if args.final_AF_threshold:
        if 'format' not in filtered_df.columns or 'value' not in filtered_df.columns:
            print("\nWARNING: format or value column not found in DataFrame. Skipping filter.")
        else:
            def _af_ok(row):
                fmt = row['format'].split(':')
                vals = row['value'].split(':')
                for tag in ('AF', 'VAF'):
                    if tag in fmt:
                        v = pd.to_numeric(vals[fmt.index(tag)], errors='coerce')
                        if not (pd.isna(v) or v >= args.final_AF_threshold):
                            return False
                return True
            filtered_df = filtered_df[filtered_df.apply(_af_ok, axis=1)]

    # whitelisted ClinVar classes get added back at the end, even if hidden inside a
    # 'conflicting classifications' entry
    def extract_CLNSIG_from_CLNSIGCONF(CLNSIG):
        if pd.isna(CLNSIG):
            return []
        if CLNSIG.startswith("Conflicting_classifications_of_pathogenicity:"):
            return [t.strip() for t in [x.split("(")[0] for x in CLNSIG.split(":", 1)[1].split("|")] if t.strip()]
        return [CLNSIG]

    if args.keep_CLNSIG:
        if 'CLNSIG' not in filtered_df.columns:
            print("\nWARNING: CLNSIG column not found in DataFrame. Skipping filter.")
        else:
            keep_set = set(args.keep_CLNSIG)
            keep_mask = input_df['CLNSIG'].apply(
                lambda x: any(term in keep_set for term in extract_CLNSIG_from_CLNSIGCONF(x))
            )
            keep_df = input_df[keep_mask].copy()
            filtered_df = pd.concat([filtered_df, keep_df]).drop_duplicates()

    return filtered_df


def main():

    print("2B: filtering variants")

    args = parse_args()

    df = pd.read_csv(args.compiled_tsv, sep='\t', dtype=str)

    if (args.final_gnomadAF_threshold or args.final_CLNSIG_filter or
            args.final_CADD_phred_threshold or args.final_SpliceAI_threshold or
            args.final_DP_threshold or args.final_AF_threshold):
        filtered_df = filter_variants(df, args)
    else:
        print("\nNo final filter thresholds configured. Writing input through unfiltered.")
        filtered_df = df

    filtered_df.to_csv(args.outfile, sep='\t', index=False)
    print(f"\nFiltered results written to: {args.outfile}")


if __name__ == '__main__':
    main()