#!/usr/bin/env python
"""Build the mobile-element library for step 11 (resources/mei_consensus.fa) from Dfam consensus sequences.

Run once, on a machine with internet access:
    python scripts/make_mei_library.py --out resources/mei_consensus.fa

Each FASTA header is  >NAME#FAMILY DFAM_ACCESSION  (FAMILY = Alu, L1, SVA or HERVK), which _11A reads to report the
family. Families not found in Dfam are listed and skipped. Consensus sequences: Dfam (https://www.dfam.org), CC0.
"""
import argparse
import json
import sys
import urllib.parse
import urllib.request

API = "https://www.dfam.org/api"
# young, still-active human elements (plus older Alu subfamilies so diverged Alus still pass 80% identity)
NAMES = {
    "Alu": ["AluYa5", "AluYb8", "AluY", "AluSx", "AluSz", "AluJb"],
    "L1": ["L1HS_5end", "L1HS_3end", "L1HS", "L1PA2_5end", "L1PA2_3end"],
    "SVA": ["SVA_A", "SVA_B", "SVA_C", "SVA_D", "SVA_E", "SVA_F"],
    "HERVK": ["HERVK-int", "LTR5_Hs"],
}


def get(url):
    with urllib.request.urlopen(url, timeout=60) as r:
        return json.loads(r.read().decode())


def accession_of(name):
    q = urllib.parse.urlencode(dict(format="summary", name_prefix=name, limit=50))
    for r in get(f"{API}/families?{q}").get("results", []):
        if r.get("name") == name:
            return r["accession"]
    return None


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--out", default="resources/mei_consensus.fa")
    a = p.parse_args()
    n, missing = 0, []
    with open(a.out, "w") as out:
        for fam, names in NAMES.items():
            for name in names:
                acc = accession_of(name)
                if not acc:
                    missing.append(name)
                    continue
                seq = (get(f"{API}/families/{acc}").get("consensus_sequence") or "").upper()
                if not seq:
                    missing.append(name)
                    continue
                out.write(f">{name}#{fam} {acc}\n")
                for i in range(0, len(seq), 80):
                    out.write(seq[i:i + 80] + "\n")
                n += 1
                print(f"{fam:6s} {name:12s} {acc} {len(seq):,} bp")
    print(f"wrote {n} consensus sequences to {a.out}")
    if missing:
        print("not found in Dfam (skipped): " + ", ".join(missing), file=sys.stderr)


if __name__ == "__main__":
    main()
