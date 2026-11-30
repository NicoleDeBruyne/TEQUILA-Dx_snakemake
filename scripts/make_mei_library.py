#!/usr/bin/env python
# builds resources/mei_consensus.fa for step 11 from Dfam consensus sequences. needs internet, run once:
#   python scripts/make_mei_library.py --out resources/mei_consensus.fa
# headers look like >NAME#FAMILY ACCESSION, 11A pulls the family from there. Dfam sequences are CC0
import argparse
import json
import sys
import urllib.parse
import urllib.request

API = "https://www.dfam.org/api"
# young active elements, plus some older Alus so diverged copies still hit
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
    p = argparse.ArgumentParser(description="build the MEI library for step 11 from Dfam")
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