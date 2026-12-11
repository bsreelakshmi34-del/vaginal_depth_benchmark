#!/usr/bin/env python3
"""Stand-in for VALENCIA in `-stub` runs (no VALENCIA install needed).

Reads a VALENCIA input CSV and writes `<output>.csv` in VALENCIA's output
layout (input columns, then subCST, score, CST). The call is a crude
dominant-taxon rule, not VALENCIA's nearest-centroid method: it only exists
so the downstream comparison step has something to compare.
"""

from __future__ import annotations

import argparse

import pandas as pd

RULES = {
    "Lactobacillus_crispatus": ("I-A", "I"),
    "Lactobacillus_gasseri": ("II", "II"),
    "Lactobacillus_iners": ("III-A", "III"),
    "Lactobacillus_jensenii": ("V", "V"),
}


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("-ref", "--reference", default=None, help="ignored")
    parser.add_argument("-i", "--input", required=True)
    parser.add_argument("-o", "--output", required=True)
    args = parser.parse_args()

    df = pd.read_csv(args.input)
    taxa = [c for c in df.columns if c not in ("sampleID", "read_count")]
    rel = df[taxa].div(df["read_count"], axis=0)
    top = rel.idxmax(axis=1)
    calls = [RULES.get(t, ("IV-B", "IV")) if r[t] >= 0.3 else ("IV-B", "IV")
             for t, (_, r) in zip(top, rel.iterrows())]
    df["subCST"] = [c[0] for c in calls]
    df["score"] = rel.max(axis=1).round(4)
    df["CST"] = [c[1] for c in calls]
    df.to_csv(f"{args.output}.csv", index=False)


if __name__ == "__main__":
    main()
