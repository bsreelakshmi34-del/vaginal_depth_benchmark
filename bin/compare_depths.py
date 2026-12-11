#!/usr/bin/env python3
"""Compare subsampled vaginal metagenome profiles with the full-depth profile.

For every sample, each subsample (depth x seed) is compared with the
full-depth profile of the same sample:

* ``cst_agree`` / ``subcst_agree``: VALENCIA CST / sub-CST equal to full depth
* ``bray_curtis``: Bray-Curtis dissimilarity of species relative abundances
* ``species_recall``: fraction of species present at full depth (relative
  abundance >= ``--min-abundance``) that are detected (> 0 reads) in the
  subsample
* ``lactobacillus_error``: Lactobacillus relative abundance in the subsample
  minus that at full depth (``lactobacillus_abs_error`` is its absolute value)

Human reads left after host removal (``Homo sapiens``) are dropped from every
profile first (``--exclude``), so abundances are of the microbial community.

Profile IDs must look like ``<sample>__<depth>__s<seed>``, where depth is an
integer number of read pairs or ``full`` (e.g. ``HV01__50000__s2``,
``HV01__full__s0``). The ID is taken from the Bracken file name (the part
before ``.bracken``) and from the ``sampleID`` column of the VALENCIA output.

Outputs (in ``--outdir``):

* ``depth_comparison.csv``: tidy table, one row per sample x depth x seed
* ``depth_summary.csv``: per-depth summary across samples and seeds
* ``full_depth_profiles.csv``: per-sample full-depth CST and Lactobacillus
* ``metrics_vs_depth.png`` / ``.pdf``: the four metrics against depth
* ``cst_agreement_heatmap.png``: CST agreement per sample and depth
* ``host_fraction.png``: host read fraction per sample (with ``--host-stats``)
"""

from __future__ import annotations

import argparse
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ID_PATTERN = re.compile(r"^(?P<sample>.+)__(?P<depth>full|\d+)__s(?P<seed>\d+)$")

# Reference palette (validated categorical slot 1 + neutral inks).
BLUE = "#257de0"
INK = "#191919"
INK_2 = "#666666"
GRID = "#e5e5e5"

TIDY_COLUMNS = [
    "sample",
    "depth",
    "seed",
    "species_reads_sub",
    "species_reads_full",
    "cst_full",
    "cst_sub",
    "cst_agree",
    "subcst_full",
    "subcst_sub",
    "subcst_agree",
    "bray_curtis",
    "n_species_full",
    "n_species_sub",
    "species_recall",
    "lactobacillus_full",
    "lactobacillus_sub",
    "lactobacillus_error",
    "lactobacillus_abs_error",
]


def parse_profile_id(profile_id: str) -> tuple[str, str, int]:
    """Split '<sample>__<depth>__s<seed>' into (sample, depth, seed)."""
    match = ID_PATTERN.match(profile_id)
    if not match:
        raise ValueError(
            f"profile ID {profile_id!r} does not match '<sample>__<depth>__s<seed>'"
        )
    return match["sample"], match["depth"], int(match["seed"])


def profile_id_from_path(path: Path) -> str:
    name = path.name
    idx = name.find(".bracken")
    return name[:idx] if idx > 0 else path.stem


DEFAULT_EXCLUDE = ("Homo sapiens",)


def read_bracken_counts(path: Path, exclude: tuple[str, ...] | list[str] = DEFAULT_EXCLUDE) -> pd.Series:
    """Species -> estimated reads from a Bracken output table (may be empty).

    Species in ``exclude`` (by default human reads left after host removal)
    are dropped, so relative abundances are of the microbial community.
    """
    df = pd.read_csv(path, sep="\t")
    if df.empty:
        return pd.Series(dtype=float)
    if "taxonomy_lvl" in df.columns:
        df = df[df["taxonomy_lvl"].astype(str).str.strip() == "S"]
    counts = df.groupby(df["name"].astype(str).str.strip())["new_est_reads"].sum()
    counts = counts.drop(labels=[name for name in exclude if name in counts.index])
    return counts.astype(float)


def relative_abundance(counts: pd.Series) -> pd.Series:
    total = counts.sum()
    if total <= 0:
        return counts.astype(float) * 0.0
    return counts / total


def bray_curtis(a: pd.Series, b: pd.Series) -> float:
    """Bray-Curtis dissimilarity between two abundance vectors (union of taxa)."""
    idx = a.index.union(b.index)
    x = a.reindex(idx, fill_value=0.0).to_numpy(dtype=float)
    y = b.reindex(idx, fill_value=0.0).to_numpy(dtype=float)
    denom = (x + y).sum()
    if denom <= 0:
        return float("nan")
    return float(np.abs(x - y).sum() / denom)


def species_recall(full: pd.Series, sub: pd.Series, min_abundance: float) -> float:
    """Share of full-depth species (rel. ab. >= min_abundance) seen in the subsample."""
    present = full[full >= min_abundance].index
    present = present[(full[present] > 0).to_numpy()]
    if len(present) == 0:
        return float("nan")
    detected = sub.reindex(present, fill_value=0.0) > 0
    return float(detected.mean())


def lactobacillus_abundance(rel: pd.Series, pattern: re.Pattern[str]) -> float:
    if rel.empty:
        return float("nan")
    mask = [bool(pattern.search(name)) for name in rel.index]
    return float(rel[mask].sum())


def read_valencia(path: Path) -> pd.DataFrame:
    """Return VALENCIA calls indexed by sampleID with columns CST, subCST, score."""
    df = pd.read_csv(path)
    if "sampleID" not in df.columns or "CST" not in df.columns:
        raise ValueError(f"{path}: VALENCIA output needs 'sampleID' and 'CST' columns")
    keep = [c for c in ("CST", "subCST", "score") if c in df.columns]
    out = df.set_index(df["sampleID"].astype(str))[keep]
    if "subCST" not in out.columns:
        out["subCST"] = np.nan
    return out


def read_host_stats(paths: list[Path]) -> pd.DataFrame:
    frames = [pd.read_csv(p, sep="\t") for p in paths]
    if not frames:
        return pd.DataFrame()
    df = pd.concat(frames, ignore_index=True)
    if "sample" not in df.columns:
        raise ValueError("host stats tables need a 'sample' column")
    return df.drop_duplicates("sample").set_index("sample")


def _agree(a, b) -> float:
    if pd.isna(a) or pd.isna(b):
        return float("nan")
    return float(str(a) == str(b))


def compare(
    profiles: dict[str, pd.Series],
    valencia: pd.DataFrame | None,
    min_abundance: float = 0.001,
    lacto_regex: str = r"^Lactobacillus\b",
) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Compare every subsample with its full-depth profile.

    ``profiles`` maps profile ID -> species read counts.
    Returns (tidy comparison table, full-depth table).
    """
    pattern = re.compile(lacto_regex)
    parsed = {pid: parse_profile_id(pid) for pid in profiles}
    full_ids = {s: pid for pid, (s, d, _) in parsed.items() if d == "full"}

    def calls(pid: str) -> tuple[object, object]:
        if valencia is None or pid not in valencia.index:
            return np.nan, np.nan
        row = valencia.loc[pid]
        return row["CST"], row["subCST"]

    full_rows = []
    for sample, pid in sorted(full_ids.items()):
        counts = profiles[pid]
        rel = relative_abundance(counts)
        cst, subcst = calls(pid)
        full_rows.append(
            {
                "sample": sample,
                "species_reads": float(counts.sum()),
                "cst": cst,
                "subcst": subcst,
                "n_species": int((rel >= min_abundance).sum()) if not rel.empty else 0,
                "lactobacillus": lactobacillus_abundance(rel, pattern),
            }
        )

    rows = []
    for pid, (sample, depth, seed) in sorted(
        parsed.items(), key=lambda kv: (kv[1][0], kv[1][1] == "full", _depth_key(kv[1][1]), kv[1][2])
    ):
        if depth == "full":
            continue
        if sample not in full_ids:
            print(f"WARNING: no full-depth profile for sample {sample!r}; skipping {pid}",
                  file=sys.stderr)
            continue
        full_pid = full_ids[sample]
        full_counts, sub_counts = profiles[full_pid], profiles[pid]
        full_rel, sub_rel = relative_abundance(full_counts), relative_abundance(sub_counts)
        cst_full, subcst_full = calls(full_pid)
        cst_sub, subcst_sub = calls(pid)
        lacto_full = lactobacillus_abundance(full_rel, pattern)
        lacto_sub = lactobacillus_abundance(sub_rel, pattern)
        lacto_err = lacto_sub - lacto_full
        rows.append(
            {
                "sample": sample,
                "depth": int(depth),
                "seed": seed,
                "species_reads_sub": float(sub_counts.sum()),
                "species_reads_full": float(full_counts.sum()),
                "cst_full": cst_full,
                "cst_sub": cst_sub,
                "cst_agree": _agree(cst_full, cst_sub),
                "subcst_full": subcst_full,
                "subcst_sub": subcst_sub,
                "subcst_agree": _agree(subcst_full, subcst_sub),
                "bray_curtis": bray_curtis(full_rel, sub_rel),
                "n_species_full": int((full_rel >= min_abundance).sum()) if not full_rel.empty else 0,
                "n_species_sub": int((sub_rel >= min_abundance).sum()) if not sub_rel.empty else 0,
                "species_recall": species_recall(full_rel, sub_rel, min_abundance),
                "lactobacillus_full": lacto_full,
                "lactobacillus_sub": lacto_sub,
                "lactobacillus_error": lacto_err,
                "lactobacillus_abs_error": abs(lacto_err) if not np.isnan(lacto_err) else np.nan,
            }
        )
    tidy = pd.DataFrame(rows, columns=TIDY_COLUMNS)
    full = pd.DataFrame(
        full_rows, columns=["sample", "species_reads", "cst", "subcst", "n_species", "lactobacillus"]
    )
    return tidy, full


def _depth_key(depth: str) -> int:
    return -1 if depth == "full" else int(depth)


def summarise(tidy: pd.DataFrame) -> pd.DataFrame:
    """Per-depth means, SDs and counts across samples and seeds."""
    metrics = ["cst_agree", "subcst_agree", "bray_curtis", "species_recall",
               "lactobacillus_error", "lactobacillus_abs_error"]
    if tidy.empty:
        cols = ["depth", "n_samples", "n_subsamples"]
        for m in metrics:
            cols += [f"{m}_mean", f"{m}_sd"]
        return pd.DataFrame(columns=cols)
    grouped = tidy.groupby("depth")
    out = pd.DataFrame(
        {
            "n_samples": grouped["sample"].nunique(),
            "n_subsamples": grouped.size(),
        }
    )
    for m in metrics:
        values = tidy[m].astype(float)
        out[f"{m}_mean"] = values.groupby(tidy["depth"]).mean()
        out[f"{m}_sd"] = values.groupby(tidy["depth"]).std()
    return out.reset_index().sort_values("depth")


def _depth_label(depth: int) -> str:
    if depth >= 1_000_000 and depth % 1_000_000 == 0:
        return f"{depth // 1_000_000}M"
    if depth >= 1_000 and depth % 1_000 == 0:
        return f"{depth // 1_000}k"
    return str(depth)


def _style_axis(ax, depths: list[int]) -> None:
    ax.set_xscale("log")
    ax.set_xticks(depths)
    ax.set_xticklabels([_depth_label(d) for d in depths])
    ax.minorticks_off()
    ax.grid(axis="y", color=GRID, linewidth=0.8)
    ax.set_axisbelow(True)
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)
    for side in ("left", "bottom"):
        ax.spines[side].set_color(INK_2)
    ax.tick_params(colors=INK_2, labelsize=9)
    ax.xaxis.label.set_color(INK_2)
    ax.yaxis.label.set_color(INK_2)


def plot_metrics(tidy: pd.DataFrame, outdir: Path) -> list[Path]:
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    written: list[Path] = []
    if tidy.empty:
        return written
    depths = sorted(tidy["depth"].unique().tolist())
    panels = [
        ("cst_agree", "CST agreement with full depth", "Share of subsamples", (0, 1.05)),
        ("bray_curtis", "Bray–Curtis dissimilarity to full depth", "Bray–Curtis", (0, None)),
        ("species_recall", "Species recall vs full depth", "Recall", (0, 1.05)),
        ("lactobacillus_error", "Lactobacillus abundance error", "Subsample − full", (None, None)),
    ]
    fig, axes = plt.subplots(2, 2, figsize=(10, 7.5), constrained_layout=True)
    rng = np.random.default_rng(0)
    for ax, (col, title, ylabel, ylim) in zip(axes.flat, panels):
        data = tidy[["depth", col]].dropna()
        if col == "lactobacillus_error":
            ax.axhline(0, color=INK_2, linewidth=0.8)
        if not data.empty:
            # Individual subsamples: small grey points, jittered in log space.
            jitter = 10 ** rng.uniform(-0.04, 0.04, len(data))
            ax.scatter(data["depth"] * jitter, data[col], s=10, color="#9c9c9c",
                       alpha=0.6, linewidths=0, zorder=2)
            stats = data.groupby("depth")[col].agg(["mean", "std"]).reset_index()
            ax.fill_between(stats["depth"], stats["mean"] - stats["std"].fillna(0),
                            stats["mean"] + stats["std"].fillna(0), color=BLUE, alpha=0.15,
                            linewidth=0, zorder=1)
            ax.plot(stats["depth"], stats["mean"], color=BLUE, linewidth=2, marker="o",
                    markersize=5, markeredgecolor="white", markeredgewidth=1, zorder=3)
        _style_axis(ax, depths)
        ax.set_title(title, loc="left", fontsize=11, color=INK)
        ax.set_ylabel(ylabel)
        ax.set_xlabel("Microbial read pairs (subsample depth)")
        if ylim != (None, None):
            ax.set_ylim(*ylim)
    n_samples = tidy["sample"].nunique()
    fig.suptitle(
        f"Effect of sequencing depth ({n_samples} samples; line = mean, band = ±1 SD, "
        "points = individual subsamples)",
        fontsize=10, color=INK_2, x=0.01, ha="left",
    )
    for ext in ("png", "pdf"):
        path = outdir / f"metrics_vs_depth.{ext}"
        fig.savefig(path, dpi=200)
        written.append(path)
    plt.close(fig)

    # CST agreement per sample and depth (share of seeds agreeing).
    agree = tidy.pivot_table(index="sample", columns="depth", values="cst_agree", aggfunc="mean")
    if not agree.empty:
        height = max(2.5, 0.3 * len(agree) + 1.5)
        fig, ax = plt.subplots(figsize=(1.0 * len(agree.columns) + 3, height),
                               constrained_layout=True)
        im = ax.imshow(agree.to_numpy(dtype=float), aspect="auto", cmap="Blues",
                       vmin=0, vmax=1, interpolation="nearest")
        ax.set_xticks(range(len(agree.columns)))
        ax.set_xticklabels([_depth_label(int(d)) for d in agree.columns])
        ax.set_yticks(range(len(agree.index)))
        ax.set_yticklabels(agree.index, fontsize=8)
        ax.set_xlabel("Microbial read pairs (subsample depth)", color=INK_2)
        ax.set_title("CST agreement with full depth (share of seeds)", loc="left",
                     fontsize=11, color=INK)
        ax.tick_params(colors=INK_2, labelsize=8, length=0)
        for spine in ax.spines.values():
            spine.set_visible(False)
        # White gaps between cells and the value in each cell.
        ax.set_xticks(np.arange(-0.5, len(agree.columns), 1), minor=True)
        ax.set_yticks(np.arange(-0.5, len(agree.index), 1), minor=True)
        ax.grid(which="minor", color="white", linewidth=2)
        ax.tick_params(which="minor", length=0)
        for (i, j), value in np.ndenumerate(agree.to_numpy(dtype=float)):
            if np.isnan(value):
                continue
            ax.text(j, i, f"{value:.2f}", ha="center", va="center", fontsize=7,
                    color="white" if value > 0.6 else INK)
        cbar = fig.colorbar(im, ax=ax, fraction=0.05)
        cbar.outline.set_visible(False)
        cbar.ax.tick_params(colors=INK_2, labelsize=8)
        path = outdir / "cst_agreement_heatmap.png"
        fig.savefig(path, dpi=200)
        written.append(path)
        plt.close(fig)
    return written


def plot_host_fraction(host: pd.DataFrame, outdir: Path) -> Path | None:
    if host.empty or "host_fraction" not in host.columns:
        return None
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    data = host["host_fraction"].astype(float).sort_values()
    fig, ax = plt.subplots(figsize=(7, max(2.5, 0.28 * len(data) + 1.2)), constrained_layout=True)
    ax.barh(range(len(data)), data.to_numpy(), color=BLUE, height=0.7)
    ax.set_yticks(range(len(data)))
    ax.set_yticklabels(data.index, fontsize=8)
    ax.set_xlim(0, 1)
    ax.set_xlabel("Host read fraction (after QC)", color=INK_2)
    ax.set_title("Host (human) read fraction per sample", loc="left", fontsize=11, color=INK)
    ax.grid(axis="x", color=GRID, linewidth=0.8)
    ax.set_axisbelow(True)
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)
    ax.tick_params(colors=INK_2, labelsize=8)
    path = outdir / "host_fraction.png"
    fig.savefig(path, dpi=200)
    plt.close(fig)
    return path


def parse_args(argv: list[str] | None = None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Compare subsampled Bracken/VALENCIA profiles with full depth.",
    )
    parser.add_argument("-b", "--bracken", nargs="+", required=True, type=Path,
                        help="Bracken output files named <sample>__<depth>__s<seed>.bracken*")
    parser.add_argument("-v", "--valencia", type=Path, default=None,
                        help="VALENCIA output CSV (sampleID, ..., subCST, score, CST).")
    parser.add_argument("--host-stats", nargs="*", type=Path, default=[],
                        help="Per-sample host stats TSVs (columns: sample, ..., host_fraction).")
    parser.add_argument("-o", "--outdir", type=Path, default=Path("."),
                        help="Output directory (default: current directory).")
    parser.add_argument("--min-abundance", type=float, default=0.001,
                        help="Relative abundance at full depth for a species to count as "
                             "present when computing recall (default 0.001 = 0.1%%).")
    parser.add_argument("--lacto-regex", default=r"^Lactobacillus\b",
                        help="Regex on species names counted as Lactobacillus "
                             "(default: genus Lactobacillus sensu stricto).")
    parser.add_argument("--exclude", default=",".join(DEFAULT_EXCLUDE),
                        help="Comma-separated species names to drop from every profile "
                             "(default: 'Homo sapiens'). Pass '' to keep everything.")
    parser.add_argument("--no-plots", action="store_true", help="Skip the figures.")
    return parser.parse_args(argv)


def main(argv: list[str] | None = None) -> int:
    args = parse_args(argv)
    args.outdir.mkdir(parents=True, exist_ok=True)

    exclude = [name.strip() for name in args.exclude.split(",") if name.strip()]
    profiles: dict[str, pd.Series] = {}
    for path in args.bracken:
        pid = profile_id_from_path(path)
        if pid in profiles:
            raise SystemExit(f"duplicate profile ID {pid!r} ({path})")
        profiles[pid] = read_bracken_counts(path, exclude)

    valencia = read_valencia(args.valencia) if args.valencia else None
    tidy, full = compare(profiles, valencia, args.min_abundance, args.lacto_regex)

    host = read_host_stats(args.host_stats) if args.host_stats else pd.DataFrame()
    if not host.empty:
        extra = [c for c in ("host_fraction", "read_pairs_microbial") if c in host.columns]
        tidy = tidy.merge(host[extra], left_on="sample", right_index=True, how="left")
        full = full.merge(host, left_on="sample", right_index=True, how="left")
        host.reset_index().to_csv(args.outdir / "host_stats.csv", index=False)

    tidy.to_csv(args.outdir / "depth_comparison.csv", index=False)
    summarise(tidy).to_csv(args.outdir / "depth_summary.csv", index=False)
    full.to_csv(args.outdir / "full_depth_profiles.csv", index=False)

    if not args.no_plots:
        plot_metrics(tidy, args.outdir)
        plot_host_fraction(host, args.outdir)

    print(f"Compared {len(tidy)} subsamples from {tidy['sample'].nunique()} samples; "
          f"results in {args.outdir}", file=sys.stderr)
    return 0


if __name__ == "__main__":
    sys.exit(main())
