#!/usr/bin/env python3
"""Generate the extra comparison figures used in the seminar.

Reads `bench/results/results.csv` and writes:
  - docs/figures/ratio_comparison.png   (our ratio vs original ratio)
  - docs/figures/time_comparison.png    (our time vs original time)
  - docs/figures/ratio_vs_size.png      (size sweep)
  - docs/figures/time_vs_size.png       (size sweep)

Authors: Dominik Prce, Ivan Cosic
"""
from __future__ import annotations

import csv
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parent.parent
CSV = ROOT / "bench" / "results" / "results.csv"
OUT = ROOT / "docs" / "figures"
OUT.mkdir(parents=True, exist_ok=True)


def main() -> int:
  rows = []
  with CSV.open() as f:
    for r in csv.DictReader(f):
      try:
        r["tgt_bytes"] = int(r["tgt_bytes"])
        r["compressed_bytes"] = int(r.get("compressed_bytes") or 0)
        r["orig_compressed_bytes"] = int(r.get("orig_compressed_bytes") or 0)
        r["compress_seconds"] = float(r.get("compress_seconds") or 0)
        r["orig_compress_seconds"] = float(r.get("orig_compress_seconds") or 0)
        rows.append(r)
      except (TypeError, ValueError):
        continue

  size = [r["tgt_bytes"] for r in rows]
  ours_ratio = [r["compressed_bytes"] / max(r["tgt_bytes"], 1) for r in rows]
  orig_ratio = [r["orig_compressed_bytes"] / max(r["tgt_bytes"], 1)
                for r in rows if r.get("orig_compressed_bytes")]
  ours_time = [r["compress_seconds"] for r in rows]
  orig_time = [r["orig_compress_seconds"] for r in rows]

  # Per-category colouring.
  def colour(r):
    if r["case"].startswith("synthetic/"):
      return "tab:blue"
    if r["case"].startswith("ecoli/"):
      return "tab:orange"
    if r["case"].startswith("human/"):
      return "tab:green"
    return "tab:gray"

  colours = [colour(r) for r in rows]

  # 1) ratio vs size
  fig, ax = plt.subplots(figsize=(7, 4))
  ax.set_xscale("log")
  ax.scatter(size, ours_ratio, c=colours, label="HiRGC (ours)")
  ax.set_xlabel("Target size (bytes)")
  ax.set_ylabel("Compression ratio (compressed / target)")
  ax.set_title("Compression ratio versus input size")
  ax.grid(True, which="both", ls="--", alpha=0.4)
  fig.tight_layout()
  fig.savefig(OUT / "ratio_vs_size.png", dpi=150)

  # 2) time vs size
  fig, ax = plt.subplots(figsize=(7, 4))
  ax.set_xscale("log")
  ax.set_yscale("log")
  ax.scatter(size, ours_time, c=colours, label="HiRGC (ours)")
  ax.set_xlabel("Target size (bytes)")
  ax.set_ylabel("Compression wall time (s)")
  ax.set_title("Compression time versus input size")
  ax.grid(True, which="both", ls="--", alpha=0.4)
  fig.tight_layout()
  fig.savefig(OUT / "time_vs_size.png", dpi=150)

  # 3) ratio comparison (ours vs original) — scatter with y = x line
  fig, ax = plt.subplots(figsize=(7, 4))
  ax.set_xscale("log")
  ax.set_yscale("log")
  m = min(orig_ratio) * 0.5 if orig_ratio else 1e-3
  M = max(orig_ratio) * 2 if orig_ratio else 1.0
  pts_o = [r["orig_compressed_bytes"] / max(r["tgt_bytes"], 1) for r in rows]
  pts_u = [r["compressed_bytes"] / max(r["tgt_bytes"], 1) for r in rows]
  ax.plot([m, M], [m, M], "k--", alpha=0.4, label="equal")
  ax.plot([m, M], [2 * m, 2 * M], "r:", alpha=0.4, label="2× budget")
  ax.scatter(pts_o, pts_u, c=colours)
  ax.set_xlabel("Original HiRGC ratio")
  ax.set_ylabel("Our HiRGC ratio")
  ax.set_title("Compression ratio comparison (ours vs original)")
  ax.legend()
  ax.grid(True, which="both", ls="--", alpha=0.4)
  fig.tight_layout()
  fig.savefig(OUT / "ratio_comparison.png", dpi=150)

  # 4) time comparison
  fig, ax = plt.subplots(figsize=(7, 4))
  ax.set_xscale("log")
  ax.set_yscale("log")
  if orig_time:
    m = min(t for t in orig_time if t > 0) * 0.5
    M = max(orig_time) * 2
    ax.plot([m, M], [m, M], "k--", alpha=0.4, label="equal")
    ax.plot([m, M], [2 * m, 2 * M], "r:", alpha=0.4, label="2× budget")
  ax.scatter(orig_time, ours_time, c=colours)
  ax.set_xlabel("Original HiRGC time (s)")
  ax.set_ylabel("Our HiRGC time (s)")
  ax.set_title("Compression time comparison (ours vs original)")
  ax.legend()
  ax.grid(True, which="both", ls="--", alpha=0.4)
  fig.tight_layout()
  fig.savefig(OUT / "time_comparison.png", dpi=150)

  print(f"[done] wrote 4 figures to {OUT}")
  return 0


if __name__ == "__main__":
  raise SystemExit(main())
