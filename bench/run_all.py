#!/usr/bin/env python3
"""End-to-end HiRGC benchmark harness.

For each (reference, target) FASTA pair under `data/`, runs:
  - our HiRGC (build/hirgc)
  - optionally, the original HiRGC (third_party/HiRGC/hirgc)

and records compression ratio, wall-clock time, and peak resident memory
for both compress + decompress. Then verifies the decompressed output is
byte-identical to the original target. Results land in
`bench/results/results.csv` and matplotlib figures in `docs/figures/`.

Memory peak is measured via `getrusage(RUSAGE_CHILDREN)` after each
sub-process exits — that's portable across Linux and macOS (Linux returns
KB, macOS returns bytes — we normalise to bytes below).

Authors: Dominik Prce, Ivan Cosic
"""
from __future__ import annotations

import argparse
import csv
import platform
import resource
import shutil
import subprocess
import sys
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
DATA = ROOT / "data"
BUILD = ROOT / "build"
BASELINE = ROOT / "third_party" / "HiRGC" / "hirgc"
RESULTS_DIR = ROOT / "bench" / "results"
FIGURES_DIR = ROOT / "docs" / "figures"


def normalise_rss_bytes(ru_maxrss: int) -> int:
  # Linux: ru_maxrss is KB. macOS: bytes. Use platform to normalise.
  if platform.system() == "Darwin":
    return ru_maxrss
  return ru_maxrss * 1024


def run_timed(cmd: list[str], cwd: Path | None = None,
              env: dict | None = None) -> tuple[float, int, int]:
  """Run `cmd`, return (wall_seconds, exit_code, peak_rss_bytes).

  Uses `/usr/bin/time -l` (macOS) or `/usr/bin/time -v` (GNU/Linux) so the
  memory measurement is per-process rather than cumulative across the
  benchmark run.
  """
  if platform.system() == "Darwin":
    timed = ["/usr/bin/time", "-l"] + cmd
  else:
    timed = ["/usr/bin/time", "-v"] + cmd
  start = time.perf_counter()
  proc = subprocess.run(timed, cwd=cwd, env=env, stdout=subprocess.DEVNULL,
                        stderr=subprocess.PIPE)
  elapsed = time.perf_counter() - start
  rss_bytes = 0
  text = proc.stderr.decode(errors="replace")
  for line in text.splitlines():
    s = line.strip()
    if platform.system() == "Darwin":
      # `XXXXXX  maximum resident set size`
      if s.endswith("maximum resident set size"):
        try:
          rss_bytes = int(s.split()[0])
        except ValueError:
          pass
    else:
      if "Maximum resident set size" in s:
        # "Maximum resident set size (kbytes): NNNN"
        try:
          rss_bytes = int(s.rsplit(":", 1)[1].strip()) * 1024
        except (ValueError, IndexError):
          pass
  return elapsed, proc.returncode, rss_bytes


def discover_pairs() -> list[tuple[str, Path, Path]]:
  pairs: list[tuple[str, Path, Path]] = []
  syn = DATA / "synthetic"
  if syn.is_dir():
    refs = sorted(syn.glob("*_ref.fa"))
    for r in refs:
      t = r.with_name(r.name.replace("_ref.fa", "_tgt.fa"))
      if t.exists():
        pairs.append((f"synthetic/{r.stem.replace('_ref','')}", r, t))

  ecoli = DATA / "ecoli"
  if ecoli.is_dir():
    files = sorted(ecoli.glob("*.fa"))
    if files:
      ref = next((f for f in files if "K12_MG1655" in f.name), files[0])
      for f in files:
        if f != ref:
          pairs.append((f"ecoli/{f.stem}_vs_{ref.stem}", ref, f))

  human = DATA / "human"
  chm13 = DATA / "chm13"
  if human.is_dir() and chm13.is_dir():
    # Cross-individual: GRCh38 chrN as reference, CHM13 chrN as target.
    # This is the canonical HiRGC evaluation — two distinct human
    # individuals with ~99.9% similarity.
    for ref in sorted(human.glob("chr*.fa")):
      tgt = chm13 / ref.name
      if tgt.exists():
        pairs.append((f"human/{ref.stem}_chm13_vs_grch38", ref, tgt))
  elif human.is_dir():
    # Fallback: self-comparison (weak test, only if CHM13 not fetched yet).
    for f in sorted(human.glob("chr*.fa")):
      pairs.append((f"human/{f.stem}_vs_self", f, f))
  return pairs


def run_ours(ref: Path, tgt: Path, out: Path) -> dict:
  enc_cmd = [str(BUILD / "hirgc"), "compress", "-r", str(ref), "-t", str(tgt),
             "-o", str(out)]
  enc_t, enc_rc, enc_rss = run_timed(enc_cmd)
  if enc_rc != 0:
    return {"compress_ok": False}
  restored = out.with_suffix(".restored.fa")
  dec_cmd = [str(BUILD / "hirgc"), "decompress", "-r", str(ref), "-i", str(out),
             "-o", str(restored)]
  dec_t, dec_rc, dec_rss = run_timed(dec_cmd)
  identical = (dec_rc == 0 and tgt.read_bytes() == restored.read_bytes())
  return {
      "compress_ok": enc_rc == 0,
      "decompress_ok": dec_rc == 0,
      "roundtrip_ok": identical,
      "compress_seconds": enc_t,
      "decompress_seconds": dec_t,
      "compress_peak_rss_bytes": enc_rss,
      "decompress_peak_rss_bytes": dec_rss,
      "compressed_bytes": out.stat().st_size if out.exists() else 0,
  }


def run_baseline(ref: Path, tgt: Path, workdir: Path) -> dict:
  """Run original yuansliu/HiRGC. Returns a dict prefixed with `orig_`.

  The original code has two macOS quirks we work around:
    1. It calls `./7za` relative to cwd, so we put a 7za shim there.
    2. Its internal sprintf buffers are too small for long absolute paths;
       it truncates and crashes. We stage refs/targets into the workdir with
       short relative names (ref.fa, tgt.fa).
  """
  import os
  import shutil
  if not BASELINE.exists():
    return {"orig_available": False}
  baseline_dir = BASELINE.parent
  de_exe = baseline_dir / "de_hirgc"
  if not de_exe.exists():
    return {"orig_available": False}

  workdir.mkdir(parents=True, exist_ok=True)
  # Stage: copy the baseline binaries + 7za shim, then copy inputs with
  # short names so the original's sprintf doesn't overflow.
  for fname in ("hirgc", "de_hirgc", "7za"):
    src = baseline_dir / fname
    dst = workdir / fname
    if not dst.exists() and src.exists():
      shutil.copy2(src, dst)
      dst.chmod(0o755)
  local_ref = workdir / "ref.fa"
  local_tgt = workdir / "tgt.fa"
  if not local_ref.exists():
    shutil.copy2(ref, local_ref)
  if not local_tgt.exists():
    shutil.copy2(tgt, local_tgt)

  env = os.environ.copy()
  env["PATH"] = f"{workdir}:{env.get('PATH', '')}"

  enc_t, enc_rc, enc_rss = run_timed(
      ["./hirgc", "-m", "file", "-r", "ref.fa", "-t", "tgt.fa"],
      cwd=workdir, env=env)
  if enc_rc != 0:
    return {"orig_available": True, "orig_compress_ok": False}

  compressed = workdir / "tgt.fa_ref_ref.fa.7z"
  if not compressed.exists():
    return {"orig_available": True, "orig_compress_ok": False}

  dec_t, dec_rc, dec_rss = run_timed(
      ["./de_hirgc", "-m", "file", "-r", "ref.fa", "-t", "tgt.fa_ref_ref.fa.7z"],
      cwd=workdir, env=env)

  # de_hirgc names the restored file `dec_<input-stem>`.
  candidates = sorted(workdir.glob("dec_*"))
  identical = bool(candidates) and candidates[0].read_bytes() == tgt.read_bytes()

  return {
      "orig_available": True,
      "orig_compress_ok": enc_rc == 0,
      "orig_decompress_ok": dec_rc == 0,
      "orig_roundtrip_ok": identical,
      "orig_compress_seconds": enc_t,
      "orig_decompress_seconds": dec_t,
      "orig_compress_peak_rss_bytes": enc_rss,
      "orig_decompress_peak_rss_bytes": dec_rss,
      "orig_compressed_bytes": compressed.stat().st_size if compressed.exists() else 0,
  }


def main() -> int:
  parser = argparse.ArgumentParser()
  parser.add_argument("--skip-baseline", action="store_true",
                      help="don't run the original HiRGC even if available")
  parser.add_argument("--limit", type=int, default=0,
                      help="if > 0, only run the first N pairs (debugging)")
  args = parser.parse_args()

  RESULTS_DIR.mkdir(parents=True, exist_ok=True)
  FIGURES_DIR.mkdir(parents=True, exist_ok=True)

  if not (BUILD / "hirgc").exists():
    print("error: build/hirgc not found; build the project first", file=sys.stderr)
    return 1

  pairs = discover_pairs()
  if args.limit:
    pairs = pairs[: args.limit]
  if not pairs:
    print("no test pairs found under data/ — run scripts/fetch_data.sh "
          "and/or scripts/gen_synthetic.py first", file=sys.stderr)
    return 1

  rows = []
  for name, ref, tgt in pairs:
    print(f"[run] {name}  (ref={ref.stat().st_size} tgt={tgt.stat().st_size})")
    out = RESULTS_DIR / (name.replace("/", "_") + ".hirgc")
    out.parent.mkdir(parents=True, exist_ok=True)
    row = {
        "case": name,
        "ref_bytes": ref.stat().st_size,
        "tgt_bytes": tgt.stat().st_size,
    }
    row.update(run_ours(ref, tgt, out))
    if not args.skip_baseline:
      bdir = RESULTS_DIR / "baseline_runs" / name.replace("/", "_")
      row.update(run_baseline(ref, tgt, bdir))
    rows.append(row)
    o_ratio = row.get("compressed_bytes", 0) / max(tgt.stat().st_size, 1)
    b_ratio = (row.get("orig_compressed_bytes", 0)
               / max(tgt.stat().st_size, 1)) if row.get("orig_available") else None
    print(f"     ours: {row.get('compress_seconds', 0):.3f}s "
          f"ratio={o_ratio:.4f} roundtrip={row.get('roundtrip_ok', False)}")
    if b_ratio is not None:
      print(f"     orig: {row.get('orig_compress_seconds', 0):.3f}s "
            f"ratio={b_ratio:.4f} roundtrip={row.get('orig_roundtrip_ok', False)}")

  csv_path = RESULTS_DIR / "results.csv"
  with csv_path.open("w", newline="") as f:
    writer = csv.DictWriter(f, fieldnames=sorted({k for r in rows for k in r}))
    writer.writeheader()
    for r in rows:
      writer.writerow(r)
  print(f"[done] wrote {csv_path}")

  try:
    plot(rows)
  except Exception as ex:  # pragma: no cover - plotting optional
    print(f"[warn] plotting skipped: {ex}", file=sys.stderr)
  return 0


def plot(rows: list[dict]) -> None:
  import matplotlib
  matplotlib.use("Agg")
  import matplotlib.pyplot as plt

  sizes = [r.get("tgt_bytes", 0) for r in rows]
  ratios = [
      r.get("compressed_bytes", 0) / max(r.get("tgt_bytes", 1), 1)
      for r in rows
  ]
  times = [r.get("compress_seconds", 0) for r in rows]

  fig, ax = plt.subplots()
  ax.set_xscale("log")
  ax.scatter(sizes, ratios)
  ax.set_xlabel("Target size (bytes)")
  ax.set_ylabel("Compression ratio (out/in)")
  ax.set_title("HiRGC compression ratio vs input size")
  ax.grid(True, which="both", ls="--", alpha=0.4)
  fig.tight_layout()
  fig.savefig(FIGURES_DIR / "ratio_vs_size.png", dpi=150)

  fig, ax = plt.subplots()
  ax.set_xscale("log")
  ax.set_yscale("log")
  ax.scatter(sizes, times)
  ax.set_xlabel("Target size (bytes)")
  ax.set_ylabel("Compression wall time (s)")
  ax.set_title("HiRGC compression time vs input size")
  ax.grid(True, which="both", ls="--", alpha=0.4)
  fig.tight_layout()
  fig.savefig(FIGURES_DIR / "time_vs_size.png", dpi=150)


if __name__ == "__main__":
  raise SystemExit(main())
