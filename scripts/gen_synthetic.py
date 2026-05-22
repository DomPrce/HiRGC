#!/usr/bin/env python3
"""Generate synthetic FASTA test cases for HiRGC benchmarking.

Produces ten (reference, target) pairs of varying sizes (10**2 .. 10**6
bases) plus a "torture" pair at 10**7 bases. Targets are derived from the
reference by applying a fixed mutation rate (substitution + insertion +
deletion) so that the resulting genome is realistically similar to the
reference — this matches what the HiRGC paper assumes.

Authors: Dominik Prce, Ivan Cosic
"""
from __future__ import annotations

import argparse
import os
import random
from pathlib import Path

ALPHABET = "ACGT"


def random_sequence(rng: random.Random, length: int) -> str:
  return "".join(rng.choices(ALPHABET, k=length))


def mutate(rng: random.Random, seq: str, rate: float) -> str:
  """Apply substitutions / insertions / deletions at the given per-base rate.

  Each base is independently subjected to one of four outcomes:
    - keep (probability 1 - rate)
    - substitution (rate/2)
    - insertion before keep (rate/4)
    - deletion (rate/4)
  """
  out: list[str] = []
  for c in seq:
    r = rng.random()
    if r < rate * 0.5:
      out.append(rng.choice([b for b in ALPHABET if b != c]))
    elif r < rate * 0.75:
      out.append(rng.choice(ALPHABET))
      out.append(c)
    elif r < rate:
      pass  # delete
    else:
      out.append(c)
  return "".join(out)


def write_fasta(path: Path, header: str, seq: str, width: int = 60) -> None:
  path.parent.mkdir(parents=True, exist_ok=True)
  with path.open("w") as f:
    f.write(f">{header}\n")
    for i in range(0, len(seq), width):
      f.write(seq[i : i + width] + "\n")


def main() -> int:
  parser = argparse.ArgumentParser()
  parser.add_argument(
      "--out", type=Path, default=Path(__file__).resolve().parent.parent /
                                    "data" / "synthetic")
  parser.add_argument("--seed", type=int, default=20260315)
  parser.add_argument(
      "--rate",
      type=float,
      default=0.01,
      help="per-base mutation rate (default 1%)")
  args = parser.parse_args()

  sizes = [
      100, 316, 1_000, 3_162, 10_000, 31_623,
      100_000, 316_228, 1_000_000, 3_162_278, 10_000_000,
  ]
  rng = random.Random(args.seed)
  args.out.mkdir(parents=True, exist_ok=True)
  for idx, size in enumerate(sizes):
    ref = random_sequence(rng, size)
    tgt = mutate(rng, ref, args.rate)
    base = f"case{idx:02d}_n{size}"
    write_fasta(args.out / f"{base}_ref.fa", f"{base}_reference len={size}", ref)
    write_fasta(args.out / f"{base}_tgt.fa",
                f"{base}_target len={len(tgt)} mutated_from={size}", tgt)
    print(f"[gen] {base}: ref={size} tgt={len(tgt)}")
  print(f"[done] wrote {len(sizes)} pairs to {args.out}")
  return 0


if __name__ == "__main__":
  raise SystemExit(main())
