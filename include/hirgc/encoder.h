// HiRGC encoder — greedy longest-match against a reference k-mer index,
// followed by an optional 7-zip PPMd second stage.
//
// See `docs/seminar.pdf` §3 for the algorithm. The encoder produces a single
// container file at `output_path` that bundles four parallel streams
// (matches, literals, side-channel meta, header) — either as a plain
// concatenated archive or as a 7z file when the second stage is enabled.
//
// Authors: Dominik Prce, Ivan Cosic

#pragma once

#include <cstdint>
#include <string>

#include "hirgc/fasta.h"

namespace hirgc {

struct EncodeOptions {
  std::uint32_t kmer_size = 20;
  std::uint32_t hash_capacity_bits = 0;  // 0 = auto
  bool skip_second_stage = false;
  bool verbose = false;
};

// Encode `target` against `reference` into `output_path`. Throws on I/O or
// algorithmic errors. Output is byte-stable for a given input pair.
void Encode(const FastaRecord& reference,
            const FastaRecord& target,
            const std::string& output_path,
            const EncodeOptions& opts);

}  // namespace hirgc
