// HiRGC decoder — inverse of `Encode`. Reads the encoded container, replays
// matches against the reference, splices in literals + side-channel info, and
// writes a byte-identical FASTA copy of the original target.
//
// Authors: Dominik Prce, Ivan Cosic

#pragma once

#include <string>

#include "hirgc/fasta.h"

namespace hirgc {

struct DecodeOptions {
  bool skip_second_stage = false;
  bool verbose = false;
};

// Decode the container at `input_path` against `reference` and write the
// reconstructed FASTA to `output_path`.
void Decode(const FastaRecord& reference,
            const std::string& input_path,
            const std::string& output_path,
            const DecodeOptions& opts);

}  // namespace hirgc
