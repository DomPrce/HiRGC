// HiRGC binary container — the intermediate file written by the encoder and
// consumed by the decoder. When the 7-zip second stage is enabled, this is
// the file that gets piped through PPMd. The format is intentionally
// "boring": length-prefixed sections of well-defined fixed-width fields so
// that PPMd's text-leaning probabilistic model sees predictable patterns.
//
// On-disk layout:
//
//   [Magic 7B "HIRGC1\0"]
//   [u32  version = 1]
//   [u32  kmer_size]
//   [u64  target_header_length]    [bytes target_header]
//   [u64  target_bases_size]       (original ACGT count, used for sanity)
//   ----- side-channel section -----
//   [u64  default_line_width]
//   [u64  num_sequence_lines]
//   [u64  num_line_overrides]      [num * (u64 line_idx, u64 width)]
//   [u64  num_lowercase_runs]      [num * (u64 start, u64 length)]
//   [u64  num_n_runs]              [num * (u64 start, u64 length)]
//   [u64  num_specials]            [num * (u64 pos, u8 char)]
//   ----- token stream section -----
//   [u64  num_tokens]
//   token: [u8 kind] [payload]
//     kind 0 (match)   : [i32 delta_from_prev_ref_pos] [u32 length]
//     kind 1 (literal) : [u32 length] [bytes literals]
//
// All multi-byte ints are little-endian.
//
// Authors: Dominik Prce, Ivan Cosic

#pragma once

#include <cstdint>
#include <string>
#include <vector>

#include "hirgc/fasta.h"

namespace hirgc {

enum class TokenKind : std::uint8_t {
  kMatch = 0,
  kLiteral = 1,
};

struct Token {
  TokenKind kind;
  // Match payload (delta from previous emitted ref position; first match
  // uses absolute position via implicit prev = 0).
  std::int32_t delta = 0;
  std::uint32_t length = 0;
  // Literal payload (only used when kind == kLiteral).
  std::string literals;
};

struct EncodedContainer {
  std::uint32_t version = 1;
  std::uint32_t kmer_size = 20;
  std::string target_header;
  std::uint64_t target_bases_size = 0;
  FastaSidechannel sidechannel;
  std::vector<Token> tokens;
};

// Write `container` to `path` in the bundled binary layout described above.
// Used for the `--no-second-stage` path; not for production output.
void WriteContainer(const std::string& path, const EncodedContainer& container);

// Read the bundled binary layout into an `EncodedContainer`.
EncodedContainer ReadContainer(const std::string& path);

// ---------------------------------------------------------------------------
// Stream-group serialisation
// ---------------------------------------------------------------------------
//
// PPMd compresses far better when each input file has a homogeneous symbol
// distribution. Following the original HiRGC paper, the production pipeline
// splits the encoded data into three files inside a single 7z archive:
//
//   meta.bin     binary: header + sidechannel + per-token (kind, length)
//   matches.txt  text:   "delta length\n" per match token (digits only)
//   literals.txt text:   concatenated literal bases (ACGT alphabet only)
//
// Each file is compressed with its own PPMd model when the archive is built
// with `-ms=off` (non-solid).
//
// `WriteStreamGroup` writes the three files into `dir`, returning their
// paths. `ReadStreamGroup` reads them back from `dir` into a container.

struct StreamGroup {
  std::string meta_path;          // meta.bin (header + token structure)
  std::string matches_path;       // matches.txt ("delta length\n" per match)
  std::string literals_path;      // literals.txt (concatenated ACGT)
  std::string sidechannel_path;   // sidechannel.txt (delta-encoded positions)
};

StreamGroup WriteStreamGroup(const std::string& dir,
                             const EncodedContainer& container);
EncodedContainer ReadStreamGroup(const std::string& dir);

}  // namespace hirgc
