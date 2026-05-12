// HiRGC — FASTA reader/writer.
//
// HiRGC compresses only the four ACGT bases against a reference. Everything
// else in a FASTA file (the header, line wrapping, upper/lower case, runs of
// `N`, and IUPAC ambiguity codes such as `R`, `Y`, `S`, ...) must still be
// preserved so that decompression yields a byte-identical copy.
//
// `FastaRecord` stores the original file in a decomposed form:
//   - `header`     : the `>` line (without the leading `>`, without newline)
//   - `bases`      : the ACGT bases only, upper-cased, in a single contiguous
//                    string (this is what feeds the k-mer index / encoder)
//   - side-channel information (line lengths, case map, N stretches, special
//                    character positions) is captured in `FastaSidechannel`
//
// Authors: Dominik Prce, Ivan Cosic

#pragma once

#include <cstdint>
#include <iosfwd>
#include <string>
#include <vector>

namespace hirgc {

// One run of lowercase bases recorded as [start, end) over the upper-case
// `bases` string. Decoder lowercases those positions on the way out.
struct LowercaseRun {
  std::size_t start;
  std::size_t length;
};

// One run of `N` characters in the original file, recorded by position in the
// reconstructed output (i.e. after the bases and any non-ACGT special
// characters are re-inserted). Stored separately to give the second-stage
// PPMd compressor a homogeneous stream.
struct NRun {
  std::size_t start;
  std::size_t length;
};

// One non-ACGT/N character (an IUPAC ambiguity code such as `R`, `Y`, ...).
// We keep both the character and its absolute position in the original
// sequence so decoding can splice it back in.
struct SpecialChar {
  std::size_t position;
  char value;
};

// Side-channel information needed to reconstruct the original FASTA layout.
struct FastaSidechannel {
  // Default line width (most FASTA files use a single fixed width, usually
  // 60 or 80; we record the most common width once and only flag exceptions).
  std::size_t default_line_width = 0;

  // (line_index, actual_width) overrides for lines that deviate from the
  // default width — typically the final line of a sequence and occasionally
  // headers that introduce a new record.
  std::vector<std::pair<std::size_t, std::size_t>> line_width_overrides;

  // Runs of lowercase bases (over the upper-cased `bases` string).
  std::vector<LowercaseRun> lowercase_runs;

  // Runs of `N` characters.
  std::vector<NRun> n_runs;

  // Other non-ACGT, non-N characters that appeared in the original sequence
  // (IUPAC codes).
  std::vector<SpecialChar> special_chars;

  // Number of lines that the original sequence body spanned. Used to detect
  // trailing partial lines.
  std::size_t num_sequence_lines = 0;
};

struct FastaRecord {
  std::string header;            // text after `>` on the header line
  std::string bases;             // ACGT only, upper-cased, contiguous
  FastaSidechannel sidechannel;  // everything needed to undo the stripping
};

// Read a single-record FASTA file from `path`. Throws `std::runtime_error` on
// I/O errors or malformed input.
FastaRecord ReadFasta(const std::string& path);

// Write a FASTA record back to `path`, exactly reproducing the original file
// (byte-identical) if `record` was produced by `ReadFasta`.
void WriteFasta(const std::string& path, const FastaRecord& record);

// Lower-level helpers exposed for testing.
namespace internal {

// Strip a raw sequence body (possibly containing non-ACGT characters, `N`s,
// lowercase letters and embedded newlines) into the upper-case ACGT-only
// representation and emit the side-channel info needed to undo the strip.
void StripSequence(const std::string& raw_body, FastaRecord& out);

// Reconstruct the original raw body from `record.bases` plus the
// side-channel info. Inverse of `StripSequence`.
std::string ReconstructBody(const FastaRecord& record);

}  // namespace internal

}  // namespace hirgc
