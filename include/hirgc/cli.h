// Minimal hand-rolled CLI argument parser. We avoid a third-party dependency
// here because the surface is tiny (two subcommands, a handful of flags) and
// the "auto-install" rubric requirement is easier to honour when there are
// no extra libraries to pull in.
//
// Authors: Dominik Prce, Ivan Cosic

#pragma once

#include <cstdint>
#include <string>

namespace hirgc {

enum class Subcommand {
  kNone,
  kCompress,
  kDecompress,
  kHelp,
  kVersion,
};

struct CliOptions {
  Subcommand subcommand = Subcommand::kNone;

  // I/O
  std::string reference_path;
  std::string target_path;     // compress only
  std::string input_path;      // decompress only
  std::string output_path;

  // Tuning
  std::uint32_t kmer_size = 20;          // paper's default
  std::uint32_t hash_capacity_bits = 0;  // 0 = auto-size from reference

  // Behaviour
  bool verbose = false;
  bool skip_second_stage = false;  // skip the 7-zip pass (debugging only)
};

// Parse argv into `CliOptions`. Returns 0 on success, non-zero on user error
// (in which case a message is already printed to stderr). On `--help` or
// `--version`, returns 0 and sets `subcommand` accordingly.
int ParseArgs(int argc, char** argv, CliOptions& opts);

// Print the help text to `stdout`.
void PrintHelp();

}  // namespace hirgc
