// HiRGC CLI entry point. Dispatches to the compress / decompress pipelines.
// Authors: Dominik Prce, Ivan Cosic

#include <chrono>
#include <cstdio>
#include <cstdlib>
#include <exception>
#include <iostream>

#include "hirgc/cli.h"
#include "hirgc/decoder.h"
#include "hirgc/encoder.h"
#include "hirgc/fasta.h"

namespace {

// Author: Dominik
struct Timer {
  std::chrono::steady_clock::time_point start = std::chrono::steady_clock::now();
  double elapsed_seconds() const {
    return std::chrono::duration<double>(
               std::chrono::steady_clock::now() - start)
        .count();
  }
};

// Author: Dominik
int RunCompress(const hirgc::CliOptions& opts) {
  Timer t_total;
  if (opts.verbose) std::fprintf(stderr, "[hirgc] loading reference: %s\n",
                                 opts.reference_path.c_str());
  hirgc::FastaRecord reference = hirgc::ReadFasta(opts.reference_path);

  if (opts.verbose) std::fprintf(stderr, "[hirgc] loading target: %s\n",
                                 opts.target_path.c_str());
  hirgc::FastaRecord target = hirgc::ReadFasta(opts.target_path);

  hirgc::EncodeOptions enc_opts;
  enc_opts.kmer_size = opts.kmer_size;
  enc_opts.hash_capacity_bits = opts.hash_capacity_bits;
  enc_opts.skip_second_stage = opts.skip_second_stage;
  enc_opts.verbose = opts.verbose;

  hirgc::Encode(reference, target, opts.output_path, enc_opts);

  if (opts.verbose) {
    std::fprintf(stderr, "[hirgc] compress total: %.3fs\n",
                 t_total.elapsed_seconds());
  }
  return 0;
}

// Author: Ivan
int RunDecompress(const hirgc::CliOptions& opts) {
  Timer t_total;
  if (opts.verbose) std::fprintf(stderr, "[hirgc] loading reference: %s\n",
                                 opts.reference_path.c_str());
  hirgc::FastaRecord reference = hirgc::ReadFasta(opts.reference_path);

  hirgc::DecodeOptions dec_opts;
  dec_opts.skip_second_stage = opts.skip_second_stage;
  dec_opts.verbose = opts.verbose;

  hirgc::Decode(reference, opts.input_path, opts.output_path, dec_opts);

  if (opts.verbose) {
    std::fprintf(stderr, "[hirgc] decompress total: %.3fs\n",
                 t_total.elapsed_seconds());
  }
  return 0;
}

}  // namespace

// Author: Dominik
int main(int argc, char** argv) {
  hirgc::CliOptions opts;
  const int parse_rc = hirgc::ParseArgs(argc, argv, opts);
  if (parse_rc != 0) return parse_rc;

  try {
    switch (opts.subcommand) {
      case hirgc::Subcommand::kCompress:
        return RunCompress(opts);
      case hirgc::Subcommand::kDecompress:
        return RunDecompress(opts);
      case hirgc::Subcommand::kHelp:
      case hirgc::Subcommand::kVersion:
        return 0;
      case hirgc::Subcommand::kNone:
        hirgc::PrintHelp();
        return 1;
    }
  } catch (const std::exception& ex) {
    std::fprintf(stderr, "hirgc: %s\n", ex.what());
    return 2;
  }
  return 0;
}
