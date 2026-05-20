// Author: Dominik Prce, Ivan Cosic

#include "hirgc/cli.h"

#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <iostream>
#include <string>

namespace hirgc {

namespace {

// Author: Dominik
[[nodiscard]] bool ConsumeValue(int argc, char** argv, int& i,
                                const char* flag, std::string& out) {
  if (i + 1 >= argc) {
    std::fprintf(stderr, "error: %s requires a value\n", flag);
    return false;
  }
  out = argv[++i];
  return true;
}

// Author: Ivan
[[nodiscard]] bool ConsumeUInt(int argc, char** argv, int& i,
                               const char* flag, std::uint32_t& out) {
  std::string s;
  if (!ConsumeValue(argc, argv, i, flag, s)) return false;
  try {
    out = static_cast<std::uint32_t>(std::stoul(s));
  } catch (...) {
    std::fprintf(stderr, "error: %s expects a non-negative integer (got '%s')\n",
                 flag, s.c_str());
    return false;
  }
  return true;
}

}  // namespace

// Author: Ivan
void PrintHelp() {
  std::puts(
      "hirgc — referential genome compression (HiRGC, C++17 reimplementation)\n"
      "\n"
      "USAGE\n"
      "  hirgc compress   -r REF.fa -t TARGET.fa -o OUT.hirgc [options]\n"
      "  hirgc decompress -r REF.fa -i IN.hirgc  -o RESTORED.fa [options]\n"
      "  hirgc --help | --version\n"
      "\n"
      "OPTIONS\n"
      "  -k, --kmer-size N       k-mer length (default: 20)\n"
      "      --hash-bits N       hash table size = 2^N (default: auto)\n"
      "      --no-second-stage   skip the 7-zip PPMd pass (debugging)\n"
      "  -v, --verbose           print progress + timing to stderr\n"
      "\n"
      "EXAMPLES\n"
      "  hirgc compress   -r ecoli_K12.fa -t ecoli_Sakai.fa -o out.hirgc\n"
      "  hirgc decompress -r ecoli_K12.fa -i out.hirgc -o restored.fa\n");
}

// Author: Ivan
int ParseArgs(int argc, char** argv, CliOptions& opts) {
  if (argc < 2) {
    PrintHelp();
    return 1;
  }

  const std::string sub = argv[1];
  if (sub == "--help" || sub == "-h" || sub == "help") {
    opts.subcommand = Subcommand::kHelp;
    PrintHelp();
    return 0;
  }
  if (sub == "--version" || sub == "-V") {
    opts.subcommand = Subcommand::kVersion;
    std::puts("hirgc 0.1.0");
    return 0;
  }

  if (sub == "compress") {
    opts.subcommand = Subcommand::kCompress;
  } else if (sub == "decompress") {
    opts.subcommand = Subcommand::kDecompress;
  } else {
    std::fprintf(stderr, "error: unknown subcommand '%s'\n", sub.c_str());
    PrintHelp();
    return 1;
  }

  for (int i = 2; i < argc; ++i) {
    const std::string a = argv[i];
    if (a == "-r" || a == "--reference") {
      if (!ConsumeValue(argc, argv, i, "--reference", opts.reference_path)) return 1;
    } else if (a == "-t" || a == "--target") {
      if (!ConsumeValue(argc, argv, i, "--target", opts.target_path)) return 1;
    } else if (a == "-i" || a == "--input") {
      if (!ConsumeValue(argc, argv, i, "--input", opts.input_path)) return 1;
    } else if (a == "-o" || a == "--output") {
      if (!ConsumeValue(argc, argv, i, "--output", opts.output_path)) return 1;
    } else if (a == "-k" || a == "--kmer-size") {
      if (!ConsumeUInt(argc, argv, i, "--kmer-size", opts.kmer_size)) return 1;
    } else if (a == "--hash-bits") {
      if (!ConsumeUInt(argc, argv, i, "--hash-bits", opts.hash_capacity_bits)) return 1;
    } else if (a == "--no-second-stage") {
      opts.skip_second_stage = true;
    } else if (a == "-v" || a == "--verbose") {
      opts.verbose = true;
    } else if (a == "--help" || a == "-h") {
      PrintHelp();
      opts.subcommand = Subcommand::kHelp;
      return 0;
    } else {
      std::fprintf(stderr, "error: unknown option '%s'\n", a.c_str());
      return 1;
    }
  }

  if (opts.reference_path.empty()) {
    std::fprintf(stderr, "error: --reference is required\n");
    return 1;
  }
  if (opts.output_path.empty()) {
    std::fprintf(stderr, "error: --output is required\n");
    return 1;
  }
  if (opts.subcommand == Subcommand::kCompress && opts.target_path.empty()) {
    std::fprintf(stderr, "error: compress requires --target\n");
    return 1;
  }
  if (opts.subcommand == Subcommand::kDecompress && opts.input_path.empty()) {
    std::fprintf(stderr, "error: decompress requires --input\n");
    return 1;
  }
  if (opts.kmer_size < 4 || opts.kmer_size > 32) {
    std::fprintf(stderr, "error: --kmer-size must be in [4, 32] (got %u)\n",
                 opts.kmer_size);
    return 1;
  }
  return 0;
}

}  // namespace hirgc
