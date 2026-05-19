// HiRGC — encoder smoke tests (round-trip via skip-second-stage path so
// these tests work without 7-zip).
// Authors: Dominik Prce, Ivan Cosic

#include <gtest/gtest.h>

#include <cstdio>
#include <filesystem>
#include <fstream>
#include <string>

#include "hirgc/decoder.h"
#include "hirgc/encoder.h"
#include "hirgc/fasta.h"

namespace {

namespace fs = std::filesystem;

std::string TempPath(const char* suffix) {
  return (fs::temp_directory_path() /
          (std::string{"hirgc_enc_"} + std::to_string(std::rand()) + suffix))
      .string();
}

void WriteFile(const std::string& path, const std::string& contents) {
  std::ofstream o(path, std::ios::binary);
  o.write(contents.data(), static_cast<std::streamsize>(contents.size()));
}

std::string ReadFile(const std::string& path) {
  std::ifstream i(path, std::ios::binary);
  return {std::istreambuf_iterator<char>(i), std::istreambuf_iterator<char>()};
}

TEST(Encoder, IdenticalRefAndTargetRoundtrips) {
  const std::string ref_path = TempPath(".ref.fa");
  const std::string tgt_path = TempPath(".tgt.fa");
  const std::string enc_path = TempPath(".hirgc");
  const std::string dec_path = TempPath(".out.fa");

  const std::string body =
      ">demo\n"
      "ACGTACGTACGTACGTACGTACGT\n"
      "ACGTACGTACGTACGTACGT\n";
  WriteFile(ref_path, body);
  WriteFile(tgt_path, body);

  auto ref = hirgc::ReadFasta(ref_path);
  auto tgt = hirgc::ReadFasta(tgt_path);

  hirgc::EncodeOptions eopts;
  eopts.kmer_size = 8;
  eopts.skip_second_stage = true;
  hirgc::Encode(ref, tgt, enc_path, eopts);

  hirgc::DecodeOptions dopts;
  dopts.skip_second_stage = true;
  hirgc::Decode(ref, enc_path, dec_path, dopts);

  EXPECT_EQ(ReadFile(tgt_path), ReadFile(dec_path));

  for (const auto& p : {ref_path, tgt_path, enc_path, dec_path}) fs::remove(p);
}

TEST(Encoder, DifferentTargetRoundtrips) {
  const std::string ref_path = TempPath(".ref.fa");
  const std::string tgt_path = TempPath(".tgt.fa");
  const std::string enc_path = TempPath(".hirgc");
  const std::string dec_path = TempPath(".out.fa");

  // Construct a 1024-base reference and a target that shares long stretches
  // but introduces literal-only segments at the start and middle.
  std::string ref_seq;
  for (int i = 0; i < 64; ++i) ref_seq += "ACGTACGTACGTACGT";  // 1024 bases
  std::string tgt_seq = "CCCCCCCC" + ref_seq.substr(0, 500) + "TTTTTTTT" +
                        ref_seq.substr(500);

  auto wrap = [](const std::string& seq, std::size_t width) {
    std::string out;
    for (std::size_t i = 0; i < seq.size(); i += width) {
      out.append(seq, i, std::min(width, seq.size() - i));
      out.push_back('\n');
    }
    return out;
  };

  WriteFile(ref_path, ">ref\n" + wrap(ref_seq, 60));
  WriteFile(tgt_path, ">tgt\n" + wrap(tgt_seq, 60));

  auto ref = hirgc::ReadFasta(ref_path);
  auto tgt = hirgc::ReadFasta(tgt_path);

  hirgc::EncodeOptions eopts;
  eopts.kmer_size = 20;
  eopts.skip_second_stage = true;
  hirgc::Encode(ref, tgt, enc_path, eopts);

  hirgc::DecodeOptions dopts;
  dopts.skip_second_stage = true;
  hirgc::Decode(ref, enc_path, dec_path, dopts);

  EXPECT_EQ(ReadFile(tgt_path), ReadFile(dec_path));

  for (const auto& p : {ref_path, tgt_path, enc_path, dec_path}) fs::remove(p);
}

}  // namespace
