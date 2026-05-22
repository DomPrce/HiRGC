// HiRGC — end-to-end roundtrip tests including the 7-zip second stage. The
// 7z-dependent tests are skipped when the executable isn't on PATH so the
// test suite still passes in minimal CI environments.
// Authors: Dominik Prce, Ivan Cosic

#include <gtest/gtest.h>

#include <cstdio>
#include <filesystem>
#include <fstream>
#include <string>

#include "hirgc/decoder.h"
#include "hirgc/encoder.h"
#include "hirgc/fasta.h"
#include "hirgc/second_stage.h"

namespace {

namespace fs = std::filesystem;

std::string TempPath(const char* suffix) {
  return (fs::temp_directory_path() /
          (std::string{"hirgc_rt_"} + std::to_string(std::rand()) + suffix))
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

TEST(Roundtrip, WithSevenZipSecondStage) {
  if (hirgc::SevenZipExecutable().empty()) {
    GTEST_SKIP() << "7z not on PATH";
  }
  const std::string ref_path = TempPath(".ref.fa");
  const std::string tgt_path = TempPath(".tgt.fa");
  const std::string enc_path = TempPath(".hirgc");
  const std::string dec_path = TempPath(".out.fa");

  std::string ref_seq;
  for (int i = 0; i < 32; ++i) ref_seq += "ACGTACGTACGTACGT";
  std::string tgt_seq = ref_seq;
  tgt_seq[10] = 'A';
  tgt_seq[100] = 'C';

  auto wrap = [](const std::string& seq) {
    std::string out;
    for (std::size_t i = 0; i < seq.size(); i += 60) {
      out.append(seq, i, std::min<std::size_t>(60, seq.size() - i));
      out.push_back('\n');
    }
    return out;
  };
  WriteFile(ref_path, ">ref\n" + wrap(ref_seq));
  WriteFile(tgt_path, ">tgt\n" + wrap(tgt_seq));

  auto ref = hirgc::ReadFasta(ref_path);
  auto tgt = hirgc::ReadFasta(tgt_path);

  hirgc::EncodeOptions eopts;
  eopts.kmer_size = 16;
  hirgc::Encode(ref, tgt, enc_path, eopts);

  hirgc::DecodeOptions dopts;
  hirgc::Decode(ref, enc_path, dec_path, dopts);

  EXPECT_EQ(ReadFile(tgt_path), ReadFile(dec_path));

  for (const auto& p : {ref_path, tgt_path, enc_path, dec_path}) fs::remove(p);
}

}  // namespace
