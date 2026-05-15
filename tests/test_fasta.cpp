// HiRGC — FASTA reader/writer tests.
// Authors: Dominik Prce, Ivan Cosic

#include "hirgc/fasta.h"

#include <gtest/gtest.h>

#include <cstdio>
#include <filesystem>
#include <fstream>
#include <string>

namespace {

namespace fs = std::filesystem;

std::string TempPath(const char* suffix) {
  return (fs::temp_directory_path() /
          (std::string{"hirgc_test_"} + std::to_string(std::rand()) + suffix))
      .string();
}

void WriteFile(const std::string& path, const std::string& contents) {
  std::ofstream o(path, std::ios::binary);
  o.write(contents.data(), static_cast<std::streamsize>(contents.size()));
}

std::string ReadFile(const std::string& path) {
  std::ifstream i(path, std::ios::binary);
  std::string s((std::istreambuf_iterator<char>(i)),
                std::istreambuf_iterator<char>());
  return s;
}

TEST(Fasta, ReadsBasicRecord) {
  const std::string path = TempPath(".fa");
  WriteFile(path, ">chr1 test\nACGTACGT\nACGTNNNN\nACGT\n");
  const auto rec = hirgc::ReadFasta(path);
  EXPECT_EQ(rec.header, "chr1 test");
  EXPECT_EQ(rec.bases, "ACGTACGTACGTACGT");
  EXPECT_EQ(rec.sidechannel.n_runs.size(), 1u);
  EXPECT_EQ(rec.sidechannel.n_runs[0].start, 12u);
  EXPECT_EQ(rec.sidechannel.n_runs[0].length, 4u);
  fs::remove(path);
}

TEST(Fasta, RoundtripPreservesContent) {
  const std::string path_in = TempPath(".in.fa");
  const std::string path_out = TempPath(".out.fa");
  const std::string body =
      ">chr1\n"
      "ACGTACGTACGTACGT\n"
      "acgtacgtNNNNACGT\n"
      "ACGTACGTACGT\n";
  WriteFile(path_in, body);
  const auto rec = hirgc::ReadFasta(path_in);
  hirgc::WriteFasta(path_out, rec);
  EXPECT_EQ(ReadFile(path_in), ReadFile(path_out));
  fs::remove(path_in);
  fs::remove(path_out);
}

TEST(Fasta, RoundtripPreservesIupacCodes) {
  const std::string path_in = TempPath(".in.fa");
  const std::string path_out = TempPath(".out.fa");
  const std::string body =
      ">contig with IUPAC\n"
      "ACGTRYSWKMACGT\n"
      "BDHVNACGT\n";
  WriteFile(path_in, body);
  const auto rec = hirgc::ReadFasta(path_in);
  hirgc::WriteFasta(path_out, rec);
  EXPECT_EQ(ReadFile(path_in), ReadFile(path_out));
  fs::remove(path_in);
  fs::remove(path_out);
}

TEST(Fasta, RejectsMultiRecord) {
  const std::string path = TempPath(".fa");
  WriteFile(path, ">a\nACGT\n>b\nACGT\n");
  EXPECT_THROW(hirgc::ReadFasta(path), std::runtime_error);
  fs::remove(path);
}

}  // namespace
