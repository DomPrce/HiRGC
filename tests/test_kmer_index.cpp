// HiRGC — k-mer hash index tests.
// Authors: Dominik Prce, Ivan Cosic

#include "hirgc/kmer_index.h"

#include <gtest/gtest.h>

#include <set>
#include <string>

namespace {

TEST(KmerIndex, EncodeKmerHonoursAlphabet) {
  const std::string ref = "ACGTACGT";
  hirgc::KmerIndex idx(ref, 4);
  std::uint64_t key = 0;
  ASSERT_TRUE(idx.EncodeKmer(ref, 0, key));
  // ACGT in 2-bit form: 00 01 10 11 = 0x1B
  EXPECT_EQ(key, 0x1Bu);
}

TEST(KmerIndex, FindsAllOccurrences) {
  // Two occurrences of "ACGT" in the reference.
  const std::string ref = "ACGTNNACGT";
  hirgc::KmerIndex idx(ref, 4);
  std::uint64_t key = 0;
  ASSERT_TRUE(idx.EncodeKmer(std::string{"ACGT"}, 0, key));

  std::set<int> positions;
  for (auto p = idx.First(key); p != hirgc::KmerIndex::kEnd; p = idx.Next(p)) {
    // Verify by comparing characters (collisions are possible).
    if (ref.compare(static_cast<std::size_t>(p), 4, "ACGT") == 0) {
      positions.insert(p);
    }
  }
  EXPECT_EQ(positions, (std::set<int>{0, 6}));
}

TEST(KmerIndex, ReturnsEmptyForUnseenKmer) {
  const std::string ref = "AAAAAAAA";
  hirgc::KmerIndex idx(ref, 4);
  std::uint64_t key = 0;
  ASSERT_TRUE(idx.EncodeKmer(std::string{"CCCC"}, 0, key));
  for (auto p = idx.First(key); p != hirgc::KmerIndex::kEnd; p = idx.Next(p)) {
    EXPECT_NE(ref.compare(static_cast<std::size_t>(p), 4, "CCCC"), 0);
  }
}

}  // namespace
