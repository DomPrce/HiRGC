// HiRGC k-mer hash index — implementation.
// Authors: Dominik Prce, Ivan Cosic

#include "hirgc/kmer_index.h"

#include <stdexcept>

namespace hirgc {

// Author: Dominik
std::uint32_t NextPow2Bits(std::size_t n) {
  std::uint32_t bits = 1;
  std::size_t v = 2;
  while (v < n) {
    v <<= 1;
    ++bits;
  }
  return bits;
}

// Author: Ivan
KmerIndex::KmerIndex(const std::string& reference, std::uint32_t k,
                     std::uint32_t hash_capacity_bits) {
  if (k < 4 || k > 32) {
    throw std::invalid_argument("KmerIndex: k must be in [4, 32]");
  }
  k_ = k;
  reference_size_ = reference.size();

  // Auto-size the bucket array. We aim for ~load factor 0.5 by setting
  // capacity = next power of two ≥ 2 * reference_size.
  std::uint32_t bits = hash_capacity_bits;
  if (bits == 0) {
    bits = NextPow2Bits(reference_size_ * 2 + 1);
    if (bits < 8) bits = 8;
  }
  if (bits > 40) bits = 40;  // sanity ceiling — 2^40 buckets is already 4 TB
  const std::size_t capacity = std::size_t{1} << bits;
  hash_mask_ = static_cast<std::uint64_t>(capacity - 1);

  buckets_.assign(capacity, kEnd);
  next_.assign(reference_size_, kEnd);

  if (reference_size_ < k_) return;  // too short to host any k-mer

  // Walk the reference, encoding k-mers and inserting them at the head of
  // their bucket's chain. We use a rolling 2-bit shift to avoid recomputing
  // each k-mer from scratch — but we reset whenever we hit a non-ACGT char
  // (defensively; reference bases should already be ACGT-only).
  const std::uint64_t kmer_mask = (k_ == 32)
                                      ? std::uint64_t{~0ULL}
                                      : ((std::uint64_t{1} << (2 * k_)) - 1);
  std::uint64_t kmer = 0;
  std::uint32_t valid = 0;
  for (std::size_t i = 0; i < reference_size_; ++i) {
    const std::uint8_t e = Encode(reference[i]);
    if (e == 4) {
      kmer = 0;
      valid = 0;
      continue;
    }
    kmer = ((kmer << 2) | e) & kmer_mask;
    if (valid + 1 < k_) {
      ++valid;
      continue;
    }
    // Position of the k-mer's starting base.
    const Position pos = static_cast<Position>(i + 1 - k_);
    const std::uint64_t bucket = Hash(kmer);
    next_[static_cast<std::size_t>(pos)] = buckets_[bucket];
    buckets_[bucket] = pos;
  }
}

// Author: Dominik
KmerIndex::Position KmerIndex::First(std::uint64_t key) const {
  return buckets_[Hash(key)];
}

// Author: Ivan
bool KmerIndex::EncodeKmer(const std::string& seq, std::size_t position,
                           std::uint64_t& out) const {
  if (position + k_ > seq.size()) return false;
  const std::uint64_t kmer_mask = (k_ == 32)
                                      ? std::uint64_t{~0ULL}
                                      : ((std::uint64_t{1} << (2 * k_)) - 1);
  std::uint64_t kmer = 0;
  for (std::uint32_t i = 0; i < k_; ++i) {
    const std::uint8_t e = Encode(seq[position + i]);
    if (e == 4) return false;
    kmer = ((kmer << 2) | e) & kmer_mask;
  }
  out = kmer;
  return true;
}

}  // namespace hirgc
