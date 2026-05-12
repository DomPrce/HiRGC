// HiRGC k-mer hash index.
//
// HiRGC's hot path is "given the k-mer at target position i, give me every
// position in the reference that starts with the same k-mer." We use a flat,
// open-addressing hash table keyed on the 2*k-bit packed k-mer:
//
//   bucket : first reference position with this k-mer  (or -1 if empty)
//   chain  : `next[ref_pos]` = the next reference position with the same
//            k-mer, or -1 to terminate the chain.
//
// The "first position" + "next link per reference position" layout matches
// the paper and uses exactly `2 * sizeof(int32_t) * (reference_length +
// table_capacity)` bytes, which is the lowest-memory layout that still gives
// O(1) bucket lookup. The capacity is rounded up to a power of two so the
// modulo turns into a single AND.
//
// Authors: Dominik Prce, Ivan Cosic

#pragma once

#include <cstdint>
#include <string>
#include <vector>

namespace hirgc {

class KmerIndex {
 public:
  using Position = std::int32_t;
  static constexpr Position kEnd = -1;

  // Build an index over `reference` (upper-case ACGT only — see
  // `FastaRecord::bases`) with the given k-mer size. `hash_capacity_bits`
  // sets the bucket-array size to 2^bits; when 0, the caller's recommended
  // default (next-power-of-two above reference.size()) is used.
  KmerIndex(const std::string& reference, std::uint32_t k,
            std::uint32_t hash_capacity_bits = 0);

  // First reference position whose k-mer matches the encoded k-mer `key`,
  // or `kEnd` if none.
  Position First(std::uint64_t key) const;

  // Next reference position in the chain after `prev`, or `kEnd`.
  Position Next(Position prev) const {
    return next_[static_cast<std::size_t>(prev)];
  }

  std::uint32_t k() const { return k_; }
  std::size_t reference_size() const { return reference_size_; }
  std::size_t bucket_count() const { return buckets_.size(); }

  // Encode a k-mer starting at `position` in `seq` as a 2*k-bit integer.
  // Returns false when the k-mer contains any character that isn't ACGT
  // (which after `StripSequence` shouldn't happen but is kept for safety).
  bool EncodeKmer(const std::string& seq, std::size_t position,
                  std::uint64_t& out) const;

 private:
  std::uint32_t k_;
  std::size_t reference_size_;
  std::uint64_t hash_mask_;
  std::vector<Position> buckets_;  // size = 2^hash_capacity_bits
  std::vector<Position> next_;     // size = reference_size_

  // Encode one of {A,C,G,T} into 2 bits. Returns 4 for non-ACGT.
  static inline std::uint8_t Encode(char c) {
    switch (c) {
      case 'A': return 0;
      case 'C': return 1;
      case 'G': return 2;
      case 'T': return 3;
      default:  return 4;
    }
  }

  inline std::uint64_t Hash(std::uint64_t key) const {
    // Multiplicative hash (splittable / xorshift64-style finalizer). The
    // mask folds the result into the bucket range.
    key ^= key >> 33;
    key *= 0xff51afd7ed558ccdULL;
    key ^= key >> 33;
    key *= 0xc4ceb9fe1a85ec53ULL;
    key ^= key >> 33;
    return key & hash_mask_;
  }

  friend class KmerIndexTester;
};

// Convenience: rounded power-of-two bit count whose value is at least `n`.
std::uint32_t NextPow2Bits(std::size_t n);

}  // namespace hirgc
