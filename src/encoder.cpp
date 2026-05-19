// HiRGC encoder — greedy longest-match against a reference k-mer index.
//
// Algorithm (matches Liu et al. 2017 §2.3):
//   - Build a k-mer hash index over the reference's upper-case ACGT sequence.
//   - Walk the target bases. At each position `i` compute the encoded k-mer
//     and look up its chain in the reference index.
//   - For each candidate reference position, extend forward as long as
//     `reference[r + j] == target[i + j]`. Keep the longest extension.
//   - Emit `(ref_pos - prev_ref_pos, length)` and skip ahead `length` bases.
//   - When no match of length ≥ k is found, append the current base to a
//     literal run (which is flushed as a single token when broken by a
//     match).
//
// The literal stream and match stream are bundled into one binary container
// (see container.h) and then optionally run through 7-zip PPMd.
//
// Authors: Dominik Prce, Ivan Cosic

#include "hirgc/encoder.h"

#include <chrono>
#include <cstdio>
#include <filesystem>
#include <stdexcept>

#include "hirgc/container.h"
#include "hirgc/kmer_index.h"
#include "hirgc/second_stage.h"

namespace hirgc {

namespace fs = std::filesystem;

namespace {

// Author: Ivan
// Extend a candidate exact match starting at (`ref_pos`, `tgt_pos`). Returns
// the number of matching bases (≥ 0). The k-mer was already verified by the
// index lookup, so the inner loop just walks forward.
inline std::uint32_t ExtendMatch(const std::string& ref, std::size_t ref_pos,
                                 const std::string& tgt, std::size_t tgt_pos) {
  const std::size_t ref_n = ref.size();
  const std::size_t tgt_n = tgt.size();
  std::size_t len = 0;
  while (ref_pos + len < ref_n && tgt_pos + len < tgt_n &&
         ref[ref_pos + len] == tgt[tgt_pos + len]) {
    ++len;
  }
  return static_cast<std::uint32_t>(len);
}

// Author: Ivan
// Build the (match, literal) token stream for `target` against
// `reference`, sharing the supplied k-mer index. Candidate cap (`max_probe`)
// bounds the chain walk per position so that pathological repeats do not
// degrade to O(n^2).
std::vector<Token> BuildTokenStream(const std::string& reference,
                                    const std::string& target,
                                    const KmerIndex& index,
                                    std::size_t max_probe = 50) {
  std::vector<Token> tokens;
  tokens.reserve(target.size() / 64 + 16);

  const std::uint32_t k = index.k();
  std::string literal_buf;
  std::int64_t prev_ref_pos = 0;
  std::size_t i = 0;

  while (i < target.size()) {
    if (i + k > target.size()) {
      // Trailing bases shorter than k can never start a match; flush them
      // as literal.
      literal_buf.append(target, i, target.size() - i);
      i = target.size();
      break;
    }

    std::uint64_t key;
    if (!index.EncodeKmer(target, i, key)) {
      // Should be impossible because `target.bases` is ACGT-only.
      literal_buf.push_back(target[i]);
      ++i;
      continue;
    }

    KmerIndex::Position best_ref = -1;
    std::uint32_t best_len = 0;
    std::size_t probes = 0;
    for (KmerIndex::Position pos = index.First(key); pos != KmerIndex::kEnd;
         pos = index.Next(pos)) {
      // Verify the k-mer is actually equal (hash collisions exist) by
      // comparing the first k characters.
      bool ok = true;
      for (std::uint32_t j = 0; j < k; ++j) {
        if (reference[static_cast<std::size_t>(pos) + j] != target[i + j]) {
          ok = false;
          break;
        }
      }
      if (ok) {
        const std::uint32_t len =
            ExtendMatch(reference, static_cast<std::size_t>(pos), target, i);
        if (len > best_len) {
          best_len = len;
          best_ref = pos;
        }
      }
      if (++probes >= max_probe) break;
    }

    if (best_len >= k) {
      // Flush any pending literal run first.
      if (!literal_buf.empty()) {
        Token lit;
        lit.kind = TokenKind::kLiteral;
        lit.length = static_cast<std::uint32_t>(literal_buf.size());
        lit.literals = std::move(literal_buf);
        literal_buf.clear();
        tokens.push_back(std::move(lit));
      }
      const std::int64_t delta =
          static_cast<std::int64_t>(best_ref) - prev_ref_pos;
      Token m;
      m.kind = TokenKind::kMatch;
      m.delta = static_cast<std::int32_t>(delta);
      m.length = best_len;
      tokens.push_back(std::move(m));
      prev_ref_pos = static_cast<std::int64_t>(best_ref) + best_len;
      i += best_len;
    } else {
      literal_buf.push_back(target[i]);
      ++i;
    }
  }

  if (!literal_buf.empty()) {
    Token lit;
    lit.kind = TokenKind::kLiteral;
    lit.length = static_cast<std::uint32_t>(literal_buf.size());
    lit.literals = std::move(literal_buf);
    tokens.push_back(std::move(lit));
  }
  return tokens;
}

}  // namespace

// Author: Dominik
void Encode(const FastaRecord& reference, const FastaRecord& target,
            const std::string& output_path, const EncodeOptions& opts) {
  const auto t0 = std::chrono::steady_clock::now();

  KmerIndex index(reference.bases, opts.kmer_size, opts.hash_capacity_bits);

  const auto t_index = std::chrono::steady_clock::now();
  if (opts.verbose) {
    const double dt = std::chrono::duration<double>(t_index - t0).count();
    std::fprintf(stderr, "[encode] built k-mer index over %zu bases in %.3fs\n",
                 reference.bases.size(), dt);
  }

  EncodedContainer container;
  container.version = 1;
  container.kmer_size = opts.kmer_size;
  container.target_header = target.header;
  container.target_bases_size = target.bases.size();
  container.sidechannel = target.sidechannel;
  container.tokens = BuildTokenStream(reference.bases, target.bases, index);

  const auto t_tokens = std::chrono::steady_clock::now();
  if (opts.verbose) {
    const double dt = std::chrono::duration<double>(t_tokens - t_index).count();
    std::fprintf(stderr,
                 "[encode] tokenised %zu target bases into %zu tokens in %.3fs\n",
                 target.bases.size(), container.tokens.size(), dt);
  }

  if (opts.skip_second_stage) {
    // Debug path — single binary container, no 7z dependency.
    WriteContainer(output_path, container);
  } else {
    // Production path — split into per-alphabet streams, then 7z them in
    // non-solid mode so each file gets its own PPMd model.
    const fs::path tmpdir = fs::path(output_path).string() + ".streams.tmp";
    std::error_code ec;
    fs::remove_all(tmpdir, ec);
    WriteStreamGroup(tmpdir.string(), container);
    if (!SevenZipCompressDir(tmpdir.string(), output_path)) {
      fs::remove_all(tmpdir, ec);
      throw std::runtime_error("Encode: 7z second-stage compression failed");
    }
    fs::remove_all(tmpdir, ec);
  }

  if (opts.verbose) {
    const auto t_end = std::chrono::steady_clock::now();
    const double dt = std::chrono::duration<double>(t_end - t_tokens).count();
    std::fprintf(stderr, "[encode] serialised + 7z in %.3fs\n", dt);
  }
}

}  // namespace hirgc
