// HiRGC decoder — inverse of `Encode`. Replays the (match, literal) token
// stream against `reference.bases`, splices the result back through the
// FASTA side-channel, and writes a byte-identical copy of the original
// target FASTA to `output_path`.
//
// Authors: Dominik Prce, Ivan Cosic

#include "hirgc/decoder.h"

#include <chrono>
#include <cstdio>
#include <filesystem>
#include <stdexcept>

#include "hirgc/container.h"
#include "hirgc/second_stage.h"

namespace hirgc {

namespace fs = std::filesystem;

namespace {

// Author: Dominik
// Replay tokens into the upper-case ACGT base stream.
std::string ReplayTokens(const std::string& reference,
                         const std::vector<Token>& tokens,
                         std::uint64_t expected_size) {
  std::string out;
  out.reserve(static_cast<std::size_t>(expected_size));
  std::int64_t prev_ref_pos = 0;

  for (const Token& tk : tokens) {
    if (tk.kind == TokenKind::kMatch) {
      const std::int64_t ref_pos = prev_ref_pos + tk.delta;
      if (ref_pos < 0 ||
          static_cast<std::size_t>(ref_pos) + tk.length > reference.size()) {
        throw std::runtime_error("Decode: match position out of range");
      }
      out.append(reference, static_cast<std::size_t>(ref_pos), tk.length);
      prev_ref_pos = ref_pos + tk.length;
    } else {
      out.append(tk.literals);
    }
  }
  if (out.size() != expected_size) {
    throw std::runtime_error(
        "Decode: replay produced " + std::to_string(out.size()) +
        " bases, expected " + std::to_string(expected_size));
  }
  return out;
}

}  // namespace

// Author: Ivan
void Decode(const FastaRecord& reference, const std::string& input_path,
            const std::string& output_path, const DecodeOptions& opts) {
  const auto t0 = std::chrono::steady_clock::now();

  fs::path tmp_extract;
  EncodedContainer container;
  if (opts.skip_second_stage) {
    container = ReadContainer(input_path);
  } else {
    tmp_extract = fs::path(output_path).string() + ".streams.tmp";
    std::error_code ec;
    fs::remove_all(tmp_extract, ec);
    if (!SevenZipExtractDir(input_path, tmp_extract.string())) {
      throw std::runtime_error("Decode: 7z extraction failed");
    }
    container = ReadStreamGroup(tmp_extract.string());
  }

  const auto t_read = std::chrono::steady_clock::now();
  if (opts.verbose) {
    const double dt = std::chrono::duration<double>(t_read - t0).count();
    std::fprintf(stderr, "[decode] read container (%zu tokens) in %.3fs\n",
                 container.tokens.size(), dt);
  }

  FastaRecord target;
  target.header = std::move(container.target_header);
  target.sidechannel = std::move(container.sidechannel);
  target.bases =
      ReplayTokens(reference.bases, container.tokens, container.target_bases_size);

  WriteFasta(output_path, target);

  if (!tmp_extract.empty()) {
    std::error_code ec;
    fs::remove_all(tmp_extract, ec);
  }

  if (opts.verbose) {
    const auto t_end = std::chrono::steady_clock::now();
    const double dt = std::chrono::duration<double>(t_end - t_read).count();
    std::fprintf(stderr, "[decode] replayed + wrote FASTA in %.3fs\n", dt);
  }
}

}  // namespace hirgc
