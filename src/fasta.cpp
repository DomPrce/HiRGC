// HiRGC — FASTA reader/writer implementation.
// Authors: Dominik Prce, Ivan Cosic

#include "hirgc/fasta.h"

#include <algorithm>
#include <cctype>
#include <fstream>
#include <sstream>
#include <stdexcept>
#include <unordered_map>

namespace hirgc {

namespace {

// Author: Dominik
// Return true for the four canonical DNA bases (case-insensitive).
inline bool IsAcgt(char c) {
  switch (c) {
    case 'A': case 'C': case 'G': case 'T':
    case 'a': case 'c': case 'g': case 't':
      return true;
    default:
      return false;
  }
}

// Author: Dominik
// Convert one character to its upper-case counterpart for ACGT. The standard
// `std::toupper` is locale-aware which is overkill here and can be slow in
// hot loops; we want a branchless ASCII-only version.
inline char AsciiToUpper(char c) {
  return (c >= 'a' && c <= 'z') ? static_cast<char>(c - ('a' - 'A')) : c;
}

}  // namespace

namespace internal {

// Author: Ivan
// Decompose the raw body of a FASTA record into:
//   - `bases`              : upper-case ACGT contiguous string
//   - `lowercase_runs`     : positions in `bases` that were lowercase
//   - `n_runs`             : positions of `N` in the reconstructed body
//   - `special_chars`      : positions of other non-ACGT IUPAC codes
//   - `line_width_overrides` and `default_line_width`
//
// The reconstructed body has the same character sequence as the original
// minus the embedded newlines; we record line widths separately so that
// `ReconstructBody` can re-emit newlines at the right positions.
void StripSequence(const std::string& raw_body, FastaRecord& out) {
  out.bases.clear();
  out.sidechannel = FastaSidechannel{};

  // First pass: walk the raw body, splitting on newlines to discover line
  // widths and to peel embedded newlines out of the character stream.
  std::vector<std::size_t> line_widths;
  std::string flat;  // raw body with newlines removed (positions match the
                     // "reconstructed body" coordinate space).
  flat.reserve(raw_body.size());
  std::size_t current_line_width = 0;
  for (char c : raw_body) {
    if (c == '\n') {
      line_widths.push_back(current_line_width);
      current_line_width = 0;
    } else if (c == '\r') {
      // Tolerate CRLF on input but normalise to LF on output.
      continue;
    } else {
      flat.push_back(c);
      ++current_line_width;
    }
  }
  if (current_line_width > 0) {
    // Trailing line without a final newline — still counts as a line.
    line_widths.push_back(current_line_width);
  }
  out.sidechannel.num_sequence_lines = line_widths.size();

  // Pick the modal (most common) line width as the default and record
  // exceptions for everything else.
  if (!line_widths.empty()) {
    std::unordered_map<std::size_t, std::size_t> histogram;
    for (std::size_t w : line_widths) ++histogram[w];
    std::size_t best_width = line_widths.front();
    std::size_t best_count = 0;
    for (const auto& [width, count] : histogram) {
      if (count > best_count) {
        best_count = count;
        best_width = width;
      }
    }
    out.sidechannel.default_line_width = best_width;
    for (std::size_t i = 0; i < line_widths.size(); ++i) {
      if (line_widths[i] != best_width) {
        out.sidechannel.line_width_overrides.emplace_back(i, line_widths[i]);
      }
    }
  }

  // Second pass: stream `flat` into `bases` while recording case, N runs,
  // and non-ACGT special characters. Positions in `flat` are the same as
  // positions in the reconstructed body.
  out.bases.reserve(flat.size());
  bool in_lowercase_run = false;
  std::size_t lowercase_run_start = 0;
  bool in_n_run = false;
  std::size_t n_run_start = 0;

  for (std::size_t pos = 0; pos < flat.size(); ++pos) {
    const char c = flat[pos];
    const bool is_acgt = IsAcgt(c);
    const bool is_lower = (c >= 'a' && c <= 'z');

    if (is_acgt) {
      const std::size_t base_index = out.bases.size();
      out.bases.push_back(AsciiToUpper(c));

      // Track lowercase runs in `bases` coordinates.
      if (is_lower) {
        if (!in_lowercase_run) {
          in_lowercase_run = true;
          lowercase_run_start = base_index;
        }
      } else if (in_lowercase_run) {
        out.sidechannel.lowercase_runs.push_back(
            {lowercase_run_start, base_index - lowercase_run_start});
        in_lowercase_run = false;
      }

      // ACGT terminates any open N run.
      if (in_n_run) {
        out.sidechannel.n_runs.push_back({n_run_start, pos - n_run_start});
        in_n_run = false;
      }
    } else if (c == 'N') {
      // Uppercase N: open / extend the canonical N run.
      if (in_lowercase_run) {
        out.sidechannel.lowercase_runs.push_back(
            {lowercase_run_start, out.bases.size() - lowercase_run_start});
        in_lowercase_run = false;
      }
      if (!in_n_run) {
        in_n_run = true;
        n_run_start = pos;
      }
    } else if (c == 'n') {
      // Lowercase n: record as a special character so the original case is
      // preserved on the way out.
      if (in_lowercase_run) {
        out.sidechannel.lowercase_runs.push_back(
            {lowercase_run_start, out.bases.size() - lowercase_run_start});
        in_lowercase_run = false;
      }
      if (in_n_run) {
        out.sidechannel.n_runs.push_back({n_run_start, pos - n_run_start});
        in_n_run = false;
      }
      out.sidechannel.special_chars.push_back({pos, c});
    } else {
      // Some other character (IUPAC ambiguity code, '*', '-', ...).
      if (in_lowercase_run) {
        out.sidechannel.lowercase_runs.push_back(
            {lowercase_run_start, out.bases.size() - lowercase_run_start});
        in_lowercase_run = false;
      }
      if (in_n_run) {
        out.sidechannel.n_runs.push_back({n_run_start, pos - n_run_start});
        in_n_run = false;
      }
      out.sidechannel.special_chars.push_back({pos, c});
    }
  }

  if (in_lowercase_run) {
    out.sidechannel.lowercase_runs.push_back(
        {lowercase_run_start, out.bases.size() - lowercase_run_start});
  }
  if (in_n_run) {
    out.sidechannel.n_runs.push_back({n_run_start, flat.size() - n_run_start});
  }
}

// Author: Ivan
// Inverse of `StripSequence`. Walks the reconstructed body coordinate space
// and emits, at each position, either:
//   - a base from `out.bases` (advancing the base cursor), or
//   - a special character / `N`, taken from the side-channel.
// Then re-inserts newlines according to recorded line widths.
std::string ReconstructBody(const FastaRecord& record) {
  const auto& sc = record.sidechannel;

  // Map: position in flat body -> special character or 'N'.
  // For large genomes this map is small (millions of bases, tens of thousands
  // of side-channel events at most), so a dense vector of `char` (0 = base)
  // is far cheaper than a hash map.
  std::size_t flat_size = record.bases.size();
  for (const auto& n : sc.n_runs) flat_size += n.length;
  flat_size += sc.special_chars.size();

  std::vector<char> overlay(flat_size, 0);
  for (const auto& n : sc.n_runs) {
    for (std::size_t i = 0; i < n.length; ++i) overlay[n.start + i] = 'N';
  }
  for (const auto& s : sc.special_chars) overlay[s.position] = s.value;

  std::string flat;
  flat.reserve(flat_size);
  std::size_t base_cursor = 0;
  for (std::size_t pos = 0; pos < flat_size; ++pos) {
    if (overlay[pos] != 0) {
      flat.push_back(overlay[pos]);
    } else {
      flat.push_back(record.bases[base_cursor++]);
    }
  }

  // Re-apply lowercase runs (only meaningful over ACGT positions in `bases`,
  // but those map 1:1 onto `flat` via the base_cursor walk we just did — we
  // need the cursor positions, not the base indices).
  if (!sc.lowercase_runs.empty()) {
    // Build base_index -> flat_pos mapping in one pass.
    std::vector<std::size_t> base_to_flat(record.bases.size());
    std::size_t bi = 0;
    for (std::size_t pos = 0; pos < flat_size; ++pos) {
      if (overlay[pos] == 0) {
        base_to_flat[bi++] = pos;
      }
    }
    for (const auto& run : sc.lowercase_runs) {
      for (std::size_t i = 0; i < run.length; ++i) {
        const std::size_t flat_pos = base_to_flat[run.start + i];
        flat[flat_pos] = static_cast<char>(flat[flat_pos] + ('a' - 'A'));
      }
    }
  }

  // Re-insert newlines.
  std::string out;
  out.reserve(flat.size() + sc.num_sequence_lines);
  std::unordered_map<std::size_t, std::size_t> overrides;
  for (const auto& o : sc.line_width_overrides) overrides[o.first] = o.second;

  std::size_t cursor = 0;
  for (std::size_t line_idx = 0; line_idx < sc.num_sequence_lines; ++line_idx) {
    std::size_t width = sc.default_line_width;
    auto it = overrides.find(line_idx);
    if (it != overrides.end()) width = it->second;
    if (cursor + width > flat.size()) width = flat.size() - cursor;
    out.append(flat, cursor, width);
    cursor += width;
    out.push_back('\n');
  }
  // Anything left over (shouldn't happen on well-formed input).
  if (cursor < flat.size()) {
    out.append(flat, cursor, flat.size() - cursor);
    out.push_back('\n');
  }

  return out;
}

}  // namespace internal

// Author: Dominik
// Read a single FASTA record. We tolerate but normalise CRLF on input.
FastaRecord ReadFasta(const std::string& path) {
  std::ifstream in(path, std::ios::binary);
  if (!in) {
    throw std::runtime_error("ReadFasta: cannot open '" + path + "'");
  }

  std::string line;
  FastaRecord record;
  std::string raw_body;
  bool seen_header = false;

  // Reserve generously — FASTA files for chromosomes can be hundreds of MB.
  in.seekg(0, std::ios::end);
  const std::streamsize file_size = in.tellg();
  in.seekg(0, std::ios::beg);
  if (file_size > 0) raw_body.reserve(static_cast<std::size_t>(file_size));

  while (std::getline(in, line)) {
    // Normalise CRLF -> LF (drop the trailing CR).
    if (!line.empty() && line.back() == '\r') line.pop_back();

    if (!seen_header) {
      if (line.empty() || line.front() != '>') {
        throw std::runtime_error("ReadFasta: missing '>' header in '" + path + "'");
      }
      record.header = line.substr(1);
      seen_header = true;
      continue;
    }
    if (!line.empty() && line.front() == '>') {
      // We only support single-record FASTA at this layer — multi-record
      // files (e.g. full GRCh38) are split by the data-fetch script.
      throw std::runtime_error(
          "ReadFasta: multiple records found in '" + path +
          "'; split into single-record files first");
    }
    raw_body.append(line);
    raw_body.push_back('\n');
  }

  internal::StripSequence(raw_body, record);
  return record;
}

// Author: Dominik
void WriteFasta(const std::string& path, const FastaRecord& record) {
  std::ofstream out(path, std::ios::binary);
  if (!out) {
    throw std::runtime_error("WriteFasta: cannot open '" + path + "' for write");
  }
  out << '>' << record.header << '\n';
  const std::string body = internal::ReconstructBody(record);
  out.write(body.data(), static_cast<std::streamsize>(body.size()));
  if (!out) {
    throw std::runtime_error("WriteFasta: write failed for '" + path + "'");
  }
}

}  // namespace hirgc
