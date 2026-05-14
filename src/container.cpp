// HiRGC container serialiser / deserialiser.
// Authors: Dominik Prce, Ivan Cosic

#include "hirgc/container.h"

#include <cstdint>
#include <cstdio>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <stdexcept>

namespace hirgc {

namespace {

constexpr char kMagic[7] = {'H', 'I', 'R', 'G', 'C', '1', '\0'};

// Author: Dominik
template <typename T>
void WriteLE(std::ostream& os, T value) {
  // Host is assumed little-endian on every platform we target (x86_64,
  // arm64). A static_assert would need <bit>'s endian which is C++20.
  os.write(reinterpret_cast<const char*>(&value), sizeof(T));
}

// Author: Dominik
template <typename T>
T ReadLE(std::istream& is) {
  T value{};
  is.read(reinterpret_cast<char*>(&value), sizeof(T));
  if (!is) throw std::runtime_error("ReadContainer: truncated input");
  return value;
}

}  // namespace

// Author: Ivan
void WriteContainer(const std::string& path, const EncodedContainer& c) {
  std::ofstream out(path, std::ios::binary);
  if (!out) {
    throw std::runtime_error("WriteContainer: cannot open '" + path + "'");
  }

  out.write(kMagic, sizeof(kMagic));
  WriteLE<std::uint32_t>(out, c.version);
  WriteLE<std::uint32_t>(out, c.kmer_size);

  WriteLE<std::uint64_t>(out, c.target_header.size());
  out.write(c.target_header.data(),
            static_cast<std::streamsize>(c.target_header.size()));

  WriteLE<std::uint64_t>(out, c.target_bases_size);

  // Side-channel
  const auto& sc = c.sidechannel;
  WriteLE<std::uint64_t>(out, sc.default_line_width);
  WriteLE<std::uint64_t>(out, sc.num_sequence_lines);

  WriteLE<std::uint64_t>(out, sc.line_width_overrides.size());
  for (const auto& [idx, width] : sc.line_width_overrides) {
    WriteLE<std::uint64_t>(out, idx);
    WriteLE<std::uint64_t>(out, width);
  }
  WriteLE<std::uint64_t>(out, sc.lowercase_runs.size());
  for (const auto& r : sc.lowercase_runs) {
    WriteLE<std::uint64_t>(out, r.start);
    WriteLE<std::uint64_t>(out, r.length);
  }
  WriteLE<std::uint64_t>(out, sc.n_runs.size());
  for (const auto& r : sc.n_runs) {
    WriteLE<std::uint64_t>(out, r.start);
    WriteLE<std::uint64_t>(out, r.length);
  }
  WriteLE<std::uint64_t>(out, sc.special_chars.size());
  for (const auto& s : sc.special_chars) {
    WriteLE<std::uint64_t>(out, s.position);
    WriteLE<std::uint8_t>(out, static_cast<std::uint8_t>(s.value));
  }

  // Tokens
  WriteLE<std::uint64_t>(out, c.tokens.size());
  for (const auto& tk : c.tokens) {
    WriteLE<std::uint8_t>(out, static_cast<std::uint8_t>(tk.kind));
    if (tk.kind == TokenKind::kMatch) {
      WriteLE<std::int32_t>(out, tk.delta);
      WriteLE<std::uint32_t>(out, tk.length);
    } else {
      WriteLE<std::uint32_t>(out, tk.length);
      out.write(tk.literals.data(),
                static_cast<std::streamsize>(tk.literals.size()));
    }
  }

  if (!out) {
    throw std::runtime_error("WriteContainer: write failed for '" + path + "'");
  }
}

// Author: Ivan
EncodedContainer ReadContainer(const std::string& path) {
  std::ifstream in(path, std::ios::binary);
  if (!in) {
    throw std::runtime_error("ReadContainer: cannot open '" + path + "'");
  }

  char magic[7];
  in.read(magic, sizeof(magic));
  if (!in || std::memcmp(magic, kMagic, sizeof(kMagic)) != 0) {
    throw std::runtime_error("ReadContainer: bad magic in '" + path + "'");
  }

  EncodedContainer c;
  c.version = ReadLE<std::uint32_t>(in);
  if (c.version != 1) {
    throw std::runtime_error("ReadContainer: unsupported version");
  }
  c.kmer_size = ReadLE<std::uint32_t>(in);

  const auto hdr_len = ReadLE<std::uint64_t>(in);
  c.target_header.resize(static_cast<std::size_t>(hdr_len));
  in.read(c.target_header.data(), static_cast<std::streamsize>(hdr_len));

  c.target_bases_size = ReadLE<std::uint64_t>(in);

  auto& sc = c.sidechannel;
  sc.default_line_width = ReadLE<std::uint64_t>(in);
  sc.num_sequence_lines = ReadLE<std::uint64_t>(in);

  const auto n_overrides = ReadLE<std::uint64_t>(in);
  sc.line_width_overrides.reserve(n_overrides);
  for (std::uint64_t i = 0; i < n_overrides; ++i) {
    const auto idx = ReadLE<std::uint64_t>(in);
    const auto w = ReadLE<std::uint64_t>(in);
    sc.line_width_overrides.emplace_back(idx, w);
  }
  const auto n_lower = ReadLE<std::uint64_t>(in);
  sc.lowercase_runs.resize(n_lower);
  for (auto& r : sc.lowercase_runs) {
    r.start = ReadLE<std::uint64_t>(in);
    r.length = ReadLE<std::uint64_t>(in);
  }
  const auto n_n = ReadLE<std::uint64_t>(in);
  sc.n_runs.resize(n_n);
  for (auto& r : sc.n_runs) {
    r.start = ReadLE<std::uint64_t>(in);
    r.length = ReadLE<std::uint64_t>(in);
  }
  const auto n_special = ReadLE<std::uint64_t>(in);
  sc.special_chars.resize(n_special);
  for (auto& s : sc.special_chars) {
    s.position = ReadLE<std::uint64_t>(in);
    s.value = static_cast<char>(ReadLE<std::uint8_t>(in));
  }

  const auto n_tokens = ReadLE<std::uint64_t>(in);
  c.tokens.resize(n_tokens);
  for (auto& tk : c.tokens) {
    const auto kind = ReadLE<std::uint8_t>(in);
    tk.kind = static_cast<TokenKind>(kind);
    if (tk.kind == TokenKind::kMatch) {
      tk.delta = ReadLE<std::int32_t>(in);
      tk.length = ReadLE<std::uint32_t>(in);
    } else if (tk.kind == TokenKind::kLiteral) {
      tk.length = ReadLE<std::uint32_t>(in);
      tk.literals.resize(tk.length);
      in.read(tk.literals.data(), tk.length);
    } else {
      throw std::runtime_error("ReadContainer: unknown token kind");
    }
  }
  return c;
}

// Author: Dominik
// Serialise the small ASCII representation of an integer (no allocations).
namespace {
inline void AppendInt(std::string& out, std::int64_t v) {
  char buf[32];
  int n = std::snprintf(buf, sizeof(buf), "%lld", static_cast<long long>(v));
  out.append(buf, n);
}
}  // namespace

// Author: Ivan
// Write the three-file stream layout used by the production 7z pipeline.
// meta.bin carries the file structure (token kinds + lengths + sidechannel);
// matches.txt is `"<delta> <length>\n"` per match token; literals.txt is
// the raw concatenation of literal bases.
StreamGroup WriteStreamGroup(const std::string& dir,
                             const EncodedContainer& c) {
  namespace fs = std::filesystem;
  fs::path d(dir);
  fs::create_directories(d);

  StreamGroup g;
  g.meta_path = (d / "meta.bin").string();
  g.matches_path = (d / "matches.txt").string();
  g.literals_path = (d / "literals.txt").string();
  g.sidechannel_path = (d / "sidechannel.txt").string();

  // 1) meta.bin — bare structural minimum (header + token kinds/lengths).
  // Sidechannel is in sidechannel.txt; deltas/lengths/literals in their own
  // files. This keeps meta.bin tiny and uniform.
  std::ofstream meta(g.meta_path, std::ios::binary);
  if (!meta) {
    throw std::runtime_error("WriteStreamGroup: cannot open " + g.meta_path);
  }
  meta.write(kMagic, sizeof(kMagic));
  WriteLE<std::uint32_t>(meta, c.version);
  WriteLE<std::uint32_t>(meta, c.kmer_size);
  WriteLE<std::uint64_t>(meta, c.target_header.size());
  meta.write(c.target_header.data(),
             static_cast<std::streamsize>(c.target_header.size()));
  WriteLE<std::uint64_t>(meta, c.target_bases_size);

  // Token structure: for each token, write kind (1 byte) + length (u32).
  WriteLE<std::uint64_t>(meta, c.tokens.size());
  for (const auto& tk : c.tokens) {
    WriteLE<std::uint8_t>(meta, static_cast<std::uint8_t>(tk.kind));
    WriteLE<std::uint32_t>(meta, tk.length);
  }
  if (!meta) {
    throw std::runtime_error("WriteStreamGroup: write failed for meta.bin");
  }
  meta.close();

  // 4) sidechannel.txt — delta-encoded positions in text decimal so PPMd's
  // adaptive model can lock onto a digit-and-newline alphabet. Sections are
  // separated by a single blank line; each section starts with its element
  // count.
  const auto& sc = c.sidechannel;
  std::string side;
  side.reserve(64 + (sc.lowercase_runs.size() + sc.n_runs.size() +
                     sc.line_width_overrides.size() +
                     sc.special_chars.size()) * 16);

  // Line layout.
  AppendInt(side, static_cast<std::int64_t>(sc.default_line_width));
  side.push_back(' ');
  AppendInt(side, static_cast<std::int64_t>(sc.num_sequence_lines));
  side.push_back('\n');

  AppendInt(side, static_cast<std::int64_t>(sc.line_width_overrides.size()));
  side.push_back('\n');
  {
    std::size_t prev = 0;
    for (const auto& [idx, width] : sc.line_width_overrides) {
      AppendInt(side, static_cast<std::int64_t>(idx - prev));
      side.push_back(' ');
      AppendInt(side, static_cast<std::int64_t>(width));
      side.push_back('\n');
      prev = idx;
    }
  }

  AppendInt(side, static_cast<std::int64_t>(sc.lowercase_runs.size()));
  side.push_back('\n');
  {
    std::size_t prev = 0;
    for (const auto& r : sc.lowercase_runs) {
      AppendInt(side, static_cast<std::int64_t>(r.start - prev));
      side.push_back(' ');
      AppendInt(side, static_cast<std::int64_t>(r.length));
      side.push_back('\n');
      prev = r.start;
    }
  }

  AppendInt(side, static_cast<std::int64_t>(sc.n_runs.size()));
  side.push_back('\n');
  {
    std::size_t prev = 0;
    for (const auto& r : sc.n_runs) {
      AppendInt(side, static_cast<std::int64_t>(r.start - prev));
      side.push_back(' ');
      AppendInt(side, static_cast<std::int64_t>(r.length));
      side.push_back('\n');
      prev = r.start;
    }
  }

  AppendInt(side, static_cast<std::int64_t>(sc.special_chars.size()));
  side.push_back('\n');
  {
    std::size_t prev = 0;
    for (const auto& s : sc.special_chars) {
      AppendInt(side, static_cast<std::int64_t>(s.position - prev));
      side.push_back(' ');
      side.push_back(s.value);
      side.push_back('\n');
      prev = s.position;
    }
  }

  std::ofstream side_out(g.sidechannel_path, std::ios::binary);
  side_out.write(side.data(), static_cast<std::streamsize>(side.size()));
  if (!side_out) {
    throw std::runtime_error("WriteStreamGroup: write failed for sidechannel.txt");
  }

  // 2) matches.txt — "<delta> <length>\n" per match token. Pre-size buffer.
  std::string matches_buf;
  matches_buf.reserve(c.tokens.size() * 12);
  for (const auto& tk : c.tokens) {
    if (tk.kind == TokenKind::kMatch) {
      AppendInt(matches_buf, tk.delta);
      matches_buf.push_back(' ');
      AppendInt(matches_buf, tk.length);
      matches_buf.push_back('\n');
    }
  }
  std::ofstream matches(g.matches_path, std::ios::binary);
  matches.write(matches_buf.data(),
                static_cast<std::streamsize>(matches_buf.size()));
  if (!matches) {
    throw std::runtime_error("WriteStreamGroup: write failed for matches.txt");
  }

  // 3) literals.txt — raw concatenated literal bases.
  std::ofstream literals(g.literals_path, std::ios::binary);
  for (const auto& tk : c.tokens) {
    if (tk.kind == TokenKind::kLiteral) {
      literals.write(tk.literals.data(),
                     static_cast<std::streamsize>(tk.literals.size()));
    }
  }
  if (!literals) {
    throw std::runtime_error("WriteStreamGroup: write failed for literals.txt");
  }
  return g;
}

// Author: Dominik
// Parse `matches.txt`: each line is "<delta> <length>" with decimal integers.
namespace {
struct MatchPair {
  std::int32_t delta;
  std::uint32_t length;
};
std::vector<MatchPair> ParseMatches(const std::string& path) {
  std::ifstream in(path, std::ios::binary);
  if (!in) {
    throw std::runtime_error("ReadStreamGroup: cannot open " + path);
  }
  std::vector<MatchPair> out;
  std::string line;
  line.reserve(32);
  while (std::getline(in, line)) {
    if (line.empty()) continue;
    long long d = 0;
    unsigned long long l = 0;
    if (std::sscanf(line.c_str(), "%lld %llu", &d, &l) != 2) {
      throw std::runtime_error("ReadStreamGroup: bad matches.txt line");
    }
    out.push_back({static_cast<std::int32_t>(d),
                   static_cast<std::uint32_t>(l)});
  }
  return out;
}
}  // namespace

// Author: Ivan
EncodedContainer ReadStreamGroup(const std::string& dir) {
  namespace fs = std::filesystem;
  fs::path d(dir);
  const std::string meta_path = (d / "meta.bin").string();
  const std::string matches_path = (d / "matches.txt").string();
  const std::string literals_path = (d / "literals.txt").string();
  const std::string sidechannel_path = (d / "sidechannel.txt").string();

  std::ifstream meta(meta_path, std::ios::binary);
  if (!meta) {
    throw std::runtime_error("ReadStreamGroup: cannot open " + meta_path);
  }

  char magic[7];
  meta.read(magic, sizeof(magic));
  if (!meta || std::memcmp(magic, kMagic, sizeof(kMagic)) != 0) {
    throw std::runtime_error("ReadStreamGroup: bad magic in meta.bin");
  }
  EncodedContainer c;
  c.version = ReadLE<std::uint32_t>(meta);
  if (c.version != 1) {
    throw std::runtime_error("ReadStreamGroup: unsupported version");
  }
  c.kmer_size = ReadLE<std::uint32_t>(meta);

  const auto hdr_len = ReadLE<std::uint64_t>(meta);
  c.target_header.resize(static_cast<std::size_t>(hdr_len));
  meta.read(c.target_header.data(), static_cast<std::streamsize>(hdr_len));
  c.target_bases_size = ReadLE<std::uint64_t>(meta);

  const auto n_tokens = ReadLE<std::uint64_t>(meta);
  c.tokens.resize(n_tokens);
  for (auto& tk : c.tokens) {
    const auto kind = ReadLE<std::uint8_t>(meta);
    tk.kind = static_cast<TokenKind>(kind);
    tk.length = ReadLE<std::uint32_t>(meta);
  }

  // Parse the delta-encoded text sidechannel.
  std::ifstream side_in(sidechannel_path, std::ios::binary);
  if (!side_in) {
    throw std::runtime_error("ReadStreamGroup: cannot open " + sidechannel_path);
  }
  auto& sc = c.sidechannel;
  std::string line;
  auto read_count = [&]() -> std::uint64_t {
    if (!std::getline(side_in, line)) {
      throw std::runtime_error("ReadStreamGroup: sidechannel.txt short");
    }
    return std::stoull(line);
  };
  // Header line: default_line_width num_sequence_lines.
  if (!std::getline(side_in, line)) {
    throw std::runtime_error("ReadStreamGroup: sidechannel.txt missing header");
  }
  {
    unsigned long long w = 0, n = 0;
    if (std::sscanf(line.c_str(), "%llu %llu", &w, &n) != 2) {
      throw std::runtime_error("ReadStreamGroup: bad sidechannel header");
    }
    sc.default_line_width = static_cast<std::size_t>(w);
    sc.num_sequence_lines = static_cast<std::size_t>(n);
  }

  // Line-width overrides — delta-encoded idx, absolute width.
  std::uint64_t n_overrides = read_count();
  sc.line_width_overrides.reserve(n_overrides);
  {
    std::size_t prev = 0;
    for (std::uint64_t i = 0; i < n_overrides; ++i) {
      if (!std::getline(side_in, line)) {
        throw std::runtime_error("ReadStreamGroup: overrides short");
      }
      unsigned long long da = 0, w = 0;
      std::sscanf(line.c_str(), "%llu %llu", &da, &w);
      const std::size_t idx = prev + static_cast<std::size_t>(da);
      sc.line_width_overrides.emplace_back(idx, static_cast<std::size_t>(w));
      prev = idx;
    }
  }

  // Lowercase runs — delta-encoded starts, absolute lengths.
  std::uint64_t n_lower = read_count();
  sc.lowercase_runs.resize(n_lower);
  {
    std::size_t prev = 0;
    for (auto& r : sc.lowercase_runs) {
      if (!std::getline(side_in, line)) {
        throw std::runtime_error("ReadStreamGroup: lowercase runs short");
      }
      unsigned long long da = 0, l = 0;
      std::sscanf(line.c_str(), "%llu %llu", &da, &l);
      r.start = prev + static_cast<std::size_t>(da);
      r.length = static_cast<std::size_t>(l);
      prev = r.start;
    }
  }

  // N-runs — delta-encoded starts, absolute lengths.
  std::uint64_t n_n = read_count();
  sc.n_runs.resize(n_n);
  {
    std::size_t prev = 0;
    for (auto& r : sc.n_runs) {
      if (!std::getline(side_in, line)) {
        throw std::runtime_error("ReadStreamGroup: n runs short");
      }
      unsigned long long da = 0, l = 0;
      std::sscanf(line.c_str(), "%llu %llu", &da, &l);
      r.start = prev + static_cast<std::size_t>(da);
      r.length = static_cast<std::size_t>(l);
      prev = r.start;
    }
  }

  // Special chars — delta-encoded position, then a single character.
  std::uint64_t n_special = read_count();
  sc.special_chars.resize(n_special);
  {
    std::size_t prev = 0;
    for (auto& s : sc.special_chars) {
      if (!std::getline(side_in, line)) {
        throw std::runtime_error("ReadStreamGroup: specials short");
      }
      // The character is at the end of the line; the position is before
      // the trailing space.
      const auto sp = line.rfind(' ');
      if (sp == std::string::npos || sp + 1 >= line.size()) {
        throw std::runtime_error("ReadStreamGroup: bad special char line");
      }
      const auto da = std::stoull(line.substr(0, sp));
      s.position = prev + static_cast<std::size_t>(da);
      s.value = line[sp + 1];
      prev = s.position;
    }
  }

  // Pull match deltas from matches.txt and stitch them into the match tokens.
  const auto match_pairs = ParseMatches(matches_path);
  std::size_t mi = 0;
  for (auto& tk : c.tokens) {
    if (tk.kind == TokenKind::kMatch) {
      if (mi >= match_pairs.size()) {
        throw std::runtime_error("ReadStreamGroup: matches.txt short");
      }
      tk.delta = match_pairs[mi].delta;
      if (match_pairs[mi].length != tk.length) {
        throw std::runtime_error("ReadStreamGroup: length mismatch with meta");
      }
      ++mi;
    }
  }

  // Pull literal payloads from literals.txt using each literal token's length.
  std::ifstream literals(literals_path, std::ios::binary);
  if (!literals) {
    throw std::runtime_error("ReadStreamGroup: cannot open " + literals_path);
  }
  for (auto& tk : c.tokens) {
    if (tk.kind == TokenKind::kLiteral) {
      tk.literals.resize(tk.length);
      literals.read(tk.literals.data(), tk.length);
      if (!literals) {
        throw std::runtime_error("ReadStreamGroup: literals.txt short");
      }
    }
  }
  return c;
}

}  // namespace hirgc
