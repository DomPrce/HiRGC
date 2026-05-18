// HiRGC — 7-zip second-stage wrapper implementation.
// Authors: Dominik Prce, Ivan Cosic

#include "hirgc/second_stage.h"

#include <array>
#include <cstdio>
#include <cstdlib>
#include <filesystem>
#include <stdexcept>

namespace hirgc {

namespace fs = std::filesystem;

namespace {

// Author: Ivan
// Run a shell command, return its exit status. We deliberately use the
// portable `std::system` (paper-compliant) rather than a posix-only popen
// pipeline.
int Run(const std::string& cmd) { return std::system(cmd.c_str()); }

// Author: Dominik
bool ExecutableExists(const char* name) {
  // `command -v` is POSIX and works on every supported shell.
  const std::string probe = std::string{"command -v "} + name + " >/dev/null 2>&1";
  return std::system(probe.c_str()) == 0;
}

}  // namespace

// Author: Ivan
const std::string& SevenZipExecutable() {
  static std::string cached = []() -> std::string {
    for (const char* candidate : {"7z", "7zz", "7za"}) {
      if (ExecutableExists(candidate)) return candidate;
    }
    return std::string{};
  }();
  return cached;
}

// Author: Ivan
bool SevenZipCompress(const std::string& input_path,
                      const std::string& output_path) {
  const std::string& exe = SevenZipExecutable();
  if (exe.empty()) {
    throw std::runtime_error(
        "SevenZipCompress: no 7z executable on PATH (install p7zip-full)");
  }
  // -t7z      : 7z container
  // -m0=PPMd  : PPMd (text-friendly, matches the original HiRGC paper)
  // -mmem=192m: PPMd memory budget
  // -mo=8     : PPMd model order
  // -mx=9     : ultra compression
  // -y        : assume yes on all prompts
  // -bso0 -bsp0: quiet stdout
  std::error_code ec;
  fs::remove(output_path, ec);  // 7z appends when target exists

  const std::string cmd = exe + " a -t7z -m0=PPMd -mmem=192m -mo=8 -mx=9 -y -bso0 -bsp0 " +
                          "\"" + output_path + "\" \"" + input_path + "\"";
  return Run(cmd) == 0;
}

// Author: Dominik
// Compress every regular file inside `source_dir` into one archive at
// `output_path`. Uses non-solid mode (`-ms=off`) so each input file gets its
// own PPMd model — this is the central win versus packing one big binary
// container, because PPMd's adaptive model handles a homogeneous symbol
// distribution far better than a mixed one.
bool SevenZipCompressDir(const std::string& source_dir,
                         const std::string& output_path) {
  const std::string& exe = SevenZipExecutable();
  if (exe.empty()) {
    throw std::runtime_error(
        "SevenZipCompressDir: no 7z executable on PATH");
  }
  std::error_code ec;
  fs::remove(output_path, ec);
  // `cd <dir> && 7z a out.7z *` ensures files end up in the archive at their
  // bare names (no leading path), which simplifies extraction.
  const std::string cmd =
      "(cd \"" + source_dir + "\" && " + exe +
      " a -t7z -m0=PPMd -mmem=192m -mo=8 -mx=9 -ms=off -y -bso0 -bsp0 \"" +
      output_path + "\" *)";
  return Run(cmd) == 0;
}

// Author: Dominik
bool SevenZipExtractDir(const std::string& input_path,
                        const std::string& target_dir) {
  const std::string& exe = SevenZipExecutable();
  if (exe.empty()) {
    throw std::runtime_error("SevenZipExtractDir: no 7z executable on PATH");
  }
  std::error_code ec;
  fs::create_directories(target_dir, ec);
  const std::string cmd = exe + " x -y -bso0 -bsp0 -o\"" + target_dir +
                          "\" \"" + input_path + "\"";
  return Run(cmd) == 0;
}

// Author: Ivan
bool SevenZipDecompress(const std::string& input_path,
                        const std::string& output_path) {
  const std::string& exe = SevenZipExecutable();
  if (exe.empty()) {
    throw std::runtime_error(
        "SevenZipDecompress: no 7z executable on PATH (install p7zip-full)");
  }
  // 7z extracts to the original entry name; we extract to a temp directory
  // and then rename to the caller's requested path.
  const fs::path output = output_path;
  const fs::path tmpdir = fs::temp_directory_path() /
                          ("hirgc_extract_" + std::to_string(std::rand()));
  std::error_code ec;
  fs::create_directories(tmpdir, ec);

  const std::string cmd = exe + " x -y -bso0 -bsp0 -o\"" + tmpdir.string() + "\" \"" +
                          input_path + "\"";
  if (Run(cmd) != 0) {
    fs::remove_all(tmpdir, ec);
    return false;
  }

  // Locate the single regular file in `tmpdir`.
  fs::path produced;
  for (auto& entry : fs::directory_iterator(tmpdir)) {
    if (entry.is_regular_file()) {
      produced = entry.path();
      break;
    }
  }
  if (produced.empty()) {
    fs::remove_all(tmpdir, ec);
    return false;
  }

  fs::remove(output, ec);
  fs::rename(produced, output, ec);
  if (ec) {
    // Cross-device fallback.
    fs::copy_file(produced, output, fs::copy_options::overwrite_existing, ec);
    fs::remove(produced, ec);
  }
  fs::remove_all(tmpdir, ec);
  return true;
}

}  // namespace hirgc
