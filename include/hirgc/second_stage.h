// HiRGC second-stage compression wrapper — invokes the system `7z` binary
// with PPMd as the back-end. We shell out instead of linking against
// libp7zip / liblzma because the original paper does the same (gives
// reproducibility), and because the FER rubric requires the use of 7-zip
// "as described in the article".
//
// Authors: Dominik Prce, Ivan Cosic

#pragma once

#include <string>

namespace hirgc {

// Compress `input_path` -> `output_path` using `7z a -m0=PPMd`. Returns true
// on success. Throws on missing executable.
bool SevenZipCompress(const std::string& input_path,
                      const std::string& output_path);

// Decompress `input_path` (.7z) -> `output_path`. The archive must contain
// exactly one entry, written as `output_path`'s basename.
bool SevenZipDecompress(const std::string& input_path,
                        const std::string& output_path);

// Compress every file inside `source_dir` into `output_path` as a single 7z
// archive. Uses non-solid mode so each file gets its own PPMd model, which
// is the central reason we split our streams across files in the first
// place.
bool SevenZipCompressDir(const std::string& source_dir,
                         const std::string& output_path);

// Extract every file from the archive at `input_path` into `target_dir`,
// creating it if needed.
bool SevenZipExtractDir(const std::string& input_path,
                        const std::string& target_dir);

// Probe for a usable 7z binary on PATH. Returns the executable name or an
// empty string when not found. Cached on first call.
const std::string& SevenZipExecutable();

}  // namespace hirgc
