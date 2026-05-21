#!/usr/bin/env bash
# Clone and build the original HiRGC (yuansliu/HiRGC) to use as a baseline
# in benchmarks. Applies a small portability patch for modern GCC.
# Authors: Dominik Prce, Ivan Cosic
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
ROOT="$(cd "${SCRIPT_DIR}/.." && pwd)"
THIRD_PARTY="${ROOT}/third_party"
BASELINE_DIR="${THIRD_PARTY}/HiRGC"

mkdir -p "${THIRD_PARTY}"

if [[ ! -d "${BASELINE_DIR}/.git" ]]; then
  echo "[baseline] cloning yuansliu/HiRGC..."
  git clone --depth 1 https://github.com/yuansliu/HiRGC.git "${BASELINE_DIR}"
else
  echo "[baseline] already cloned at ${BASELINE_DIR}"
fi

cd "${BASELINE_DIR}"

# The 2017 source uses `register` storage class which is removed in C++17.
# Patch by replacing `register ` -> `` in headers and sources, defensively.
echo "[baseline] applying modern-GCC compatibility patch..."
find . -type f \( -name "*.c" -o -name "*.cpp" -o -name "*.h" -o -name "*.hpp" \) \
  -print0 | xargs -0 sed -i.bak -E 's/\bregister[[:space:]]+//g' || true
find . -name '*.bak' -delete

# The bundled 7za is a Linux i386 binary; on macOS we need a shim that
# delegates to the system's 7z. On Linux, this step is a no-op when 7za
# already runs (we leave the original in place).
if file 7za 2>/dev/null | grep -qi 'ELF.*Linux' && ! ./7za 2>/dev/null; then
  echo "[baseline] replacing bundled Linux 7za with shim to system 7z"
  mv 7za 7za.linux.bin
  cat > 7za <<'WRAP'
#!/usr/bin/env bash
exec 7z "$@"
WRAP
  chmod +x 7za
fi

# Some forks ship a top-level Makefile, others ship a `compile.sh`.
if [[ -f Makefile ]]; then
  echo "[baseline] building via make (both compress + decompress targets)"
  make hirgc
  make de_hirgc
elif [[ -f compile.sh ]]; then
  echo "[baseline] building via compile.sh"
  bash compile.sh
else
  echo "[baseline] no Makefile/compile.sh — falling back to direct g++ build"
  g++ -O3 -std=c++11 -o hirgc *.cpp || true
fi

if [[ -x ./hirgc ]]; then
  echo "[baseline] OK: ${BASELINE_DIR}/hirgc"
else
  echo "[baseline] WARNING: could not find a built executable; inspect ${BASELINE_DIR}" >&2
fi
