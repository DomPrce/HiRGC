# HiRGC — High-speed and high-Ratio referential Genome Compression

A C++17 reimplementation of HiRGC (Liu et al., 2017,
[*Bioinformatics* 33(21):3364–3372](https://academic.oup.com/bioinformatics/article/33/21/3364/3885699)),
developed as a project for **Bioinformatika 1, 2025/2026** at the
[Faculty of Electrical Engineering and Computing, University of Zagreb](https://www.fer.unizg.hr/predmet/bio1).

HiRGC compresses a target genome by encoding it relative to a similar
reference genome (position/length matches plus literal mismatch runs) and
then applying a second-stage PPMd (7-zip) pass to the resulting streams.
This implementation aims for parity with the original
[yuansliu/HiRGC](https://github.com/yuansliu/HiRGC) in both compression
ratio and runtime.

## Authors

- **Dominik Prce** — `dominik.prce@outlook.com`
- **Ivan Cosic** — `ivancosic2003@gmail.com`

Each function / code block is annotated with `// Author: <name>` indicating
which team member wrote it.

## License

[MIT](LICENSE).

## Requirements

- Linux (tested on Ubuntu 24.04 LTS)
- GCC ≥ 11 or Clang ≥ 14 (C++17)
- CMake ≥ 3.16
- `p7zip-full` (for the second-stage PPMd pass)
- Python ≥ 3.10 (for benchmark scripts only)

Install on Ubuntu/Debian:

```bash
sudo apt-get update
sudo apt-get install -y build-essential cmake p7zip-full python3 python3-pip
pip3 install --user matplotlib pandas numpy
```

Or run the helper script:

```bash
./scripts/install_deps.sh
```

## Build

```bash
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build -j
```

The binary is produced at `build/hirgc`.

## Usage

Compress a target genome against a reference:

```bash
./build/hirgc compress -r reference.fa -t target.fa -o target.hirgc
```

Decompress:

```bash
./build/hirgc decompress -r reference.fa -i target.hirgc -o restored.fa
```

Run `./build/hirgc --help` for the full option list.

## Reproducing the results

```bash
./scripts/install_deps.sh         # one-off dependency install
./scripts/fetch_data.sh           # download E. coli + GRCh38 chromosomes
./scripts/build_baseline.sh       # build original HiRGC for comparison
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release && cmake --build build -j
ctest --test-dir build --output-on-failure
python3 bench/run_all.py          # full benchmark — produces CSV + PNGs
```

Results land in `bench/results/` and figures in `docs/figures/`.

## Repository layout

```
HiRGC/
├── CMakeLists.txt
├── include/hirgc/       # public headers
├── src/                 # implementation
├── tests/               # unit + integration tests (GoogleTest)
├── bench/               # benchmark harness
├── docs/                # LaTeX seminar + Beamer slides
├── scripts/             # data fetch, baseline build, benchmark runner
└── data/                # fetched genomes (gitignored)
```

## Algorithm overview

The full algorithm description, including a worked toy example, is in
[`docs/seminar.pdf`](docs/seminar.pdf). In brief:

1. Index every `k`-mer (default `k = 20`) of the reference into a hash
   table mapping the encoded k-mer to its first position.
2. Walk the target sequence. At each position, look the current k-mer up,
   take each candidate reference position, and extend the longest exact
   match. Emit `(position_delta, length)`.
3. Bases that cannot be matched are emitted to a parallel literal stream.
4. Auxiliary streams capture: line wrapping, lower/upper case, N-stretches,
   and other non-ACGT characters — enough to reconstruct the original FASTA
   byte-for-byte.
5. All streams are passed through `7z` (PPMd) for the final compression.

## References

- Liu Y., Peng H., Wong L., Li J. (2017). *High-speed and high-ratio
  referential genome compression*. **Bioinformatics 33(21)**, 3364–3372.
- 7-Zip — [https://www.7-zip.org/](https://www.7-zip.org/)
- NCBI Assembly — [https://www.ncbi.nlm.nih.gov/assembly/](https://www.ncbi.nlm.nih.gov/assembly/)
