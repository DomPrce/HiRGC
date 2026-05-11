# HiRGC Linux verification container.
#
# Build:   docker build -t hirgc-test .
# Run:     docker run --rm hirgc-test
#
# The container ships an Ubuntu 24.04 LTS base + the full toolchain HiRGC
# needs. It builds the project from source and runs the unit-test suite,
# matching exactly what a grader's `git clone && build` would do on Linux.
#
# Authors: Dominik Prce, Ivan Cosic
FROM ubuntu:24.04

ENV DEBIAN_FRONTEND=noninteractive

RUN apt-get update && \
    apt-get install -y --no-install-recommends \
      build-essential \
      cmake \
      git \
      p7zip-full \
      ca-certificates && \
    rm -rf /var/lib/apt/lists/*

WORKDIR /src

# Copy only the build-relevant pieces (data/ and bench/results/ are excluded
# via .dockerignore — they're huge and not needed for the build verification).
COPY CMakeLists.txt LICENSE README.md ./
COPY include/ ./include/
COPY src/     ./src/
COPY tests/   ./tests/
COPY scripts/ ./scripts/

# Configure + build + test in one stage; fail fast on any step.
RUN cmake -S . -B build -DCMAKE_BUILD_TYPE=Release -DHIRGC_BUILD_TESTS=ON && \
    cmake --build build -j && \
    ctest --test-dir build --output-on-failure

# Smoke test of the CLI binary on a tiny synthetic pair.
RUN echo ">ref"                                            > /tmp/ref.fa && \
    echo "ACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGT" >> /tmp/ref.fa && \
    cp /tmp/ref.fa /tmp/tgt.fa && \
    /src/build/hirgc compress   -r /tmp/ref.fa -t /tmp/tgt.fa -o /tmp/out.hirgc && \
    /src/build/hirgc decompress -r /tmp/ref.fa -i /tmp/out.hirgc -o /tmp/restored.fa && \
    diff -q /tmp/tgt.fa /tmp/restored.fa && \
    echo "[ok] Linux verification passed."

CMD ["/src/build/hirgc", "--help"]
