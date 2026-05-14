# GoogleTest is fetched on demand so the project builds out-of-the-box.
include(FetchContent)
FetchContent_Declare(
  googletest
  GIT_REPOSITORY https://github.com/google/googletest.git
  GIT_TAG v1.14.0
)
set(gtest_force_shared_crt ON CACHE BOOL "" FORCE)
FetchContent_MakeAvailable(googletest)

include(GoogleTest)

# Each test binary is its own target so failures are easy to localise.
function(hirgc_add_test name src)
  add_executable(${name} ${src})
  target_link_libraries(${name} PRIVATE hirgc_core GTest::gtest_main)
  gtest_discover_tests(${name})
endfunction()

hirgc_add_test(test_fasta         test_fasta.cpp)
hirgc_add_test(test_kmer_index    test_kmer_index.cpp)
hirgc_add_test(test_encoder       test_encoder.cpp)
hirgc_add_test(test_roundtrip     test_roundtrip.cpp)
