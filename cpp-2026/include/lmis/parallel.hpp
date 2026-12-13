// Parallelism over replicates: a pool of jthreads that lasts for one call.
#pragma once

#include "lmis/random.hpp"

#include <atomic>
#include <concepts>
#include <cstdint>
#include <exception>
#include <mutex>
#include <thread>
#include <type_traits>
#include <vector>

namespace lmis {

/// Calls task(0), ..., task(count - 1), each exactly once, on `threads` threads (the caller's
/// included). Indices are handed out one at a time; the first exception is rethrown at the end.
template <class Task>
void parallel_for(std::size_t count, unsigned threads, Task&& task) {
  std::atomic<std::size_t> next{0};
  std::exception_ptr error;
  std::mutex error_mutex;
  const auto work = [&] {
    for (std::size_t i; (i = next.fetch_add(1)) < count;) {
      try {
        task(i);
      } catch (...) {
        const std::scoped_lock lock(error_mutex);
        if (!error) error = std::current_exception();
      }
    }
  };
  {
    std::vector<std::jthread> pool;
    for (unsigned t = 1; t < threads && t < count; ++t) pool.emplace_back(work);
    work();
  }  // the jthreads join here
  if (error) std::rethrow_exception(error);
}

/// Runs task(rng) for `reps` independent replicates and returns the results in replicate order.
/// Replicate r draws from Rng(seed, r), a stream of its own, so the results are bit-identical
/// for any number of threads and any scheduling.
template <class Task>
auto run_replicates(std::size_t reps, std::uint64_t seed, unsigned threads, Task&& task) {
  using Result = std::invoke_result_t<Task&, Rng&>;
  // Each thread stores the results of its replicates, so every result needs an object of its
  // own. The elements of std::vector<bool> are bits of shared words, which threads writing
  // neighbouring results would race on: bool results are collected as bytes and packed after
  // the threads have joined.
  constexpr bool packed = std::same_as<Result, bool>;
  std::vector<std::conditional_t<packed, unsigned char, Result>> results(reps);
  parallel_for(reps, threads, [&](std::size_t r) {
    Rng rng(seed, r);
    results[r] = task(rng);
  });
  if constexpr (packed) return std::vector<bool>(results.begin(), results.end());
  else return results;
}

}  // namespace lmis
