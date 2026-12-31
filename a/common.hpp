#pragma once
#include "core.hpp"
#include <cstdlib>
#include <string>
#include <thread>
using V = double __attribute__((ext_vector_type(4)));
using Field = vector<V>;
inline int thread_count() {
  const char *env = getenv("OMP_NUM_THREADS");
  if (!env || !*env)
    return 4;
  char *end = nullptr;
  long v = strtol(env, &end, 10);
  if (end == env || *end != '\0')
    return 4;
  if (v < 1)
    return 1;
  if (v > 4)
    return 4;
  return int(v);
}
template <class F> void parallel_for(int n, F task) {
  int nt = thread_count();
  if (nt == 1) {
    for (int j = 0; j < n; j++)
      task(j);
    return;
  }
  vector<thread> pool;
  pool.reserve(nt - 1);
  for (int t = 1; t < nt; t++)
    pool.emplace_back([=, &task] {
      for (int j = n * t / nt; j < n * (t + 1) / nt; j++)
        task(j);
    });
  for (int j = 0; j < n / nt; j++)
    task(j);
  for (auto &t : pool)
    t.join();
}
string name(int n, double gamma) {
  return "pair" + to_string(n) + "_" + to_string(lround(gamma * 10000)) +
         ".bin";
}
