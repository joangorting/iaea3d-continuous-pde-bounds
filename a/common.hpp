#pragma once
#include "core.hpp"
#include <string>
#include <thread>
using V = double __attribute__((ext_vector_type(4)));
using Field = vector<V>;
template <class F> void parallel_for(int n, F task) {
  thread pool[4];
  for (int t = 0; t < 4; t++)
    pool[t] = thread([=, &task] {
      for (int j = n * t / 4; j < n * (t + 1) / 4; j++)
        task(j);
    });
  for (auto &t : pool)
    t.join();
}
string name(int n, double gamma) {
  return "pair" + to_string(n) + "_" + to_string(lround(gamma * 10000)) +
         ".bin";
}
