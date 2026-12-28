#pragma once
#include "identities.hpp"
namespace dci {
constexpr size_t cover_limit = 600;
int complexity(const Graph &g) {
  int score = 0;
  for (int j = 0; j < g.size(); ++j) {
    int a = g.a[j];
    score += 2 * max(-a, 0) + max(a - 1, 0);
  }
  return score;
}

// Work in the quotient left by all current IBPs. Measure the independent
// directions outside the previously queried set, not just the support size.
struct Residual {
  map<int, Row> pivots;
  void include(Row r) {
    for (auto &[j, a] : r)
      a = F(a.v);
    clean(r);
    while (!r.empty()) {
      int j = r.front().first;
      auto p = pivots.find(j);
      if (p == pivots.end()) {
        unit(r);
        pivots.emplace(j, move(r));
        break;
      }
      add(r, p->second, -r.front().second);
    }
  }
};

// The coordinate exchange is decided by the column order. For proposals
// which exceed the budget, try low-growth candidates before the others.
struct Proposal {
  Graph graph;
  int growth = 0, outward = 0;
  bool unsafe = false;
  auto score() const {
    return tuple(!unsafe, growth, outward, complexity(graph), graph);
  }
};

void supplement(const Graph &g, Set &next, Set &extra) {
  if (!g.l)
    return;
  extra.insert(g);
  nearby(g, next);
  // Move each numerator on an internal line one step toward zero.
  for (int i = 0; i < g.l; i++)
    for (int j = 0; j < i; j++)
      if (g.at(i, 4 + j) < 0) {
        Graph h = g;
        h.add(i, 4 + j, 1);
        next.insert(h.orbit());
      }
}
} // namespace dci
