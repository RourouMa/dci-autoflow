// Exercise the production engine on small, known row spaces.
#define main dci_engine_main
#include "../src/search.cpp"
#undef main
#include <cassert>

Graph label(int i) {
  Graph g;
  g.l = 1;
  g.a[0] = i;
  return g;
}

void incremental_test() {
  tape.enabled = false;
  System s;
  s.collect = true;
  for (int i = 0; i < 21; ++i)
    s.pool.graphs.push_back(label(i));
  // The last label is free throughout. Each extension consumes a former
  // free column by travelling through an already frozen block.
  for (int i = 16; i <= 20; ++i)
    s.prefer.insert(label(i));
  for (int i = 0; i < 16; ++i)
    s.equations.push_back({{i, 1}, {16, F(i + 1)}, {20, coord[0]}});
  s.sparse();
  assert(s.rank == 16 && s.prefix == 0);
  s.equations.push_back({{0, 1}, {17, coord[1]}});
  s.equations.push_back({{1, 2}, {18, 1}});
  s.sparse();
  assert(s.kept == 16 && s.rank == 18 && s.prefix == 16);
  s.pool.graphs.push_back(label(21));
  s.equations.push_back({{0, 2}, {1, 1}, {21, 1}});
  s.equations.push_back({{0, 1}, {17, coord[1]}}); // dependent
  s.sparse();
  assert(s.kept == 18 && s.rank == 19 && s.prefix == 18);
  s.audit();
  System full;
  full.pool = s.pool;
  full.equations = s.equations;
  for (int i = s.rank; i < int(s.order.size()); ++i)
    full.prefer.insert(s.pool.graphs[s.order[i]]);
  full.sparse();
  assert(s.rank == full.rank);
  for (int i = 0; i < int(s.id.size()); ++i) {
    Row q{{i, 1}};
    auto a = s.project(q), b = full.project(q);
    sort(a.begin(), a.end());
    sort(b.begin(), b.end());
    assert(a == b);
    System selected;
    selected.pool = s.pool;
    selected.prefer = full.prefer;
    for (int j : s.locate({q}))
      selected.equations.push_back(s.equations.at(j));
    // Every selected row must suffice to generate q - its full answer.
    selected.sparse();
    assert(selected.project(sum_rows(q, a, F(-1))).empty());
  }
  for (int i = 0; i < 3; ++i)
    s.equations.push_back(s.equations[0]);
  s.sparse();
  assert(s.prefix == 0 && s.rank == full.rank && s.blocks.size() == 1);
}

LowerMap make_map(F x) {
  LowerMap m;
  m.rank = 2;
  m.cached.resize(2);
  m.images.resize(2);
  m.labels = {label(0), label(1), label(2), label(3)};
  m.rules = {{{1, x}, {2, coord[1]}}, {{3, x}}};
  return m;
}
void lower_test() {
  tape.enabled = true;
  F x = coord[0];
  auto m = make_map(x);
  m.solve();
  m.save("test.cache");
  auto n = make_map(x);
  swap(n.labels[2], n.labels[3]);
  n.rules[0][1].first = 3;
  n.rules[1][0].first = 2;
  n.restore("test.cache", false);
  n.solve();
  assert(n.hits == 2);
  assert((n.images[0] == Row{{2, x * x}, {3, -coord[1]}}));
  // Identical first jet at the anchor, different symbolic expression.
  F a = x - F(x.v);
  auto changed = make_map(x);
  changed.rules[1][0].second = x + a * a;
  assert(changed.rules[1][0].second == x);
  changed.restore("test.cache", false);
  assert(changed.hits == 0); // the ancestor is invalidated too
  auto leaf = make_map(x);
  leaf.labels[2] = label(7);
  leaf.restore("test.cache", false);
  assert(leaf.hits == 1 && leaf.cached[1]);
  auto dense = make_map(x);
  dense.labels.push_back(label(4));
  dense.rules[1] = {{2, 1}, {3, x}, {4, 1}};
  dense.solve();
  assert(dense.keep[1] && dense.images[0].size() == 2);
}
int main() {
  coord[0] = variable(11, 0);
  coord[1] = variable(17, 1);
  incremental_test();
  lower_test();
}
