#pragma once
#include <algorithm>
#include <array>
#include <cstdint>
#include <fstream>
#include <limits>
#include <stdexcept>
#include <unordered_map>
#include <vector>
namespace dci {
struct Tape {
  using Key = std::array<int, 3>;
  struct Hash {
    size_t operator()(Key t) const {
      return (size_t(t[0]) * 1099511628211ULL + uint32_t(t[1])) *
                 0x9e3779b1ULL +
             uint32_t(t[2]);
    }
  };
  std::vector<Key> nodes;
  std::unordered_map<Key, int, Hash> ids;
  bool enabled = false;
  Tape() {
    for (int a : {0, 1, -1})
      append('c', a, 0);
    append('x');
    append('y');
  }
  int append(char op, int a = 0, int b = 0) {
    Key k{op, a, b};
    // Clearing the CSE index never invalidates an already emitted node.
    // This bounds hash-table memory on large selected systems.
    if (ids.size() > 3000000)
      ids.clear();
    if (nodes.size() > 100000000)
      throw std::runtime_error("trace size limit");
    auto [it, fresh] = ids.try_emplace(k, int(nodes.size()));
    if (fresh)
      nodes.push_back(k);
    return it->second;
  }
  int literal(int a) {
    if (a == 0)
      return 0;
    if (a == 1)
      return 1;
    if (a == -1)
      return 2;
    return enabled ? append('c', a) : -1;
  }
  int op(char c, int a, int b = 0) {
    if (!enabled)
      return -1;
    if (a < 0 || b < 0)
      throw std::runtime_error("lost symbolic source");
    if (c == '+' || c == '*')
      if (a > b)
        std::swap(a, b);
    switch (c) {
    case '+':
      if (!a)
        return b;
      break;
    case '-':
      if (!b)
        return a;
      if (a == b)
        return 0;
      break;
    case '*':
      if (!a)
        return 0;
      if (a == 1)
        return b;
      if (a == 2)
        return op('-', 0, b);
      if (nodes[b][0] == '/' && nodes[b][1] == a)
        return 1;
      break;
    case '/':
      if (!a)
        throw std::runtime_error("zero denominator");
      if (a == 1 || a == 2)
        return a;
      if (nodes[a][0] == '/')
        return nodes[a][1];
      break;
    }
    return append(c, a, b);
  }
  // A detached weight loses cancellations with the rest of its row.
  // Keep large expressions inline. Stop at the budget, even for deep DAGs.
  bool inexpensive(int node, unsigned budget = 8192) const {
    std::vector<int> stack{node};
    while (!stack.empty()) {
      auto [op, a, b] = nodes.at(stack.back());
      stack.pop_back();
      if (op == 'c' || op == 'x' || op == 'y')
        continue;
      if (!budget)
        return false;
      --budget;
      stack.push_back(a);
      if (op != '/')
        stack.push_back(b);
    }
    return true;
  }
  void emit(std::ostream &t, const std::vector<Key> &out) const {
    std::vector<int> ren(nodes.size(), -1);
    for (auto v : out)
      ren.at(v[2]) = 0;
    for (int j = int(nodes.size()) - 1; j >= 0; --j)
      if (ren[j] >= 0) {
        auto [c, a, b] = nodes[j];
        if (c == 'c' || c == 'x' || c == 'y')
          continue;
        ren.at(a) = 0;
        if (c != '/')
          ren.at(b) = 0;
      }
    int n = 0;
    for (int &j : ren)
      if (j == 0)
        j = n++;
    t << n << " " << out.size() << "\n";
    for (size_t j = 0; j < nodes.size(); j++)
      if (ren[j] >= 0) {
        auto [c, a, b] = nodes[j];
        if (c != 'c' && c != 'x' && c != 'y') {
          a = ren.at(a);
          b = c == '/' ? 0 : ren.at(b);
        }
        t << char(c) << " " << a << " " << b << "\n";
      }
    for (auto [i, j, k] : out)
      t << i << " " << j << " " << ren.at(k) << "\n";
  }
  void write(const std::vector<Key> &out) const {
    std::ofstream t("circuit.txt");
    emit(t, out);
    t.close();
    if (!t)
      throw std::runtime_error("circuit write failed");
  }
};
inline Tape tape;
} // namespace dci
