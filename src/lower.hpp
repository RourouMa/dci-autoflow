#pragma once
#include "policy.hpp"
#include <sstream>

namespace dci {
// A sparse triangular transfer onto the free lower columns. Keep a wide
// right-hand side as a shared intermediate. Expanding it at every consumer
// defeats the purpose of compressing the source block.
struct LowerMap {
  // Graph, emission mode and ordinal identify an original generated
  // equation within a fixed code version and evaluation point.
  using Origin = tuple<Graph, bool, int>;
  string signature;
  vector<Graph> labels;
  vector<Row> rules, images;
  int rank = 0;
  size_t hits = 0, uses = 0;
  vector<bool> cached, keep;
  void solve() {
    keep.resize(rank);
    for (int i = rank - 1; i >= 0; --i) {
      Row &image = images[i];
      if (!cached[i]) {
        for (auto [j, v] : rules[i]) {
          if (j <= i)
            throw runtime_error("lower pivot cycle");
          if (j >= rank || keep[j])
            image.emplace_back(j, -v);
          else
            for (auto [k, a] : images[j])
              image.emplace_back(k, -v * a);
        }
        clean(image);
      }
      keep[i] = image.size() > 2;
    }
  }

  // Serialize only the live expression subgraph. The first half contains
  // the defining triangular rows, the second their compressed images.
  void save(const string &path) const {
    ofstream file(path);
    file << "lower-2 " << rank << " " << labels.size() << " " << coord[0].v
         << " " << coord[1].v << "\n"
         << signature << "\n";
    for (auto &g : labels)
      file << g << "\n";
    vector<Tape::Key> out;
    for (int i = 0; i < rank; ++i) {
      for (auto [j, v] : rules[i])
        out.push_back({i, j, v.code});
      for (auto [j, v] : images[i])
        out.push_back({rank + i, j, v.code});
    }
    tape.emit(file, out);
    file.close();
    if (!file)
      throw runtime_error("lower map write");
  }

  // Re-intern portable coefficient expressions on this run's tape. A
  // matching value or first jet at a single point is never a cache key.
  static F read_node(istream &file, const vector<F> &nodes) {
    char op;
    int a, b;
    if (!(file >> op >> a >> b))
      throw runtime_error("short lower program");
    switch (op) {
    case 'x':
      return coord[0];
    case 'y':
      return coord[1];
    case 'c':
      return F(a);
    case '+':
      return nodes.at(a) + nodes.at(b);
    case '-':
      return nodes.at(a) - nodes.at(b);
    case '*':
      return nodes.at(a) * nodes.at(b);
    case '/':
      return inv(nodes.at(a));
    default:
      throw runtime_error("invalid lower program");
    }
  }

  static vector<Row> read_rows(istream &file, int n, int count) {
    int len, size;
    if (!(file >> len >> size) || len < 0 || size < 0)
      throw runtime_error("missing lower program");
    vector<F> nodes;
    for (int k = 0; k < len; ++k)
      nodes.push_back(read_node(file, nodes));
    vector<Row> rows(2 * n);
    for (int k = 0; k < size; ++k) {
      int i, j, c;
      if (!(file >> i >> j >> c) || i < 0 || i >= 2 * n || j <= i % n ||
          j >= count)
        throw runtime_error("invalid lower dependency");
      rows[i].emplace_back(j, nodes.at(c));
    }

    return rows;
  }
  // A complete selection match bypasses pivot search. For a different
  // selection only individually matched triangular subgraphs are usable.
  bool restore(const string &path, bool whole) {
    ifstream file(path);
    string format, key;
    int n, count, x, y;
    if (!(file >> format >> n >> count >> x >> y) || format != "lower-2" ||
        n < 0 || count < n)
      throw runtime_error("invalid lower map");
    if (coord[0].v != x || coord[1].v != y)
      return false;
    file.ignore(numeric_limits<streamsize>::max(), '\n');
    if (!getline(file, key))
      throw runtime_error("missing transfer signature");
    if (whole && (key.empty() || key != signature))
      return false;
    vector<Graph> saved(count);
    for (auto &g : saved)
      if (!(file >> g))
        throw runtime_error("missing lower label");
    if (whole) {
      auto rows = read_rows(file, n, count);
      labels = move(saved);
      rank = n;
      hits = n;
      cached.assign(n, true);
      rules.resize(n);
      images.resize(n);
      for (int i = 0; i < n; ++i) {
        rules[i] = move(rows[i]);
        images[i] = move(rows[n + i]);
      }
      return true;
    }
    unordered_map<Graph, int, Hash> here;
    for (int i = 0; i < int(labels.size()); ++i)
      here.emplace(labels[i], i);
    vector<int> index(count, -1);
    vector<bool> match(count);
    bool overlap = false;
    for (int i = 0; i < count; ++i) {
      auto &g = saved[i];
      auto pos = here.find(g);
      if (pos == here.end())
        continue;
      int j = index[i] = pos->second;
      if (i >= n)
        match[i] = j >= rank;
      else if (j < rank && !cached[j])
        overlap = true;
    }
    if (!overlap)
      return false;
    auto rows = read_rows(file, n, count);
    // Match a closed subgraph bottom-up. A leaf must stay free. Each
    // pivot must have the identical labelled rule AND identical children.
    auto ordered = rules;
    for (auto &r : ordered)
      sort(r.begin(), r.end());
    for (int i = n - 1; i >= 0; --i) {
      int dst = index[i];
      if (dst < 0 || dst >= rank)
        continue;
      auto translate = [&](Row &r) {
        for (auto &[j, v] : r) {
          if (!match[j] || index[j] <= dst)
            return false;
          j = index[j];
        }
        sort(r.begin(), r.end());
        return true;
      };
      if (!translate(rows[i]) ||
          !equal(rows[i].begin(), rows[i].end(), ordered[dst].begin(),
                 ordered[dst].end(), [](auto a, auto b) {
                   return a == b && a.second.code == b.second.code;
                 }))
        continue;
      match[i] = true;
      if (!cached[dst] && translate(rows[n + i])) {
        images[dst] = move(rows[n + i]);
        cached[dst] = true;
        ++hits;
      }
    }
    return false;
  }
};
} // namespace dci
