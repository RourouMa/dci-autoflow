#pragma once
#include "../src/tape.hpp"

// Estimate complexity on the optimized, still single-assignment RatRacer
// instructions. Before saturation degree bounds both numerator and denominator.
// This saturating score is for dispatch only, never for accepting a result.
namespace blocks {
using namespace std;
using Key = dci::Tape::Key;
struct Cost {
  unsigned ops = 0, degree = 0;
};
constexpr unsigned cap = 65535;
Cost combine(Cost a, Cost b = {}) {
  return {min(cap, a.ops + b.ops + 1), min(cap, a.degree + b.degree)};
}
vector<Cost> costs(Trace &tr) {
  vector<Cost> score(tr.nextloc);
  size_t loc = tr.nfinlocations;
  CODE_PAGEITER_BEGIN(tr.code, 0)
  HIOP_ITER_BEGIN(PAGE, PAGEEND)
  Cost &out = score.at(loc++);
  switch (OP) {
  case HOP_INT:
  case HOP_NEGINT:
  case HOP_BIGINT:
  case HOP_NOP:
  case HOP_HALT:
    break;
  case HOP_VAR:
    out = {0, 1};
    break;
  case HOP_COPY:
    out = score.at(A);
    break;
  case HOP_INV:
  case HOP_NEGINV:
  case HOP_NEG:
    out = combine(score.at(A));
    break;
  case HOP_ADD:
  case HOP_SUB:
  case HOP_MUL:
    out = combine(score.at(A), score.at(B));
    break;
  case HOP_ADDMUL:
    out = combine(score.at(A), combine(score.at(B), score.at(C)));
    break;
  default:
    out = {cap, cap};
  }
  HIOP_ITER_END(PAGE, PAGEEND)
  CODE_PAGEITER_END()
  vector<Cost> result;
  for (size_t k = 0; k < tr.noutputs; ++k)
    result.push_back(score.at(tr.outputs[k]));
  return result;
}
vector<int> levels(const string &file) {
  ifstream in(file);
  if (!in)
    throw runtime_error("missing " + file);
  vector<int> result;
  string line;
  while (getline(in, line))
    result.push_back(stoi(line));
  return result;
}
struct Block {
  int id = 0;
  unsigned maxOps = 0, maxDegree = 0, nativeOps = 0, work = 0;
  bool small() const {
    return maxOps <= 768 && maxDegree <= 96 && nativeOps <= 4096 &&
           work <= 4096;
  }
};
// Within each output row keep maps, weights, inputs and connection
// columns separate. A tile covers at most eight adjacent columns of
// the same loop order. Prune the other backend's graph in each route.
void route(Trace &tr, dci::Tape &circuit, const vector<Key> &outputs) {
  auto basis = levels("basis.txt"), lower = levels("sources.txt");
  int n = basis.size(), rows = 2 * n + 3 * levels("probes.txt").size();
  auto score = costs(tr);
  using Tile = tuple<int, string, int, int>;
  map<Tile, Block> table;
  vector<Block *> blocks;
  vector<unsigned short> work;
  work.reserve(circuit.nodes.size());
  for (auto [op, a, b] : circuit.nodes) {
    unsigned w = 0;
    if (op != 'x' && op != 'y' && op != 'c')
      w = 1u + work.at(a) + (op == '/' ? 0 : work.at(b));
    work.push_back(min(cap, w));
  }
  ofstream plan("blocks.tsv");
  plan << "row\tcolumn\tblock\trole\tloops\toperations\tdegree_score\tinput_"
          "cost\tbackend\n";
  vector<Tile> keys;
  for (size_t k = 0; k < outputs.size(); ++k) {
    auto [r, c, j] = outputs[k];
    if (r < 0 || r >= rows + int(lower.size()) || c < 0 ||
        (r >= rows && c >= n))
      throw runtime_error("invalid coefficient coordinates");
    string role = r >= rows
                      ? "map"
                      : (c >= n ? "weight" : (r >= 2 * n ? "probe" : "matrix"));
    int loop = c < n ? basis.at(c) : lower.at(c - n);
    keys.emplace_back(r, role, loop, (c < n ? c : c - n) / 8);
    auto &tile =
        table.try_emplace(keys.back(), Block{int(table.size())}).first->second;
    tile.maxOps = max(tile.maxOps, score.at(k).ops);
    tile.maxDegree = max(tile.maxDegree, score.at(k).degree);
    tile.nativeOps = max(tile.nativeOps, unsigned(work.at(j)));
    tile.work += score[k].ops;
    blocks.push_back(&tile);
  }
  vector<ssize_t> keep(outputs.size(), -1);
  vector<Key> direct;
  size_t count = 0;
  for (size_t k = 0; k < outputs.size(); ++k) {
    auto [r, c, j] = outputs[k];
    const auto &block = *blocks[k];
    if (block.small())
      direct.push_back(outputs[k]);
    else
      keep[k] = count++;
    plan << r << '\t' << c << '\t' << block.id << '\t' << get<1>(keys[k])
         << '\t' << get<2>(keys[k]) << '\t' << score[k].ops << '\t'
         << score[k].degree << '\t' << work[j] << '\t'
         << (block.small() ? "direct" : "firefly") << '\n';
  }
  plan.close();
  if (!plan)
    throw runtime_error("block manifest write");
  ofstream small("direct.txt");
  circuit.emit(small, direct);
  small.close();
  if (!small)
    throw runtime_error("direct slice write");
  tr_map_outputs(tr, keep.data());
  if (count)
    tr_opt_erase_dead_code(tr, 0, nullptr);
  cout << "blocks " << table.size() << " direct " << direct.size()
       << " firefly " << count << "\n";
}
} // namespace blocks
