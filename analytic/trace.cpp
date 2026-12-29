// Adapter for a built RatRacer tree. Its compiled libraries stay external.
// clang-format off
#include <bits/stdc++.h>
#include "ratracer.h"
#include "ratbox.h"
#include "routing.hpp"
// clang-format on

int main(int argc, char **argv) try {
  bool route = argc == 4 && std::string(argv[3]) == "blocks";
  if (argc != 3 && !route)
    return 2;
  std::ifstream source(argv[1]);
  size_t n, m;
  if (!(source >> n >> m) || n > 100000000 || !m)
    throw std::runtime_error("bad trace input");
  dci::Tape circuit;
  circuit.nodes.clear();
  std::vector<dci::Tape::Key> outputs;
  if (route)
    circuit.nodes.reserve(n);
  Tracer tr = tracer_init();
  auto x = tr.var(tr.input("x")), y = tr.var(tr.input("y"));
  std::vector<Value> v;
  v.reserve(n);
  for (size_t i = 0; i < n; i++) {
    char op;
    int a, b;
    if (!(source >> op >> a >> b))
      throw std::runtime_error("short trace");
    if (route)
      circuit.nodes.push_back({op, a, b});
    switch (op) {
    case 'c':
      v.push_back(tr.of_int(a));
      break;
    case 'x':
      v.push_back(x);
      break;
    case 'y':
      v.push_back(y);
      break;
    case '+':
      v.push_back(tr.add(v.at(a), v.at(b)));
      break;
    case '-':
      v.push_back(tr.sub(v.at(a), v.at(b)));
      break;
    case '*':
      v.push_back(tr.mul(v.at(a), v.at(b)));
      break;
    case '/':
      v.push_back(tr.inv(v.at(a)));
      break;
    default:
      throw std::runtime_error("invalid operation");
    }
  }
  for (size_t i = 0; i < m; i++) {
    int r, c, k;
    if (!(source >> r >> c >> k))
      throw std::runtime_error("missing readout");
    std::string name = "A_" + std::to_string(r) + "_" + std::to_string(c);
    tr.add_output(v.at(k), name.c_str());
    if (route)
      outputs.push_back({r, c, k});
  }
  std::vector<Value>().swap(v);
  tr_optimize(tr.t);
  if (route)
    blocks::route(tr.t, circuit, outputs);
  if (!tr.t.noutputs)
    return 0;
  tr_finalize(tr.t, 0, nullptr);
  if (tr_export(tr.t, argv[2]) != 0)
    throw std::runtime_error("trace export failed");
  std::cout << "trace " << n << " outputs " << m << "\n";
} catch (std::exception &e) {
  std::cerr << e.what() << "\n";
  return 1;
}
