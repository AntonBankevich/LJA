#include "strongly_connected.hpp"

#include <algorithm>
#include <utility>

std::vector<size_t> StronglyConnected(const std::vector<std::vector<size_t>> &succ, size_t &count) {
    size_t n = succ.size();
    const size_t UNSET = size_t(-1);
    std::vector<size_t> index(n, UNSET), low(n, 0), comp(n, UNSET);
    std::vector<bool> on_stack(n, false);
    std::vector<size_t> stack;
    std::vector<std::pair<size_t, size_t>> calls;  // (vertex, next successor position)
    size_t counter = 0;
    count = 0;
    for (size_t start = 0; start < n; start++) {
        if (index[start] != UNSET)
            continue;
        calls.emplace_back(start, 0);
        index[start] = low[start] = counter++;
        stack.push_back(start);
        on_stack[start] = true;
        while (!calls.empty()) {
            size_t v = calls.back().first;
            size_t &pos = calls.back().second;
            if (pos < succ[v].size()) {
                size_t w = succ[v][pos++];
                if (index[w] == UNSET) {
                    index[w] = low[w] = counter++;
                    stack.push_back(w);
                    on_stack[w] = true;
                    calls.emplace_back(w, 0);
                } else if (on_stack[w]) {
                    low[v] = std::min(low[v], index[w]);
                }
                continue;
            }
            if (low[v] == index[v]) {
                while (true) {
                    size_t w = stack.back();
                    stack.pop_back();
                    on_stack[w] = false;
                    comp[w] = count;
                    if (w == v)
                        break;
                }
                count++;
            }
            calls.pop_back();
            if (!calls.empty()) {
                size_t parent = calls.back().first;
                low[parent] = std::min(low[parent], low[v]);
            }
        }
    }
    return comp;
}
