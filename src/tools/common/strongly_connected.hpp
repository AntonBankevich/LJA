#pragma once

#include <cstddef>
#include <vector>

//    Strongly connected components (Tarjan, iterative) of the graph on 0..n-1 with successor lists succ: returns the
//    component of every vertex and sets count to the number of components.
std::vector<size_t> StronglyConnected(const std::vector<std::vector<size_t>> &succ, size_t &count);
