// SPDX-License-Identifier: GPL-3.0-only
#pragma once
#include <string>
#include <utility>
#include <vector>

namespace exact {
// The caller owns leaf order and duplicate handling. Leaf IDs are the
// indices of seqs. Node seqs.size() + i has ordered children result[i].
// GPU is a strict request: unsupported cases raise, never silently switch.
std::vector<std::pair<int,int>> build_tree(const std::vector<std::string>& seqs,
                                           int threads, bool gpu);
}
