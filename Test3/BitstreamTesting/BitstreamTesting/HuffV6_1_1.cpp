#include <vector>
#include <array>
#include <algorithm>
#include <iostream>
#include <immintrin.h>
#include "defines.h"
#include "Opt_1_3_4.h"
using namespace std;


#define LOOKUP_BITS 12
#define LOOKUP_SIZE (1 << LOOKUP_BITS)
#define LOOKUP_MASK (LOOKUP_SIZE - 1)


// Fast optimal CQH constructor, embedded for a single-file replacement. Requires C++20.
#ifndef FAST_OPTIMAL_CQH_EMBEDDED_20261126
#define FAST_OPTIMAL_CQH_EMBEDDED_20261126
// Begin embedded chunked_huffman.hpp
// Exact canonical code lengths with an exact k-bit length lookup.
// Input: positive frequencies in decreasing order. Output order is the same.
// See ../implicit_frontier_research.md for the recurrence and proof.
#include <algorithm>
#include <bit>
#include <chrono>
#include <cstdint>
#include <limits>
#include <numeric>
#include <queue>
#include <stdexcept>
#include <utility>
#include <vector>

namespace chunked_huffman {
    using Cost = std::int64_t;
    using Index = std::uint32_t;

    struct Stats {
        std::uint64_t nodes = 0, states = 0, forest_probes = 0, promotion_probes = 0, promotion_rows = 0;
        std::uint64_t pieces = 0, sparse_nodes = 0, dense_nodes = 0;
        std::uint64_t price_nodes = 0, price_evaluations = 0, slack_expansion = 0;
        std::uint64_t active_budgets_before = 0, active_budgets_after = 0;
        std::uint64_t price_groups = 0;
        double huffman_ms = 0, forest_ms = 0, promotion_ms = 0, reconstruction_ms = 0;
        double price_ms = 0;
        Cost huffman_bits = 0;
        Cost selected_price = 0, price_slack = 0, price_lower_bound = 0;
        Cost allocation_lower_bound = 0;
    };
    struct Result {
        Cost bits = 0;
        std::vector<unsigned> lengths;
        Index endpoint = 0, flat_capacity = 0;
        bool huffman_certificate = false;
        bool single_exception_frontier = false;
        bool exception_prefix_frontier = false;
        bool bounded_ratio_frontier = false;
        bool bounded_tail_frontier = false;
        bool price_slack_frontier = false;
        bool price_certificate = false;
        bool multi_price_certificate = false;
        Index maximum_group = 0;
        Index exceptional_prefix = 0;
        Stats stats;
    };

    namespace detail {
        using Clock = std::chrono::steady_clock;
        inline double elapsed(Clock::time_point start) {
            return std::chrono::duration<double, std::milli>(Clock::now() - start).count();
        }

        // Symbolic infinite penalties keep SMAWK's concave extension exact without
        // multiplying a large frequency by a large invalid-column distance.
        struct Score {
            int valid_distance;
            Cost value;
            bool operator<(const Score& other) const {
                return valid_distance < other.valid_distance ||
                    (valid_distance == other.valid_distance && value < other.value);
            }
        };

        template<class Evaluate>
        std::vector<Index> smawk(const std::vector<Index>& rows,
            const std::vector<Index>& columns,
            const Evaluate& evaluate) {
            if (rows.empty()) return {};
            std::vector<Index> reduced;
            reduced.reserve(std::min(rows.size(), columns.size()));
            for (Index column : columns) {
                while (!reduced.empty()) {
                    Index row = rows[reduced.size() - 1];
                    if (evaluate(row, column) < evaluate(row, reduced.back())) break;
                    reduced.pop_back();
                }
                if (reduced.size() < rows.size()) reduced.push_back(column);
            }
            std::vector<Index> odd_rows;
            odd_rows.reserve(rows.size() / 2);
            for (std::size_t i = 1; i < rows.size(); i += 2) odd_rows.push_back(rows[i]);
            auto odd = smawk(odd_rows, reduced, evaluate);
            std::vector<Index> choices(rows.size());
            for (std::size_t i = 0; i < odd.size(); ++i) choices[2 * i + 1] = odd[i];
            std::size_t begin = 0;
            for (std::size_t i = 0; i < rows.size(); i += 2) {
                std::size_t end = reduced.size() - 1;
                if (i + 1 < rows.size()) {
                    end = begin;
                    while (reduced[end] != choices[i + 1]) ++end;
                }
                std::size_t best = begin;
                auto best_value = evaluate(rows[i], reduced[begin]);
                for (std::size_t j = begin + 1; j <= end; ++j) {
                    auto value = evaluate(rows[i], reduced[j]);
                    if (!(value < best_value)) { best = j; best_value = value; }
                }
                choices[i] = reduced[best];
                begin = end;
            }
            return choices;
        }

        inline std::vector<Index> indices(Index first, Index count) {
            std::vector<Index> answer(count);
            std::iota(answer.begin(), answer.end(), first);
            return answer;
        }

        struct HuffmanProbe { Cost bits; std::vector<unsigned> lengths; };
        // Minimum extra cost of an unrestricted binary forest with a roots.
        // This relaxes the flat-subtree constraint and is a lower bound for T[a].
        inline std::vector<Cost> huffman_forest_bounds(const std::vector<Cost>& weights, Index capacity) {
            Index n = static_cast<Index>(weights.size()), leaf = n, head = 0;
            std::vector<Cost> internal; internal.reserve(n - 1);
            std::vector<Cost> costs(capacity + 1, 0); Cost total = 0;
            for (Index merged = 1; merged < n; ++merged) {
                auto pop = [&]() {
                    if (leaf && (head == internal.size() || weights[leaf - 1] <= internal[head]))return weights[--leaf];
                    return internal[head++];
                    };
                Cost a = pop(), b = pop(), weight = a + b; internal.push_back(weight); total += weight;
                Index roots = n - merged; if (roots <= capacity)costs[roots] = total;
            }
            return costs;
        }
        inline HuffmanProbe huffman_probe(const std::vector<Cost>& weights, unsigned k) {
            Index n = static_cast<Index>(weights.size());
            if (n == 1)return { weights[0],{1} };
            std::vector<Cost> internal(n - 1);
            std::vector<Index> parent(2 * std::size_t(n) - 1, 0);
            Index leaf = n, head = n;
            for (Index next = n; next < 2 * n - 1; ++next) {
                auto pop = [&]() {
                    if (leaf && (head == next || weights[leaf - 1] <= internal[head - n]))return --leaf;
                    return head++;
                    };
                Index a = pop(), b = pop();
                internal[next - n] = (a < n ? weights[a] : internal[a - n]) + (b < n ? weights[b] : internal[b - n]);
                parent[a] = parent[b] = next;
            }
            parent.back() = 0;
            for (std::size_t i = parent.size() - 1; i > 0; --i)parent[i - 1] = parent[parent[i - 1]] + 1;
            unsigned maximum = 0;
            for (Index i = 0; i < n; ++i)maximum = std::max(maximum, parent[i]);
            std::vector<Index> counts(maximum + 1, 0);
            for (Index i = 0; i < n; ++i)++counts[parent[i]];
            bool fits = maximum <= k + std::bit_width(n - 1);
            for (unsigned length = k + 1; fits && length < maximum; ++length)
                if (counts[length] % (std::uint64_t{ 1 } << (length - k)))fits = false;
            HuffmanProbe result{ 0,{} };
            if (fits)result.lengths.reserve(n);
            Index i = 0;
            for (unsigned length = 1; length <= maximum; ++length) {
                for (Index j = 0; j < counts[length]; ++j)result.bits += weights[i++] * length;
                if (fits)result.lengths.insert(result.lengths.end(), counts[length], length);
            }
            return result;
        }

        struct Frontier {
            std::vector<Cost> costs;
            std::vector<Index> endpoints;
            std::pair<Cost, Index> get(Index budget) const {
                if (budget == 0) return { std::numeric_limits<Cost>::max(), 0 };
                std::size_t i = std::min<std::size_t>(budget, costs.size()) - 1;
                return { costs[i], endpoints[i] };
            }
        };

        inline Frontier single_exception(const std::vector<Cost>& weights,
            const std::vector<Cost>& prefix, Index capacity) {
            Index n = static_cast<Index>(weights.size());
            unsigned depth = std::bit_width(n - 1);
            Frontier f;
            f.costs.assign(capacity, depth * prefix.back());
            f.endpoints.assign(capacity, Index{ 1 } << depth);
            Cost common = weights.back();
            for (Index a = 2; a <= capacity; ++a)for (Index q = 1; q < n; q *= 2) {
                unsigned j = std::bit_width(q) - 1;
                Index remaining = n - q, endpoint;
                Cost value;
                if (remaining <= std::uint64_t(a - 1) * q) {
                    value = j * prefix.back(); endpoint = ((n + q - 1) / q) * q;
                }
                else {
                    unsigned tail_depth = std::bit_width(remaining / (a - 1)) - 1;
                    Index size = Index{ 1 } << tail_depth;
                    Index small = 2 * (a - 1) - (remaining + size - 1) / size;
                    Cost uniform = Cost(tail_depth + 1) * remaining - Cost(size) * small;
                    value = j * (weights[0] + Cost(q - 1) * common) + common * uniform;
                    endpoint = q + ((remaining + size - 1) / size) * size;
                }
                if (value < f.costs[a - 1]) { f.costs[a - 1] = value; f.endpoints[a - 1] = endpoint; }
            }
            return f;
        }

        inline std::pair<Cost, Index> uniform_flat(Index n, Index a) {
            if (n <= a)return { 0,n };
            unsigned j = std::bit_width(n / a) - 1;
            Index size = Index{ 1 } << j, blocks = (n + size - 1) / size;
            return { Cost(j + 1) * n - Cost(size) * (2 * a - blocks),blocks * size };
        }

        // Exact residue-node cost when every remaining real frequency is common.
        // At q>1 the smallest group is q/2, while the endpoint remains a multiple
        // of q relative to r. This last alignment matters even for a partial tail.
        inline std::pair<Cost, Index> uniform_residue(Index q, Index r, Index n, Index a, Cost common) {
            Index remaining = n - r;
            if (q == 1) { auto [value, N] = uniform_flat(remaining, a); return { common * value,r + N }; }
            Index blocks = (remaining + q - 1) / q;
            if (a >= blocks) {
                Cost uncovered = remaining - std::min<std::uint64_t>(remaining, std::uint64_t(a - blocks) * q);
                return { common * uncovered,r + blocks * q };
            }
            auto [value, N] = uniform_flat(remaining, a);
            return { common * (value - Cost(std::bit_width(q) - 2) * remaining),r + N };
        }

        // p arbitrary leading frequencies, then a uniform tail. The temporary
        // relaxation lets full groups occur in any order; canonical reassignment
        // proves equality of the optima. See exception_prefix_research.md.
        inline Frontier exception_prefix(const std::vector<Cost>& weights,
            const std::vector<Cost>& prefix,
            Index p, Index capacity, Stats& stats) {
            Index n = static_cast<Index>(weights.size());
            Cost common = weights.back();
            if (!p) {
                Frontier out;
                for (Index a = 1; a <= capacity; ++a) {
                    auto [v, N] = uniform_flat(n, a); out.costs.push_back(common * v); out.endpoints.push_back(N);
                }
                return out;
            }
            std::vector<Frontier> dp(p);
            for (Index i = p; i > 0;) {
                --i; Index remaining = n - i, last = std::min(capacity, remaining);
                unsigned depth = std::bit_width(remaining - 1);
                auto& out = dp[i];
                out.costs.assign(last, depth * (prefix.back() - prefix[i]));
                out.endpoints.assign(last, Index{ 1 } << depth);
                for (Index a = 2; a <= last; ++a)for (Index q = 1; q < remaining; q *= 2) {
                    ++stats.forest_probes;
                    Index at = i + q, endpoint; Cost tail;
                    if (at >= p) {
                        auto [v, N] = uniform_flat(n - at, a - 1); tail = common * v; endpoint = N;
                    }
                    else {
                        auto [v, N] = dp[at].get(a - 1); tail = v; endpoint = N;
                    }
                    Cost value = (std::bit_width(q) - 1) * (prefix[at] - prefix[i]) + tail;
                    if (value < out.costs[a - 1]) { out.costs[a - 1] = value; out.endpoints[a - 1] = q + endpoint; }
                }
                stats.states += last;
            }
            return std::move(dp[0]);
        }

        class Forest {
            const std::vector<Cost>& prefix;
            Index n, capacity;
            Cost total;
            Stats& stats;
        public:
            Forest(const std::vector<Cost>& p, Index cap, Stats& s)
                : prefix(p), n(static_cast<Index>(p.size() - 1)), capacity(cap),
                total(p.back()), stats(s) {
            }

            Frontier visit(Index q, Index r) {
                ++stats.nodes;
                Index m = (n - r + q - 1) / q;
                if (q > 1 && m <= 2) {
                    Cost mass = total - prefix[r];
                    Frontier f;
                    if (m == 1) {
                        f.costs = { mass, 0 };
                    }
                    else {
                        f.costs = { 2 * mass, mass, total - prefix[r + q], 0 };
                    }
                    f.costs.resize(std::min<std::size_t>(capacity, f.costs.size()));
                    f.endpoints.assign(f.costs.size(), r + m * q);
                    stats.states += f.costs.size();
                    return f;
                }
                if (q == 1 && n == 1) return { {0}, {1} };
                auto left = visit(2 * q, r);
                auto right = visit(2 * q, r + q);
                Index child_last = std::min(capacity, m);
                Frontier child;
                child.costs.resize(child_last);
                child.endpoints.resize(child_last);
                for (Index a = 1; a <= child_last; ++a) {
                    auto l = left.get(a), rr = right.get(a - 1);
                    auto best = l.first <= rr.first ? l : rr;
                    child.costs[a - 1] = best.first;
                    child.endpoints[a - 1] = best.second;
                }
                if (q == 1) return child;
                Index last = std::min(capacity, 2 * m);
                // Small subproblems dominate the node count. A direct tight loop
                // avoids SMAWK's temporary allocations here. The fixed threshold
                // leaves the asymptotic linear-per-node bound unchanged.
                if (last <= 16) {
                    Frontier out;
                    out.costs.resize(last); out.endpoints.resize(last);
                    for (Index row = 1; row <= last; ++row) {
                        Cost best = std::numeric_limits<Cost>::max();
                        Index choice = 1;
                        for (Index column = 1; column <= std::min(row, child_last); ++column) {
                            ++stats.forest_probes;
                            auto position = std::min<std::uint64_t>(n, r + std::uint64_t(row - column) * q);
                            Cost value = child.costs[column - 1] + total - prefix[position];
                            if (value <= best) { best = value; choice = column; }
                        }
                        out.costs[row - 1] = best; out.endpoints[row - 1] = child.endpoints[choice - 1];
                    }
                    stats.states += last;
                    return out;
                }
                auto rows = indices(1, last), columns = indices(1, child_last);
                Cost baseline = total - prefix[r];
                auto evaluate = [&](Index row, Index column) -> Score {
                    ++stats.forest_probes;
                    if (row < column)
                        return { -static_cast<int>(column - row), -child.costs[column - 1] - baseline };
                    auto position = std::min<std::uint64_t>(n, r + std::uint64_t(row - column) * q);
                    return { 0, -child.costs[column - 1] - total + prefix[position] };
                    };
                auto choices = smawk(rows, columns, evaluate);
                Frontier out;
                out.costs.resize(last);
                out.endpoints.resize(last);
                for (Index row = 1; row <= last; ++row) {
                    Index column = choices[row - 1];
                    if (column > row) throw std::logic_error("infeasible forest column");
                    out.costs[row - 1] = -evaluate(row, column).value;
                    out.endpoints[row - 1] = child.endpoints[column - 1];
                }
                stats.states += last;
                return out;
            }
        };

        inline std::vector<Cost> promotions_reference(const std::vector<Cost>& weights,
            unsigned k, Stats& stats) {
            Index K = Index{ 1 } << k;
            Index count = std::min<Index>(static_cast<Index>(weights.size()), K);
            std::vector<Cost> prefix(count + 1, 0), profits(K + 1, 0), current(K + 1);
            std::partial_sum(weights.begin(), weights.begin() + count, prefix.begin() + 1);
            for (unsigned level = 0; level + 1 < k; ++level) {
                Index q = Index{ 1 } << level, limit = std::min(count, K / q);
                for (Index residue = 0; residue < q; ++residue) {
                    Index last = (K - residue) / q;
                    auto positions = indices(0, last + 1);
                    auto evaluate = [&](Index row, Index column) -> Score {
                        ++stats.promotion_probes;
                        Cost base = profits[residue + q * column];
                        if (row < column) return { -static_cast<int>(column - row), base };
                        Index amount = row - column;
                        if (amount > limit)
                            return { -static_cast<int>(amount - limit), base + prefix[limit] };
                        return { 0, base + prefix[amount] };
                        };
                    auto choices = smawk(positions, positions, evaluate);
                    for (Index row = 0; row <= last; ++row) {
                        Index column = choices[row];
                        if (column > row || row - column > limit)
                            throw std::logic_error("infeasible promotion column");
                        current[residue + q * row] = profits[residue + q * column] + prefix[row - column];
                    }
                }
                profits.swap(current);
            }
            return profits;
        }

        // Build denomination levels from large to small. The largest requested
        // budget halves at every recursive call, so the total row count is O(K).
        // See ../geometric_promotions_research.md for the recurrence and proof.
        inline std::vector<Cost> promotions(const std::vector<Cost>& weights, unsigned k, Stats& stats,
            std::vector<std::vector<Index>>* trace = nullptr) {
            Index K = Index{ 1 } << k, count = std::min<Index>(static_cast<Index>(weights.size()), K);
            std::vector<Cost> prefix(count + 1, 0);
            std::partial_sum(weights.begin(), weights.begin() + count, prefix.begin() + 1);
            if (trace)trace->resize(k - 1);
            auto visit = [&](auto&& self, unsigned level, Index cap)->std::vector<Cost> {
                if (!cap || level == k - 1)return std::vector<Cost>(cap + 1, 0);
                auto child = self(self, level + 1, cap / 2);
                std::vector<Cost> out(cap + 1);
                if (trace)(*trace)[level].resize(cap + 1);
                for (Index parity = 0; parity < 2 && parity <= cap; ++parity) {
                    Index last = (cap - parity) / 2; auto positions = indices(0, last + 1);
                    auto score = [&](Index row, Index column)->Score {
                        ++stats.promotion_probes;
                        if (column > row)return { -static_cast<int>(column - row),child[column] };
                        return { 0,child[column] + prefix[std::min(count,2 * (row - column) + parity)] };
                        };
                    auto choices = smawk(positions, positions, score);
                    for (Index row = 0; row <= last; ++row) {
                        Index column = choices[row];
                        if (column > row)throw std::logic_error("infeasible geometric promotion column");
                        out[2 * row + parity] = child[column] + prefix[std::min(count, 2 * (row - column) + parity)];
                        if (trace)(*trace)[level][2 * row + parity] = column;
                    }
                }
                stats.promotion_rows += cap + 1;
                return out;
                };
            return visit(visit, 0, K);
        }

        struct Split { Cost profit; Index left, size; };
        inline std::vector<Split> top_splits(const std::vector<Cost>& prefix,
            Index endpoint, Index limit) {
            Index n = static_cast<Index>(prefix.size() - 1);
            auto lower_priority = [](const Split& a, const Split& b) {
                if (a.profit != b.profit) return a.profit < b.profit;
                if (a.size != b.size) return a.size < b.size;
                return a.left > b.left;
                };
            std::priority_queue<Split, std::vector<Split>, decltype(lower_priority)> heap(lower_priority);
            auto push = [&](Index left, Index size) {
                Cost profit = prefix[std::min(n, left + size)] - prefix[std::min(n, left)];
                if (profit) heap.push({ profit,left,size });
                };
            for (Index q = 2; q <= endpoint; q *= 2) push(endpoint % q, q);
            std::vector<Split> answer;
            answer.reserve(limit);
            while (!heap.empty() && answer.size() < limit) {
                auto node = heap.top(); heap.pop();
                answer.push_back(node);
                Index next = node.left + node.size;
                if (next + node.size <= endpoint) push(next, node.size);
            }
            return answer;
        }

        struct Package { enum Kind { Empty, Tail, Short, Pair } kind; Index first, second; };
        using Coin = std::pair<Cost, Index>;
        inline std::vector<Coin> merge_coins(const std::vector<Coin>& left,
            const std::vector<Coin>& right, Index limit) {
            std::vector<Coin> result;
            result.reserve(std::min<std::size_t>(limit, left.size() + right.size()));
            std::size_t i = 0, j = 0;
            while (result.size() < limit && (i < left.size() || j < right.size())) {
                if (j == right.size() || (i < left.size() && left[i].first >= right[j].first))
                    result.push_back(left[i++]);
                else result.push_back(right[j++]);
            }
            return result;
        }

        inline std::vector<unsigned> reconstruct(const std::vector<Cost>& weights,
            const std::vector<Cost>& prefix,
            unsigned k, Index endpoint, Cost expected,
            Cost* computed_bits = nullptr, bool materialize = true) {
            Index n = static_cast<Index>(weights.size()), K = Index{ 1 } << k;
            Index roots = std::popcount(endpoint), budget = K - roots, m = std::min(n, budget);
            auto splits = top_splits(prefix, endpoint, budget);
            std::vector<Package> packages;
            packages.reserve(4 * std::size_t(budget) + 1);
            auto leaf = [&](Cost profit, Package::Kind kind, Index index = 0) -> Coin {
                packages.push_back({ kind,index,0 });
                return { profit,static_cast<Index>(packages.size() - 1) };
                };
            std::vector<Coin> carry;
            std::vector<Index> selected;
            Index remaining = budget;
            for (unsigned level = 0; remaining; ++level, remaining >>= 1) {
                std::vector<Coin> original;
                if (level == 0) {
                    for (Index i = 0; i < splits.size(); ++i)
                        original.push_back(leaf(splits[i].profit, Package::Tail, i));
                    if (k >= 2) {
                        std::vector<Coin> short_coins;
                        for (Index i = 0; i < std::min(m, remaining); ++i)
                            short_coins.push_back(leaf(weights[i], Package::Short, i));
                        original = merge_coins(original, short_coins, remaining);
                    }
                }
                else if (level + 2 <= k) {
                    for (Index i = 0; i < std::min(m, remaining); ++i)
                        original.push_back(leaf(weights[i], Package::Short, i));
                }
                original.push_back(leaf(0, Package::Empty));
                auto current = merge_coins(original, carry, remaining);
                std::size_t start = 0;
                if (remaining & 1) { selected.push_back(current[0].second); start = 1; }
                carry.clear();
                for (std::size_t i = start; i + 1 < current.size(); i += 2) {
                    packages.push_back({ Package::Pair,current[i].second,current[i + 1].second });
                    carry.push_back({ current[i].first + current[i + 1].first,
                                     static_cast<Index>(packages.size() - 1) });
                }
            }
            std::vector<unsigned> steps(m, 0);
            Index tail_count = 0;
            Cost profit = 0;
            while (!selected.empty()) {
                auto p = packages[selected.back()]; selected.pop_back();
                if (p.kind == Package::Pair) { selected.push_back(p.first); selected.push_back(p.second); }
                else if (p.kind == Package::Short) { ++steps[p.first]; profit += weights[p.first]; }
                else if (p.kind == Package::Tail) { ++tail_count; profit += splits[p.first].profit; }
            }
            Cost baseline = k * prefix.back();
            for (Index q = 2; q <= endpoint; q *= 2)
                baseline += prefix.back() - prefix[std::min(n, endpoint % q)];
            if (computed_bits)*computed_bits = baseline - profit;
            if (expected >= 0 && baseline - profit != expected) throw std::logic_error("reconstruction cost disagrees");
            // Price trials need only a feasible cost. Expand n lengths once, after
            // the winning endpoint is known.
            if (!materialize)return {};

            // Index fixed-endpoint forest nodes by size and position from the right.
            // Fewer than endpoint nodes exist, so this avoids sorting cut records or
            // doing a logarithmic membership search at every reconstructed node.
            std::vector<Index> offsets(std::bit_width(endpoint), 0);
            Index node_count = 0;
            for (unsigned depth = 1; depth < offsets.size(); ++depth) {
                offsets[depth] = node_count; node_count += endpoint >> depth;
            }
            std::vector<unsigned char> cut(node_count, 0);
            auto node_index = [&](Index left, Index size) {
                return offsets[std::bit_width(size) - 1] + (endpoint - left) / size - 1;
                };
            for (Index i = 0; i < tail_count; ++i)cut[node_index(splits[i].left, splits[i].size)] = 1;
            std::vector<Index> group_counts(std::bit_width(endpoint), 0);
            auto visit = [&](auto&& self, Index left, Index size) -> void {
                if (size == 1 || !cut[node_index(left, size)]) ++group_counts[std::bit_width(size) - 1];
                else { self(self, left, size / 2); self(self, left + size / 2, size / 2); }
                };
            Index left = 0;
            for (unsigned bit = 0; bit < static_cast<unsigned>(std::bit_width(endpoint)); ++bit) {
                Index size = Index{ 1 } << bit;
                if (endpoint & size) { visit(visit, left, size); left += size; }
            }
            std::vector<unsigned> lengths;
            lengths.reserve(n);
            for (unsigned depth = 0; depth < group_counts.size(); ++depth) {
                std::size_t leaves = std::size_t(group_counts[depth]) * (std::size_t{ 1 } << depth);
                std::size_t take = std::min<std::size_t>(leaves, n - lengths.size());
                lengths.insert(lengths.end(), take, k + depth);
            }
            for (Index i = 0; i < m; ++i) if (steps[i]) {
                if (lengths[i] != k || steps[i] >= k) throw std::logic_error("invalid short promotion");
                lengths[i] -= steps[i];
            }
            std::vector<Index> counts(k + std::bit_width(n) + 1, 0);
            for (unsigned length : lengths) ++counts[length];
            std::size_t position = 0;
            for (unsigned length = 1; length < counts.size(); ++length)
                for (Index j = 0; j < counts[length]; ++j) lengths[position++] = length;
            return lengths;
        }

        inline bool split_better(const Split& a, const Split& b) {
            if (a.profit != b.profit)return a.profit > b.profit;
            if (a.size != b.size)return a.size > b.size;
            return a.left < b.left;
        }

        // Deterministic median-of-medians selection. Sort only constant-size blocks;
        // no expected-time selection assumption enters the operation bound.
        inline void select_splits(std::vector<Split>& values, std::size_t first, std::size_t last, std::size_t rank) {
            while (last - first > 32) {
                std::size_t count = 0;
                for (std::size_t begin = first; begin < last; begin += 5) {
                    auto end = std::min(last, begin + 5);
                    std::sort(values.begin() + begin, values.begin() + end, split_better);
                    std::swap(values[first + count], values[begin + (end - begin) / 2]); ++count;
                }
                std::size_t middle = first + count / 2;
                select_splits(values, first, first + count, middle); Split pivot = values[middle];
                std::size_t low = first, current = first, high = last;
                while (current < high) {
                    if (split_better(values[current], pivot))std::swap(values[low++], values[current++]);
                    else if (split_better(pivot, values[current]))std::swap(values[current], values[--high]);
                    else ++current;
                }
                if (rank < low)last = low;
                else if (rank >= high)first = high;
                else return;
            }
            std::sort(values.begin() + first, values.begin() + last, split_better);
        }

        inline std::vector<Split> select_forest_splits(const std::vector<Cost>& prefix, Index endpoint, Index count) {
            Index n = static_cast<Index>(prefix.size() - 1); std::vector<Split> nodes; nodes.reserve(n + std::bit_width(n));
            for (Index q = 2; q <= endpoint; q *= 2)for (Index left = endpoint % q; left < n; left += q)
                nodes.push_back({ prefix[std::min(n,left + q)] - prefix[left],left,q });
            if (count > nodes.size())throw std::logic_error("too many requested forest splits");
            if (count && count < nodes.size())select_splits(nodes, 0, nodes.size(), count - 1);
            nodes.resize(count); return nodes;
        }

        // Recover a globally optimal (endpoint,flat_capacity) decomposition in
        // O(n+K) work. Independent optimal coins can only miss a prerequisite on
        // a zero-padding tie; strict missing prerequisites would improve the known
        // global optimum. Such ties are repaired explicitly below.
        inline std::vector<unsigned> reconstruct_linear(const std::vector<Cost>& weights,
            const std::vector<Cost>& prefix, unsigned k, Index endpoint, Index flat_capacity, Cost expected) {
            Index n = static_cast<Index>(weights.size()), K = Index{ 1 } << k, roots = std::popcount(endpoint);
            if (flat_capacity<roots || flat_capacity>std::min(n, K))throw std::logic_error("invalid flat allocation");
            auto selected = select_forest_splits(prefix, endpoint, flat_capacity - roots);
            Stats scratch; std::vector<std::vector<Index>> trace; auto H = promotions(weights, k, scratch, &trace);
            Index budget = K - flat_capacity, remaining = budget;
            std::vector<unsigned> steps(n, 0);
            for (unsigned level = 0; level < trace.size(); ++level) {
                Index next = trace[level][remaining], count = std::min(n, remaining - 2 * next);
                for (Index i = 0; i < count; ++i)++steps[i]; remaining = next;
            }
            Cost profit = H[budget], baseline = k * prefix.back();
            for (const auto& split : selected)profit += split.profit;
            for (Index q = 2; q <= endpoint; q *= 2)baseline += prefix.back() - prefix[std::min(n, endpoint % q)];
            if (baseline - profit != expected)throw std::logic_error("linear plan cost mismatch");
            std::vector<Index> offsets(std::bit_width(endpoint), 0); Index node_count = 0;
            for (unsigned depth = 1; depth < offsets.size(); ++depth) { offsets[depth] = node_count; node_count += endpoint >> depth; }
            std::vector<unsigned char> cuts(node_count, 0);
            auto id = [&](Index left, Index size) {return offsets[std::bit_width(size) - 1] + (endpoint - left) / size - 1; };
            for (const auto& split : selected)cuts[id(split.left, split.size)] = 1;
            std::vector<Index> counts(k + std::bit_width(endpoint), 0);
            auto visit = [&](auto&& self, Index left, Index size)->void {
                if (size == 1) { ++counts[k - (left < n ? steps[left] : 0)]; return; }
                bool split = cuts[id(left, size)] != 0;
                if (!split && left < n && steps[left]) {
                    if (n - left > 1)throw std::logic_error("strict prerequisite contradicts global optimum");
                    --steps[left]; split = true; // same-profit swap on the last real leaf
                }
                if (split) { self(self, left, size / 2); self(self, left + size / 2, size / 2); }
                else counts[k + std::bit_width(size) - 1] += size;
                };
            Index left = 0;
            for (unsigned depth = 0; depth < static_cast<unsigned>(std::bit_width(endpoint)); ++depth)if (endpoint & (Index{ 1 } << depth)) {
                Index size = Index{ 1 } << depth; visit(visit, left, size); left += size;
            }
            std::vector<unsigned> lengths; lengths.reserve(n);
            for (unsigned length = 1; length < counts.size(); ++length)
                lengths.insert(lengths.end(), std::min<std::size_t>(counts[length], n - lengths.size()), length);
            Cost bits = 0; for (Index i = 0; i < n; ++i)bits += weights[i] * lengths[i];
            if (bits != expected)throw std::logic_error("linear witness does not attain optimum");
            return lengths;
        }

        inline bool bounded_heap_work(Index n, Index K) {
            return std::uint64_t(std::min(K, 2 * n)) * std::bit_width(static_cast<Index>(std::bit_width(n) + 1))
                <= 4 * (std::uint64_t(n) + K);
        }
        inline std::vector<unsigned> reconstruct_bounded(const std::vector<Cost>& weights,
            const std::vector<Cost>& prefix, unsigned k, Index endpoint, Index flat_capacity, Cost expected) {
            if (bounded_heap_work(static_cast<Index>(weights.size()), Index{ 1 } << k))
                return reconstruct(weights, prefix, k, endpoint, expected);
            return reconstruct_linear(weights, prefix, k, endpoint, flat_capacity, expected);
        }
    } // namespace detail
} // namespace chunked_huffman

// Begin embedded compressed_frontier_detail.hpp
// Included after the base frontier types in chunked_huffman.hpp.
namespace chunked_huffman::detail {
    struct Piece {
        Index lo, hi;
        Cost value, slope;
        Index endpoint;
        Cost at(Index x) const { return value + slope * (Cost(x) - lo); }
    };
    using Runs = std::vector<Piece>;
    inline void append_piece(Runs& out, Piece p) {
        if (!out.empty()) {
            auto& prev = out.back();
            if (prev.endpoint == p.endpoint && prev.hi + 1 == p.lo &&
                (prev.lo == prev.hi || prev.slope == p.slope) && prev.at(prev.hi) + p.slope == p.value) {
                if (prev.lo == prev.hi)prev.slope = p.slope;
                prev.hi = p.hi; return;
            }
        }
        out.push_back(p);
    }
    inline Runs compress_frontier(const Frontier& f) {
        Runs out;
        for (Index i = 0; i < f.costs.size();) {
            Index end = i;
            Cost slope = 0;
            if (i + 1 < f.costs.size() && f.endpoints[i + 1] == f.endpoints[i]) {
                end = i + 1; slope = f.costs[i + 1] - f.costs[i];
                while (end + 1 < f.costs.size() && f.endpoints[end + 1] == f.endpoints[i] &&
                    f.costs[end + 1] - f.costs[end] == slope)++end;
            }
            append_piece(out, { i + 1,end + 1,f.costs[i],slope,f.endpoints[i] });
            i = end + 1;
        }
        return out;
    }
    inline Frontier expand_runs(const Runs& runs, Index last) {
        Frontier f;
        f.costs.resize(last); f.endpoints.resize(last);
        for (auto p : runs)for (Index x = p.lo; x <= p.hi && x <= last; ++x) {
            f.costs[x - 1] = p.at(x); f.endpoints[x - 1] = p.endpoint;
        }
        if (last > runs.back().hi) {
            if (runs.back().at(runs.back().hi) != 0)throw std::logic_error("nonzero saturated frontier");
            for (Index x = runs.back().hi + 1; x <= last; ++x)f.endpoints[x - 1] = runs.back().endpoint;
        }
        return f;
    }
    inline Runs merge_child_runs(const Runs& left, const Runs& right, Index last) {
        Runs out;
        Index lo = 1;
        std::size_t li = 0, ri = 0;
        while (lo <= last) {
            while (li < left.size() && left[li].hi < lo)++li;
            Piece l = li < left.size() ? left[li] : Piece{ lo,last,0,0,left.back().endpoint };
            if (lo == 1) { append_piece(out, { 1,1,l.at(1),l.slope,l.endpoint }); lo = 2; continue; }
            while (ri < right.size() && right[ri].hi < lo - 1)++ri;
            Piece r = ri < right.size() ? right[ri] : Piece{ lo - 1,last - 1,0,0,right.back().endpoint };
            Index hi = std::min({ last,l.hi,r.hi + 1 });
            Piece lp{ lo,hi,l.at(lo),l.slope,l.endpoint }, rp{ lo,hi,r.at(lo - 1),r.slope,r.endpoint };
            bool first = lp.at(lo) <= rp.at(lo), final = lp.at(hi) <= rp.at(hi);
            if (first == final)append_piece(out, first ? lp : rp);
            else {
                Cost difference = lp.value - rp.value, slope = lp.slope - rp.slope;
                Cost offset = first ? (-difference) / slope + 1 : (difference - slope - 1) / (-slope);
                Index cut = lo + static_cast<Index>(offset);
                auto p1 = first ? lp : rp, p2 = first ? rp : lp;
                append_piece(out, { lo,cut - 1,p1.at(lo),p1.slope,p1.endpoint });
                append_piece(out, { cut,hi,p2.at(cut),p2.slope,p2.endpoint });
            }
            lo = hi + 1;
        }
        return out;
    }

    class CompressedForest {
        const std::vector<Cost>& prefix;
        Index n, capacity;
        Cost total;
        std::vector<Index> next_change;
        Stats& stats;
        Runs visit(Index q, Index r) {
            ++stats.nodes;
            Index m = (n - r + q - 1) / q;
            if (q > 1 && m <= 2) {
                Cost mass = total - prefix[r];
                Frontier f;
                f.costs = m == 1 ? std::vector<Cost>{mass, 0} : std::vector<Cost>{ 2 * mass,mass,total - prefix[r + q],0 };
                f.costs.resize(std::min<std::size_t>(capacity, f.costs.size()));
                f.endpoints.assign(f.costs.size(), r + m * q);
                auto out = compress_frontier(f); stats.pieces += out.size(); stats.states += f.costs.size(); return out;
            }
            if (q == 1 && n == 1)return { {1,1,0,0,1} };
            auto left = visit(2 * q, r), right = visit(2 * q, r + q);
            auto child = merge_child_runs(left, right, std::min(capacity, m));
            if (q == 1)return child;
            Index last = std::min(capacity, 2 * m);
            auto g = [&](Index x) {return total - prefix[std::min<std::uint64_t>(n, r + std::uint64_t(x) * q)]; };
            if (child.size() * (std::bit_width(last) + 2) > last) {
                ++stats.dense_nodes; stats.states += last;
                auto dense = expand_runs(child, child.back().hi);
                auto rows = indices(1, last), columns = indices(1, child.back().hi);
                auto score = [&](Index a, Index t) -> Score {
                    ++stats.forest_probes;
                    if (a < t)return { -static_cast<int>(t - a),-dense.costs[t - 1] - g(0) };
                    return { 0,-dense.costs[t - 1] - g(a - t) };
                    };
                auto choices = smawk(rows, columns, score);
                Frontier f; f.costs.resize(last); f.endpoints.resize(last);
                for (Index a = 1; a <= last; ++a) { auto t = choices[a - 1]; f.costs[a - 1] = -score(a, t).value; f.endpoints[a - 1] = dense.endpoints[t - 1]; }
                auto out = compress_frontier(f); stats.pieces += out.size(); return out;
            }
            ++stats.sparse_nodes;
            struct Candidate { Piece p; Index x0; };
            std::vector<Candidate> candidates;
            candidates.reserve(child.size());
            for (auto p : child) {
                Index low = 0, high = std::min(m, last);
                while (low < high) { Index mid = (low + high) / 2; if (g(mid + 1) - g(mid) >= p.slope)high = mid; else low = mid + 1; }
                candidates.push_back({ p,low });
            }
            auto value = [&](Index i, Index a) {
                ++stats.forest_probes;
                auto [p, x0] = candidates[i];
                // a-p.hi may be negative; use signed arithmetic for clipping.
                Cost x = std::min(std::max<Cost>(x0, Cost(a) - p.hi), Cost(a) - p.lo);
                return p.at(a - static_cast<Index>(x)) + g(static_cast<Index>(x));
                };
            std::vector<std::pair<Index, Index>> envelope;
            for (Index i = 0; i < candidates.size(); ++i) {
                auto p = candidates[i].p;
                Index begin = p.lo;
                while (!envelope.empty()) {
                    auto [old, start] = envelope.back();
                    if (value(i, last) > value(old, last)) { begin = last + 1; break; }
                    Index low = std::max(p.lo, start), high = last;
                    while (low < high) { Index mid = (low + high) / 2; if (value(i, mid) <= value(old, mid))high = mid; else low = mid + 1; }
                    begin = low;
                    if (begin <= start)envelope.pop_back(); else break;
                }
                if (begin <= last)envelope.emplace_back(i, begin);
            }
            Runs out;
            auto g_slice = [&](Index a, Index b, Index t, Piece p) {
                while (a <= b) {
                    Index x = a - t;
                    Index pos = static_cast<Index>(std::min<std::uint64_t>(n, r + std::uint64_t(x) * q));
                    Cost val = p.at(t) + g(x);
                    if (pos == n) { append_piece(out, { a,b,val,0,p.endpoint }); return; }
                    Index count = (next_change[pos] - pos) / q;
                    Index run = std::max(Index{ 1 }, count), end = std::min(b, a + run);
                    append_piece(out, { a,end,val,g(x + 1) - g(x),p.endpoint });
                    a = end + 1;
                }
                };
            for (std::size_t j = 0; j < envelope.size(); ++j) {
                auto [i, begin] = envelope[j];
                Index end = j + 1 < envelope.size() ? envelope[j + 1].second - 1 : last;
                auto [p, x0] = candidates[i];
                Index middle_first = p.lo + x0, middle_last = p.hi + x0;
                if (begin < middle_first)g_slice(begin, std::min(end, middle_first - 1), p.lo, p);
                Index a = std::max(begin, middle_first), b = std::min(end, middle_last);
                if (a <= b)append_piece(out, { a,b,value(i,a),p.slope,p.endpoint });
                a = std::max(begin, middle_last + 1);
                if (a <= end)g_slice(a, end, p.hi, p);
            }
            stats.pieces += out.size(); return out;
        }
    public:
        CompressedForest(const std::vector<Cost>& weights, const std::vector<Cost>& p, Index cap, Stats& s)
            :prefix(p), n(static_cast<Index>(weights.size())), capacity(cap), total(p.back()), next_change(n, n), stats(s) {
            for (Index i = n - 1; i > 0; --i)if (weights[i - 1] == weights[i])next_change[i - 1] = next_change[i]; else next_change[i - 1] = i;
        }
        Runs runs() { return visit(1, 0); }
        Frontier run() { return expand_runs(runs(), capacity); }
    };
} // namespace chunked_huffman::detail

// End embedded compressed_frontier_detail.hpp

// Begin embedded residue_frontier_detail.hpp
// Endpoint-residue interpolation. Included after the core definitions.
// Every fixed policy is affine between frequency boundaries modulo q.
// Matching a supporting line at both ends certifies the entire interval.
#include <memory>

namespace chunked_huffman::detail {
    class ResidueForest {
        struct Policy { Cost value = 0, slope = 0; Index offset = 0; };
        struct Segment { Index lo, hi; Policy policy; };
        struct Function { std::vector<Segment> segments; };
        struct Level {
            Index q = 0, rows = 0;
            std::vector<Function> functions;
            std::vector<Policy> dense;
            bool is_dense() const { return !dense.empty(); }
        };
        struct WorkLimit {};
        const std::vector<Cost>& weights;
        const std::vector<Cost>& prefix;
        Index n, capacity;
        Cost total;
        Stats& stats;
        std::uint64_t work = 0, limit = 0;
        bool capped = false;

        void tick(std::uint64_t amount = 1) {
            work += amount; stats.forest_probes += amount;
            if (capped && work > limit)throw WorkLimit{};
        }
        Policy query(const Level& level, Index a, Index r) {
            tick();
            a = std::min(a, level.rows);
            if (level.is_dense())return level.dense[std::size_t(r) * level.rows + a - 1];
            const auto& pieces = level.functions[a - 1].segments;
            std::size_t lo = 0, hi = pieces.size();
            while (lo + 1 < hi) {
                tick(); auto mid = (lo + hi) / 2;
                if (pieces[mid].lo <= r)lo = mid; else hi = mid;
            }
            auto result = pieces[lo].policy;
            result.value += result.slope * (r - pieces[lo].lo);
            return result;
        }
        static void append(Function& f, Index lo, Index hi, Policy p) {
            if (!f.segments.empty()) {
                auto& old = f.segments.back();
                if (old.hi + 1 == lo && old.policy.slope == p.slope && old.policy.offset == p.offset &&
                    old.policy.value + old.policy.slope * (lo - old.lo) == p.value) {
                    old.hi = hi; return;
                }
            }
            f.segments.push_back({ lo,hi,p });
        }
        void densify(Level& level) {
            if (level.is_dense())return;
            level.dense.resize(std::size_t(level.q) * level.rows);
            for (Index a = 0; a < level.rows; ++a)for (const auto& s : level.functions[a].segments) {
                auto p = s.policy;
                for (Index r = s.lo; r <= s.hi; ++r) {
                    level.dense[std::size_t(r) * level.rows + a] = p; p.value += p.slope;
                }
            }
            level.functions.clear();
        }
        std::vector<Policy> evaluate(const Level& child, Index q, Index rows, Index r) {
            ++stats.nodes; tick(rows);
            Index m = (n - r + q - 1) / q, child_last = std::min(capacity, m);
            std::vector<Policy> D(child_last);
            for (Index a = 1; a <= child_last; ++a) {
                auto l = query(child, a, r);
                if (a > 1 || r + q >= n) {
                    auto rr = a > 1 ? query(child, a - 1, r + q) : Policy{};
                    rr.offset += q;
                    if (rr.value < l.value)l = rr;
                }
                D[a - 1] = l;
            }
            if (q == 1) { stats.states += D.size(); return D; }
            Index last = std::min(capacity, 2 * m);
            std::vector<Index> choices(last);
            auto score = [&](Index a, Index t)->Score {
                tick();
                if (a < t)return { -static_cast<int>(t - a),-D[t - 1].value - total + prefix[r] };
                auto pos = std::min<std::uint64_t>(n, r + std::uint64_t(a - t) * q);
                return { 0,-D[t - 1].value - total + prefix[pos] };
                };
            if (last <= 16) {
                for (Index a = 1; a <= last; ++a) {
                    Index best = 1; auto value = score(a, 1);
                    for (Index t = 2; t <= std::min(a, child_last); ++t) {
                        auto next = score(a, t); if (!(next < value)) { value = next; best = t; }
                    }
                    choices[a - 1] = best;
                }
            }
            else choices = smawk(indices(1, last), indices(1, child_last), score);
            std::vector<Policy> out(rows);
            for (Index a = 1; a <= last; ++a) {
                Index t = choices[a - 1];
                auto pos = std::min<std::uint64_t>(n, r + std::uint64_t(a - t) * q);
                auto p = D[t - 1]; p.value += total - prefix[pos];
                if (pos < n)p.slope -= weights[pos];
                out[a - 1] = p;
            }
            for (Index a = last; a < rows; ++a)out[a] = { 0,0,out[last - 1].offset };
            stats.states += rows;
            return out;
        }
        static std::vector<Index> fold(const std::vector<Index>& old, Index q) {
            // old covers [0,2q]. Merge its two sorted halves after translation.
            std::size_t mid = std::lower_bound(old.begin(), old.end(), q) - old.begin();
            std::size_t i = 0, j = mid;
            std::vector<Index> result; result.reserve(old.size());
            auto add = [&](Index b) {if (result.empty() || result.back() != b)result.push_back(b); };
            while (i < mid || j + 1 < old.size()) {
                if (j + 1 == old.size() || (i < mid && old[i] <= old[j] - q))add(old[i++]);
                else add(old[j++] - q);
            }
            add(q); return result;
        }
    public:
        ResidueForest(const std::vector<Cost>& w, const std::vector<Cost>& p, Index cap, Stats& s)
            : weights(w), prefix(p), n(static_cast<Index>(w.size())), capacity(cap), total(p.back()), stats(s) {
        }
        Frontier run() {
            if (n == 1)return { {0},{1} };
            Index span = Index{ 1 } << std::bit_width(n - 1);
            std::vector<Index> boundaries{ 0 };
            for (Index i = 1; i < n; ++i)if (weights[i] != weights[i - 1])boundaries.push_back(i);
            boundaries.push_back(n); if (n < span)boundaries.push_back(span);
            Level child; child.q = span; child.rows = std::min<Index>(capacity, 2);
            child.functions.resize(child.rows);
            for (std::size_t i = 0; i + 1 < boundaries.size(); ++i) {
                Index lo = boundaries[i], hi = boundaries[i + 1] - 1;
                append(child.functions[0], lo, hi, lo < n ? Policy{ total - prefix[lo],-weights[lo],span } : Policy{});
            }
            if (child.rows == 2) {
                append(child.functions[1], 0, n - 1, { 0,0,span });
                if (n < span)append(child.functions[1], n, span - 1, {});
            }
            for (Index q = span / 2; q; q /= 2) {
                boundaries = fold(boundaries, q);
                Index rows = std::min(capacity, q == 1 ? n : 2 * ((n + q - 1) / q));
                Level next; next.q = q; next.rows = rows;
                work = 0; limit = 64 * std::uint64_t(q) * rows;
                bool dense = (boundaries.size() - 1) * 3 >= q;
                if (!dense) {
                    next.functions.resize(rows);
                    std::vector<std::unique_ptr<std::vector<Policy>>> cache(q);
                    auto get = [&](Index r)->const std::vector<Policy>&{
                        if (!cache[r])cache[r] = std::make_unique<std::vector<Policy>>(evaluate(child, q, rows, r));
                        return *cache[r];
                        };
                    auto visit = [&](auto&& self, Index lo, Index hi)->void {
                        const auto& left = get(lo); const auto& right = get(hi);
                        std::vector<Policy> policies; policies.reserve(rows);
                        for (Index a = 0; a < rows; ++a) {
                            tick(); auto l = left[a], rr = right[a];
                            if (l.value + l.slope * (hi - lo) == rr.value)policies.push_back(l);
                            else if (rr.value - rr.slope * (hi - lo) == l.value)policies.push_back({ l.value,rr.slope,rr.offset });
                            else break;
                        }
                        if (policies.size() == rows) {
                            for (Index a = 0; a < rows; ++a)append(next.functions[a], lo, hi, policies[a]);
                        }
                        else {
                            if (lo == hi)throw std::logic_error("residue interpolation failed at singleton");
                            Index mid = (lo + hi) / 2; self(self, lo, mid); self(self, mid + 1, hi);
                        }
                        };
                    capped = true;
                    try {
                        for (std::size_t i = 0; i + 1 < boundaries.size(); ++i)visit(visit, boundaries[i], boundaries[i + 1] - 1);
                    }
                    catch (const WorkLimit&) { dense = true; }
                    capped = false;
                }
                if (dense) {
                    ++stats.dense_nodes;
                    next.functions.clear(); densify(child);
                    next.dense.resize(std::size_t(q) * rows);
                    for (Index r = 0; r < q; ++r) {
                        auto values = evaluate(child, q, rows, r);
                        std::copy(values.begin(), values.end(), next.dense.begin() + std::size_t(r) * rows);
                    }
                }
                else {
                    ++stats.sparse_nodes;
                    for (const auto& f : next.functions)stats.pieces += f.segments.size();
                }
                child = std::move(next);
            }
            Frontier result;
            for (Index a = 1; a <= capacity; ++a) {
                auto p = query(child, a, 0); result.costs.push_back(p.value); result.endpoints.push_back(p.offset);
            }
            return result;
        }
    };
} // namespace chunked_huffman::detail

// End embedded residue_frontier_detail.hpp

// Begin embedded capped_frontier_detail.hpp
// Exact maximum-flat-group restriction; see ../bounded_ratio_research.md.
namespace chunked_huffman::detail {
    class CappedForest {
        const std::vector<Cost>& prefix;
        Index n, capacity, maximum;
        Cost total;
        Stats& stats;
        static constexpr Cost infinity = std::numeric_limits<Cost>::max();
        Frontier visit(Index q, Index r) {
            ++stats.nodes;
            Index m = (n - r + q - 1) / q, last = std::min(capacity, 2 * m);
            Frontier out;
            out.costs.assign(last, infinity); out.endpoints.assign(last, 0);
            if (q == maximum) {
                for (Index a = m; a <= last; ++a) {
                    auto pos = std::min<std::uint64_t>(n, r + std::uint64_t(a - m) * q);
                    out.costs[a - 1] = total - prefix[pos]; out.endpoints[a - 1] = r + m * q;
                }
                stats.states += last; return out;
            }
            auto left = visit(2 * q, r), right = visit(2 * q, r + q);
            Index child_last = std::min(capacity, m);
            Frontier D; D.costs.resize(child_last); D.endpoints.resize(child_last);
            for (Index a = 1; a <= child_last; ++a) {
                auto l = left.get(a), rr = right.get(a - 1);
                auto p = l.first <= rr.first ? l : rr;
                D.costs[a - 1] = p.first; D.endpoints[a - 1] = p.second;
            }
            if (q == 1)return D;
            Index first = 1;
            while (first <= child_last && D.costs[first - 1] == infinity)++first;
            if (first <= child_last) {
                auto score = [&](Index a, Index t)->Score {
                    ++stats.forest_probes;
                    if (a < t)return { -static_cast<int>(t - a),-D.costs[t - 1] - total + prefix[r] };
                    auto pos = std::min<std::uint64_t>(n, r + std::uint64_t(a - t) * q);
                    return { 0,-D.costs[t - 1] - total + prefix[pos] };
                    };
                auto choices = smawk(indices(first, last - first + 1), indices(first, child_last - first + 1), score);
                for (Index a = first; a <= last; ++a) {
                    Index t = choices[a - first]; out.costs[a - 1] = -score(a, t).value;
                    out.endpoints[a - 1] = D.endpoints[t - 1];
                }
            }
            stats.states += last; return out;
        }
    public:
        CappedForest(const std::vector<Cost>& p, Index cap, Index Q, Stats& s)
            :prefix(p), n(static_cast<Index>(p.size() - 1)), capacity(cap), maximum(Q), total(p.back()), stats(s) {
        }
        Frontier run() {
            if (maximum >= std::bit_ceil(n))return Forest(prefix, capacity, stats).visit(1, 0);
            if (maximum == 1) {
                Frontier out; out.costs.assign(capacity, infinity); out.endpoints.assign(capacity, 0);
                for (Index a = n; a <= capacity; ++a) { out.costs[a - 1] = 0; out.endpoints[a - 1] = n; }
                return out;
            }
            return visit(1, 0);
        }
    };

    // Exact 64x64 product as two words; portable across MSVC and compilers
    // without a common spelling for an unsigned 128-bit integer.
    inline std::pair<std::uint64_t, std::uint64_t> wide_product(std::uint64_t a, std::uint64_t b) {
        constexpr std::uint64_t mask = 0xffffffffULL;
        auto low = (a & mask) * (b & mask);
        auto first = (a >> 32) * (b & mask) + (low >> 32);
        auto middle = (first & mask) + (a & mask) * (b >> 32);
        return { (a >> 32) * (b >> 32) + (first >> 32) + (middle >> 32),(middle << 32) | (low & mask) };
    }

    inline Index maximum_group_bound_values(Index n, Index a, Cost M, Cost m, Index span) {
        if (a<3 || a>n)return span;
        Cost denominator = Cost(a - 1) * m - 2 * M;
        if (denominator <= 0)return span;
        auto numerator = wide_product(4 * std::uint64_t(n), static_cast<std::uint64_t>(M));
        Index bound = span;
        while (bound > 1 && wide_product(bound, static_cast<std::uint64_t>(denominator)) > numerator)bound /= 2;
        return bound;
    }

    inline Index maximum_group_bound(const std::vector<Cost>& weights, Index a) {
        Index n = static_cast<Index>(weights.size());
        return maximum_group_bound_values(n, a, weights.front(), weights.back(), std::bit_ceil(n));
    }

    struct TailGroupBound { Index maximum, prefix; };
    // For a flat optimum using at least A groups, at most p groups touch the
    // first p symbols. Bound the largest pure-tail group for each possible p.
    // The bound only decreases: O(A+log n) comparisons, not A binary searches.
    inline TailGroupBound allocation_group_bound(const std::vector<Cost>& weights, Index A) {
        Index n = static_cast<Index>(weights.size()); TailGroupBound best{ std::bit_ceil(n),0 };
        for (Index p = 0; p + 3 <= A && p < n; ++p) {
            Cost M = weights[p], m = weights.back(), denominator = Cost(A - p - 1) * m - 2 * M;
            if (denominator <= 0)continue;
            auto numerator = wide_product(4 * std::uint64_t(n - p), static_cast<std::uint64_t>(M));
            while (best.maximum > 1 && wide_product(best.maximum, static_cast<std::uint64_t>(denominator)) > numerator) {
                best.maximum /= 2; best.prefix = p;
            }
        }
        return best;
    }
    inline TailGroupBound tail_group_bound(const std::vector<Cost>& weights, const std::vector<Cost>& prefix, unsigned k) {
        Index n = static_cast<Index>(weights.size()), K = Index{ 1 } << k, span = std::bit_ceil(n);
        TailGroupBound best{ span,0 };
        if (n < K)return best;
        for (Index p = 0; p < n && p < k; ++p) {
            Index tail = n - p, free = K - 2 * p;
            if (tail < free || free < 2 || (prefix.back() - prefix[p]) / weights[p] < free - 1)continue;
            // At most p short symbols leave at least K/2^p entries. At most p
            // long groups can intersect the exceptional prefix.
            Index available = K >> p;
            if (available < p + 3)continue;
            Index pure_groups = available - p;
            auto Q = maximum_group_bound_values(tail, pure_groups, weights[p], weights.back(), span);
            if (Q < best.maximum)best = { Q,p };
        }
        return best;
    }
} // namespace chunked_huffman::detail

// End embedded capped_frontier_detail.hpp

// Begin embedded price_slack_detail.hpp
// Exact adaptive DP; see ../price_slack_research.md for the slack proof.
#include <array>

namespace chunked_huffman::detail {
    struct PricePoint { Cost cost; Index budget, endpoint; };

    // In a near-priced-optimal forest, an unsplit group cannot have mass more
    // than price+slack. A normalized partial final group is over half full.
    inline Index price_group_bound(const std::vector<Cost>& prefix, Cost price, Cost slack) {
        Index n = static_cast<Index>(prefix.size() - 1), span = std::bit_ceil(n);
        Cost limit = price + slack; if (limit >= prefix.back())return span;
        Index lo = 0, hi = n;
        while (lo < hi) {
            Index middle = lo + (hi - lo + 1) / 2;
            if (prefix.back() - prefix[n - middle] <= limit)lo = middle; else hi = middle - 1;
        }
        return std::min(span, std::bit_floor(std::max<Index>(1, 2 * lo)));
    }

    // Trial prices need only one scalar at each node. Materialize the tree
    // once, after choosing a price, when the bounded DP needs its node data.
    inline PricePoint scalar_price(const std::vector<Cost>& prefix, Cost price, Stats& stats) {
        Index n = static_cast<Index>(prefix.size() - 1), span = price_group_bound(prefix, price, 0);
        Cost total = prefix.back(); std::vector<Index> cutoffs(std::bit_width(span));
        for (Index q = 2; q <= span; q *= 2) {
            Index lo = 0, hi = n;
            while (lo < hi) {
                Index mid = lo + (hi - lo) / 2;
                if (prefix[std::min(n, mid + q)] - prefix[mid] > price)lo = mid + 1; else hi = mid;
            }
            cutoffs[std::bit_width(q) - 1] = lo;
        }
        auto visit = [&](auto&& self, Index q, Index r)->PricePoint {
            ++stats.price_nodes; Index m = (n - r + q - 1) / q;
            if (q == span) {
                if (q == 1)return { price * n,n,n };
                Index cutoff = cutoffs[std::bit_width(q) - 1], x = cutoff > r ? (cutoff - r + q - 1) / q : 0;
                auto pos = std::min<std::uint64_t>(n, r + std::uint64_t(x) * q);
                return { total - prefix[pos] + price * (m + x),m + x,r + m * q };
            }
            if (q > 1 && m <= 2) {
                Cost mass = total - prefix[r]; PricePoint out{ price + std::min(mass,price),Index{1} + static_cast<Index>(mass > price),r + m * q };
                if (m == 2) {
                    Cost a = prefix[r + q] - prefix[r], b = total - prefix[r + q];
                    out.cost += std::min(a, price) + std::min(b, price); out.budget += (a > price) + (b > price);
                }
                return out;
            }
            auto left = self(self, 2 * q, r), right = self(self, 2 * q, r + q); right.cost += price; ++right.budget;
            auto out = std::pair{ left.cost,left.budget } <= std::pair{ right.cost,right.budget } ? left : right;
            if (q > 1) {
                Index cutoff = cutoffs[std::bit_width(q) - 1], x = cutoff > r ? (cutoff - r + q - 1) / q : 0;
                auto pos = std::min<std::uint64_t>(n, r + std::uint64_t(x) * q);
                out.cost += total - prefix[pos] + price * x; out.budget += x;
            }
            return out;
            };
        return visit(visit, 1, 0);
    }

    struct PricedNode {
        Index q = 0, r = 0, m = 0, left = 0, right = 0;
        Cost cost = 0;
        Index budget = 0, endpoint = 0, low = 0, high = 0;
        bool terminal() const { return left == right; }
    };

    class PricedForest {
        const std::vector<Cost>& prefix;
        Index n, maximum_group;
        Cost total, price, lower, upper;
        std::vector<std::array<Index, 3>> cutoffs;
        Index build(Index q, Index r) {
            Index id = static_cast<Index>(nodes.size()); nodes.emplace_back();
            PricedNode node; node.q = q; node.r = r; node.m = (n - r + q - 1) / q;
            if (q == maximum_group) {
                if (q == 1) {
                    node.cost = price * n; node.low = node.high = node.budget = n; node.endpoint = n;
                }
                else {
                    auto counts = cutoffs[std::bit_width(q) - 1];
                    for (auto& count : counts)count = count > r ? (count - r + q - 1) / q : 0;
                    auto pos = std::min<std::uint64_t>(n, r + std::uint64_t(counts[2]) * q);
                    node.cost = total - prefix[pos] + price * (node.m + counts[2]);
                    node.budget = node.m + counts[2]; node.endpoint = r + node.m * q;
                    node.low = node.m + counts[0]; node.high = node.m + counts[1];
                }
            }
            else if (q > 1 && node.m <= 2) {
                Cost mass = total - prefix[r];
                std::array<Cost, 4> values{ mass,0,0,0 };
                std::array<Cost, 3> profits{ mass,0,0 };
                Index count = 2, profits_count = 1;
                if (node.m == 2) {
                    values = { 2 * mass,mass,total - prefix[r + q],0 };
                    profits = { mass,prefix[r + q] - prefix[r],total - prefix[r + q] };
                    count = 4; profits_count = 3;
                }
                node.cost = std::numeric_limits<Cost>::max();
                for (Index a = 1; a <= count; ++a)if (values[a - 1] + price * a < node.cost) {
                    node.cost = values[a - 1] + price * a; node.budget = a;
                }
                node.endpoint = r + node.m * q; node.low = node.high = 1;
                for (Index i = 0; i < profits_count; ++i) {
                    node.low += profits[i] > upper; node.high += profits[i] >= lower;
                }
            }
            else {
                node.left = build(2 * q, r); node.right = build(2 * q, r + q);
                const auto& left = nodes[node.left]; const auto& right = nodes[node.right];
                bool take_right = std::pair{ right.cost + price,right.budget + 1 } < std::pair{ left.cost,left.budget };
                const auto& chosen = take_right ? right : left;
                node.cost = chosen.cost + (take_right ? price : 0);
                node.budget = chosen.budget + (take_right ? 1 : 0); node.endpoint = chosen.endpoint;
                node.low = std::min(left.low, right.low + 1); node.high = std::max(left.high, right.high + 1);
                if (q > 1) {
                    auto counts = cutoffs[std::bit_width(q) - 1];
                    for (auto& count : counts)count = count > r ? (count - r + q - 1) / q : 0;
                    node.low += counts[0]; node.high += counts[1];
                    auto pos = std::min<std::uint64_t>(n, r + std::uint64_t(counts[2]) * q);
                    node.cost += total - prefix[pos] + price * counts[2]; node.budget += counts[2];
                }
            }
            nodes[id] = node; return id;
        }
    public:
        std::vector<PricedNode> nodes;
        PricedForest(const std::vector<Cost>& p, Cost lambda, Index Q = 0)
            :prefix(p), n(static_cast<Index>(p.size() - 1)), maximum_group(Q), total(p.back()), price(lambda),
            lower((lambda + 1) / 2), upper(2 * lambda) {
            Index span = Q ? Q : std::bit_ceil(n); cutoffs.resize(std::bit_width(span));
            for (Index q = 2; q <= span; q *= 2) {
                std::array<Cost, 3> thresholds{ upper,lower,price };
                for (unsigned j = 0; j < 3; ++j) {
                    Index lo = 0, hi = n;
                    while (lo < hi) {
                        Index mid = lo + (hi - lo) / 2;
                        Cost mass = prefix[std::min(n, mid + q)] - prefix[mid];
                        if (mass > thresholds[j] || (j == 1 && mass == thresholds[j]))lo = mid + 1;
                        else hi = mid;
                    }
                    cutoffs[std::bit_width(q) - 1][j] = lo;
                }
            }
            nodes.reserve(2 * std::size_t(std::min(n, span))); build(1, 0);
        }
    };

    struct OffsetFrontier {
        Index lo = 0;
        std::vector<Cost> costs;
        std::vector<Index> endpoints;
        std::pair<Cost, Index> get(Index a) const {
            if (a < lo || std::size_t(a - lo) >= costs.size())return { std::numeric_limits<Cost>::max(),0 };
            return { costs[a - lo],endpoints[a - lo] };
        }
        Index hi() const { return lo + static_cast<Index>(costs.size()) - 1; }
        void trim() {
            constexpr Cost inf = std::numeric_limits<Cost>::max();
            while (!costs.empty() && costs.back() == inf) { costs.pop_back(); endpoints.pop_back(); }
            auto first = std::find_if(costs.begin(), costs.end(), [](Cost v) {return v != inf; }) - costs.begin();
            lo += static_cast<Index>(first); costs.erase(costs.begin(), costs.begin() + first);
            endpoints.erase(endpoints.begin(), endpoints.begin() + first);
        }
    };

    class SlackForest {
        const std::vector<Cost>& prefix;
        const PricedForest& priced;
        Index n, capacity, maximum_group, uniform_from;
        Cost total, price, slack;
        Stats& stats;
        static constexpr Cost inf = std::numeric_limits<Cost>::max();
        OffsetFrontier visit(Index id, Cost allowance) {
            ++stats.nodes;
            const auto& node = priced.nodes[id]; Index q = node.q, r = node.r, m = node.m;
            Index expansion = static_cast<Index>(std::min<Cost>(2 * Cost(n), allowance / (price / 2 + 1)));
            Index lo = node.low > expansion ? node.low - expansion : 1;
            Index hi = std::min({ capacity,q == 1 ? n : 2 * m,node.high + expansion });
            if (lo > hi)return {};
            OffsetFrontier out; out.lo = lo; out.costs.assign(hi - lo + 1, inf); out.endpoints.assign(hi - lo + 1, 0);
            if (r >= uniform_from) {
                Index first = maximum_group ? std::max(lo, (n - r + maximum_group - 1) / maximum_group) : lo;
                Cost common = prefix[n] - prefix[n - 1];
                for (Index a = first; a <= hi; ++a) {
                    auto [value, N] = uniform_residue(q, r, n, a, common);
                    out.costs[a - lo] = value; out.endpoints[a - lo] = N;
                }
            }
            else if (q == maximum_group) {
                for (Index a = std::max(lo, m); a <= hi; ++a) {
                    auto pos = std::min<std::uint64_t>(n, r + std::uint64_t(a - m) * q);
                    out.costs[a - lo] = q == 1 ? 0 : total - prefix[pos]; out.endpoints[a - lo] = r + m * q;
                }
            }
            else if (node.terminal()) {
                Cost mass = total - prefix[r];
                std::array<Cost, 4> values = m == 1 ? std::array<Cost, 4>{mass, 0, 0, 0}
                : std::array<Cost, 4>{ 2 * mass,mass,total - prefix[r + q],0 };
                for (Index a = lo; a <= hi; ++a) { out.costs[a - lo] = values[a - 1]; out.endpoints[a - lo] = node.endpoint; }
            }
            else {
                const auto& ln = priced.nodes[node.left]; const auto& rn = priced.nodes[node.right];
                Cost base = std::min(ln.cost, rn.cost + price);
                Cost left_loss = ln.cost - base, right_loss = rn.cost + price - base;
                auto left = left_loss <= allowance ? visit(node.left, allowance - left_loss) : OffsetFrontier{};
                auto right = right_loss <= allowance ? visit(node.right, allowance - right_loss) : OffsetFrontier{};
                if (left.costs.empty() && right.costs.empty())return {};
                Index dl = std::numeric_limits<Index>::max(), dh = 0;
                if (!left.costs.empty()) { dl = left.lo; dh = left.hi(); }
                if (!right.costs.empty()) { dl = std::min(dl, right.lo + 1); dh = std::max(dh, right.hi() + 1); }
                dh = std::min({ capacity,m,hi,dh });
                if (dl > dh)return {};
                OffsetFrontier D; D.lo = dl; D.costs.resize(dh - dl + 1); D.endpoints.resize(dh - dl + 1);
                std::vector<Index> columns; columns.reserve(D.costs.size());
                for (Index a = dl; a <= dh; ++a) {
                    auto l = left.get(a), rr = right.get(a - 1); auto p = l.first <= rr.first ? l : rr;
                    D.costs[a - dl] = p.first; D.endpoints[a - dl] = p.second;
                    if (p.first != inf)columns.push_back(a);
                }
                if (q == 1)for (Index a = lo; a <= hi; ++a) {
                    auto p = D.get(a); out.costs[a - lo] = p.first; out.endpoints[a - lo] = p.second;
                }
                else if (!columns.empty()) {
                    auto score = [&](Index a, Index t)->Score {
                        ++stats.forest_probes;
                        if (a < t)return { -static_cast<int>(t - a),-D.costs[t - dl] - total + prefix[r] };
                        auto pos = std::min<std::uint64_t>(n, r + std::uint64_t(a - t) * q);
                        return { 0,-D.costs[t - dl] - total + prefix[pos] };
                        };
                    std::vector<Index> choices;
                    if (hi - lo + 1 <= 16) {
                        choices.reserve(hi - lo + 1);
                        for (Index a = lo; a <= hi; ++a) {
                            Index best = columns[0]; auto value = score(a, best);
                            for (std::size_t j = 1; j < columns.size(); ++j) {
                                auto next = score(a, columns[j]);
                                if (!(next < value)) { value = next; best = columns[j]; }
                            }
                            choices.push_back(best);
                        }
                    }
                    else choices = smawk(indices(lo, hi - lo + 1), columns, score);
                    for (Index a = lo; a <= hi; ++a) {
                        Index t = choices[a - lo];
                        if (a >= t) { out.costs[a - lo] = -score(a, t).value; out.endpoints[a - lo] = D.endpoints[t - dl]; }
                    }
                }
            }
            for (Index a = lo; a <= hi; ++a)if (out.costs[a - lo] != inf && out.costs[a - lo] + price * a - node.cost > allowance)
                out.costs[a - lo] = inf;
            stats.states += out.costs.size(); out.trim(); return out;
        }
    public:
        SlackForest(const std::vector<Cost>& p, const PricedForest& tree, Index cap, Cost lambda, Cost delta, Stats& s, Index Q = 0)
            :prefix(p), priced(tree), n(static_cast<Index>(p.size() - 1)), capacity(cap),
            maximum_group(Q), uniform_from(n - 1),
            total(p.back()), price(lambda), slack(delta), stats(s) {
            Cost common = p[n] - p[n - 1];
            while (uniform_from && p[uniform_from] - p[uniform_from - 1] == common)--uniform_from;
        }
        OffsetFrontier run() { stats.slack_expansion = std::max(stats.slack_expansion, static_cast<std::uint64_t>(slack / (price / 2 + 1))); return visit(0, slack); }
    };

    inline Result construct_price_slack(const std::vector<Cost>& weights, const std::vector<Cost>& prefix, unsigned k,
        bool force_linear_candidates = false, bool force_multiple_bands = false) {
        Index n = static_cast<Index>(weights.size()), K = Index{ 1 } << k, cap = std::min(n, K);
        Result result; result.price_slack_frontier = true;
        if (n == 1) { result.bits = weights[0]; result.lengths = { 1 }; return result; }
        // The heap implementation is faster for small table budgets. Use it
        // only when its operation bound is absorbed by O(n+K); otherwise use
        // linear selection and explicit allocations. The force flag audits the
        // latter path even on small inputs where the guard normally prefers a heap.
        bool bounded_heap = !force_linear_candidates && bounded_heap_work(n, K);
        auto start = Clock::now(); auto H = promotions(weights, k, result.stats);
        result.stats.promotion_ms = elapsed(start); start = Clock::now();
        Cost candidate; Index candidate_endpoint = std::bit_ceil(n), candidate_capacity = bounded_heap ? 0 : cap;
        if (bounded_heap)reconstruct(weights, prefix, k, candidate_endpoint, -1, &candidate, false);
        else {
            auto selected = select_forest_splits(prefix, candidate_endpoint, cap - 1);
            candidate = k * prefix.back() - H[K - cap];
            for (Index q = 2; q <= candidate_endpoint; q *= 2)candidate += prefix.back() - prefix[std::min(n, candidate_endpoint % q)];
            for (const auto& item : selected)candidate -= item.profit;
        }
        std::vector<std::pair<Index, Cost>> candidate_costs{ {candidate_endpoint,candidate} };
        Cost baseline = k * prefix.back();
        auto relaxed = huffman_forest_bounds(weights, cap);
        std::vector<Index> active;
        auto restrict_budgets = [&]() {
            active.clear();
            for (Index a = 1; a <= cap; ++a)if (baseline + relaxed[a] - H[K - a] <= candidate)active.push_back(a);
            if (active.empty())throw std::logic_error("forest bound rejected every allocation");
            };
        restrict_budgets(); result.stats.active_budgets_before = active.size();
        struct Row { Cost price, lower, slope, intercept, priced; Index endpoint; };
        std::vector<Row> rows;
        auto bonus = [&](Cost price) {
            Cost best = std::numeric_limits<Cost>::min(); Index choice = 1;
            for (Index a : active) {
                Cost value = price * a + H[K - a];
                if (value >= best) { best = value; choice = a; }
            }
            return std::pair{ best,choice };
            };
        auto [zero_bonus, zero_a] = bonus(0);
        Row left{ 0,baseline - zero_bonus,Cost(n) - zero_a,baseline - zero_bonus,0,n };
        auto evaluate = [&](Cost price) {
            auto root = scalar_price(prefix, price, result.stats); auto [B, a] = bonus(price);
            Cost lb = baseline + root.cost - B, slope = Cost(root.budget) - a;
            Row row{ price,lb,slope,baseline + root.cost - price * root.budget - H[K - a],root.cost,root.endpoint };
            rows.push_back(row);
            if (!bounded_heap) {
                if (root.budget <= cap) {
                    Cost bits = baseline + root.cost - price * root.budget - H[K - root.budget];
                    if (bits < candidate) { candidate = bits; candidate_endpoint = root.endpoint; candidate_capacity = root.budget; }
                }
            }
            else if (static_cast<Index>(std::popcount(root.endpoint)) <= K) {
                auto cached = std::find_if(candidate_costs.begin(), candidate_costs.end(),
                    [&](const auto& item) {return item.first == root.endpoint; });
                Cost bits;
                if (cached != candidate_costs.end())bits = cached->second;
                else {
                    reconstruct(weights, prefix, k, root.endpoint, -1, &bits, false);
                    candidate_costs.emplace_back(root.endpoint, bits);
                }
                if (bits < candidate) { candidate = bits; candidate_endpoint = root.endpoint; }
            }
            if (lb > candidate)throw std::logic_error("price bound exceeds feasible candidate");
            return row;
            };
        auto chosen_row = [&]() {
            std::size_t best = 0;
            for (std::size_t i = 1; i < rows.size(); ++i) {
                auto score = [&](std::size_t j) {return std::pair{ (candidate - rows[j].lower) / (rows[j].price / 2 + 1),candidate - rows[j].lower }; };
                if (score(i) < score(best))best = i;
            }
            return best;
            };
        // A smaller residual also prunes more DP branches. This fixed search
        // budget changes constants only; every unfinished search stays exact.
        auto tight = [&]() {const auto& r = rows[chosen_row()]; return candidate - r.lower <= r.price / 64; };
        constexpr std::size_t max_prices = 12;
        Cost safe_price = std::min(prefix.back(), std::numeric_limits<Cost>::max() / (8 * Cost(K)));
        Cost price = std::max<Cost>(1, prefix.back() / K); Row right = evaluate(price);
        while (right.slope > 0 && rows.size() < max_prices && !tight() && price <= safe_price / 2) {
            left = right; price *= 2; right = evaluate(price);
        }
        while (rows.size() < max_prices && !tight() && right.price - left.price > 1 && right.slope < 0) {
            Cost crossing = (right.intercept - left.intercept) / (left.slope - right.slope);
            if (crossing <= left.price || crossing >= right.price)crossing = left.price + (right.price - left.price) / 2;
            auto row = evaluate(crossing); if (row.slope > 0)left = row; else right = row;
        }
        // A price selected by the full objective can be dominated by short
        // promotions while the remaining tail needs a much smaller split price.
        // Also query ordinary-forest supporting prices near the first, middle,
        // and last surviving allocations. At most three extra O(n+K) trials
        // are made, independently of how many allocations survive.
        restrict_budgets();
        if (!tight())for (Index a : std::array<Index, 3>{ active.front(),active[active.size() / 2],active.back() }) {
            Cost suggested = a > 1 ? relaxed[a - 1] - relaxed[a]
                : cap > 1 ? relaxed[1] - relaxed[2] : prefix.back();
            suggested = std::clamp<Cost>(suggested, 1, safe_price);
            if (std::none_of(rows.begin(), rows.end(), [&](const Row& r) {return r.price == suggested; }))
                evaluate(suggested);
        }
        // Every cached price is a supporting lower bound for every allocation.
        // Keep the best support separately at each a before taking the minimum.
        // This can certify an optimum that no single common price certifies.
        restrict_budgets();
        Cost allocation_lower = std::numeric_limits<Cost>::max();
        for (Index a : active) {
            for (const auto& r : rows)relaxed[a] = std::max(relaxed[a], r.priced - r.price * a);
            allocation_lower = std::min(allocation_lower, baseline + relaxed[a] - H[K - a]);
        }
        result.stats.allocation_lower_bound = allocation_lower;
        restrict_budgets(); result.stats.active_budgets_after = active.size();
        for (auto& r : rows)r.lower = baseline + r.priced - bonus(r.price).first;
        auto row = rows[chosen_row()]; Cost delta = candidate - row.lower;
        if (delta < 0)throw std::logic_error("restricted price bound exceeds candidate");
        result.stats.price_evaluations = rows.size(); result.stats.selected_price = row.price;
        result.stats.price_slack = delta; result.stats.price_lower_bound = row.lower;
        if (delta == 0 || allocation_lower == candidate) {
            result.stats.price_ms = elapsed(start); result.bits = candidate; result.endpoint = candidate_endpoint;
            result.price_certificate = delta == 0;
            result.multi_price_certificate = delta != 0; start = Clock::now();
            result.lengths = bounded_heap ? reconstruct(weights, prefix, k, candidate_endpoint, candidate)
                : reconstruct_linear(weights, prefix, k, candidate_endpoint, candidate_capacity, candidate);
            if (!bounded_heap)result.flat_capacity = candidate_capacity;
            result.stats.reconstruction_ms = elapsed(start); return result;
        }
        auto group_bound = allocation_group_bound(weights, active.front());
        group_bound.maximum = std::min(group_bound.maximum, price_group_bound(prefix, row.price, delta));
        result.maximum_group = group_bound.maximum; result.exceptional_prefix = group_bound.prefix;
        std::vector<std::vector<Index>> groups(rows.size());
        for (Index a : active) {
            std::size_t best = 0;
            for (std::size_t j = 1; j < rows.size(); ++j)
                if (std::pair{ rows[j].priced - rows[j].price * a,rows[j].price }
            > std::pair{ rows[best].priced - rows[best].price * a,rows[best].price })best = j;
            groups[best].push_back(a);
        }
        std::vector<Cost> group_lower(rows.size(), std::numeric_limits<Cost>::max());
        Cost largest_expansion = 0; unsigned pending = 0, combined_work = 0;
        auto band_work = [&](Cost expansion) {
            auto extra = std::uint64_t(std::min<Cost>(cap, expansion)) * group_bound.maximum / n;
            return 1 + static_cast<unsigned>(std::bit_width(extra));
            };
        for (std::size_t j = 0; j < groups.size(); ++j)if (!groups[j].empty()) {
            for (Index a : groups[j])group_lower[j] = std::min(group_lower[j], baseline + rows[j].priced - rows[j].price * a - H[K - a]);
            if (group_lower[j] < candidate) {
                ++pending;
                Cost expansion = (candidate - group_lower[j]) / (rows[j].price / 2 + 1);
                largest_expansion = std::max(largest_expansion, expansion); combined_work += band_work(expansion);
            }
        }
        // A few tighter bands can beat a single wide band. The guard bounds
        // their number and their expansion by the original single-band bound.
        Cost common_expansion = delta / (row.price / 2 + 1);
        if (pending > 0 && (force_multiple_bands ||
            (pending <= 3 && largest_expansion < common_expansion && combined_work < band_work(common_expansion)))) {
            result.stats.price_ms = elapsed(start);
            for (std::size_t j = 0; j < groups.size(); ++j)if (!groups[j].empty() && group_lower[j] < candidate) {
                Cost local_delta = candidate - group_lower[j]; auto tick = Clock::now();
                Index Q = std::min(group_bound.maximum, price_group_bound(prefix, rows[j].price, local_delta));
                PricedForest tree(prefix, rows[j].price, Q); result.stats.price_nodes += tree.nodes.size();
                result.stats.price_ms += elapsed(tick); tick = Clock::now();
                auto flat = SlackForest(prefix, tree, groups[j].back(), rows[j].price, local_delta, result.stats, Q).run();
                ++result.stats.price_groups; result.stats.forest_ms += elapsed(tick);
                for (Index a : groups[j]) {
                    auto [cost, N] = flat.get(a); if (cost == std::numeric_limits<Cost>::max())continue;
                    Cost bits = baseline + cost - H[K - a];
                    if (bits < candidate) { candidate = bits; candidate_endpoint = N; candidate_capacity = a; }
                }
            }
            result.bits = candidate; result.endpoint = candidate_endpoint; result.flat_capacity = candidate_capacity;
            start = Clock::now(); result.lengths = bounded_heap ? reconstruct(weights, prefix, k, candidate_endpoint, candidate)
                : reconstruct_linear(weights, prefix, k, candidate_endpoint, candidate_capacity, candidate);
            result.stats.reconstruction_ms = elapsed(start); return result;
        }
        PricedForest tree(prefix, row.price, group_bound.maximum); result.stats.price_nodes += tree.nodes.size();
        result.stats.price_ms = elapsed(start);
        start = Clock::now(); auto flat = SlackForest(prefix, tree, cap, row.price, delta, result.stats, group_bound.maximum).run();
        result.stats.price_groups = 1;
        result.stats.forest_ms = elapsed(start); result.bits = std::numeric_limits<Cost>::max();
        for (Index i = 0; i < flat.costs.size(); ++i)if (flat.costs[i] != std::numeric_limits<Cost>::max()) {
            Index a = flat.lo + i; Cost bits = baseline + flat.costs[i] - H[K - a];
            if (bits < result.bits) { result.bits = bits; result.flat_capacity = a; result.endpoint = flat.endpoints[i]; }
        }
        if (result.bits > candidate)throw std::logic_error("slack DP lost a feasible optimum");
        start = Clock::now(); result.lengths = bounded_heap ? reconstruct(weights, prefix, k, result.endpoint, result.bits)
            : reconstruct_linear(weights, prefix, k, result.endpoint, result.flat_capacity, result.bits);
        result.stats.reconstruction_ms = elapsed(start); return result;
    }
} // namespace chunked_huffman::detail

// End embedded price_slack_detail.hpp


namespace chunked_huffman {

    // All finite arithmetic is signed 64-bit. Reject inputs whose conservative
    // intermediate bound would overflow. k<=24 is an allocation limit of this
    // research implementation, not a restriction in the mathematical result.
    inline Result construct(const std::vector<Cost>& weights, unsigned k, bool compressed = false,
        bool fast_paths = true, bool residue_intervals = false, bool price_slack = true) {
        if (weights.empty() || weights.size() > (Index{ 1 } << 29) || k < 1 || k > 24)
            throw std::invalid_argument("need 1<=n<=2^29 and 1<=k<=24");
        Index n = static_cast<Index>(weights.size()), K = Index{ 1 } << k;
        unsigned depth = k + std::bit_width(n) + 3;
        Cost limit = std::numeric_limits<Cost>::max() / (4 * depth);
        std::vector<Cost> prefix(n + 1, 0);
        for (Index i = 0; i < n; ++i) {
            if (weights[i] <= 0 || (i && weights[i] > weights[i - 1]))
                throw std::invalid_argument("frequencies must be positive and sorted decreasingly");
            if (weights[i] > limit - prefix[i]) throw std::overflow_error("frequency total too large for int64");
            prefix[i + 1] = prefix[i] + weights[i];
        }
        Result result;
        auto start = detail::Clock::now();
        if (fast_paths) {
            auto huffman = detail::huffman_probe(weights, k);
            result.stats.huffman_ms = detail::elapsed(start);
            result.stats.huffman_bits = huffman.bits;
            if (!huffman.lengths.empty()) {
                result.bits = huffman.bits; result.lengths = std::move(huffman.lengths);
                result.huffman_certificate = true;
                return result;
            }
            start = detail::Clock::now();
        }
        detail::Frontier flat;
        if (fast_paths && weights.front() == weights.back()) {
            flat = detail::exception_prefix(weights, prefix, 0, std::min(n, K), result.stats);
            result.single_exception_frontier = true;
        }
        else if (fast_paths && weights[1] == weights.back() &&
            std::uint64_t(std::min(n, K)) * std::bit_width(n) <= 4 * (std::uint64_t(n) + K)) {
            flat = detail::single_exception(weights, prefix, std::min(n, K));
            result.single_exception_frontier = true;
        }
        else {
            Index p = n - 1;
            while (p && weights[p - 1] == weights.back())--p;
            Index cap = std::min(n, K);
            auto prefix_work = std::uint64_t(p) * cap;
            if (fast_paths && prefix_work * std::bit_width(n) <= 4 * (std::uint64_t(n) + K)) {
                flat = detail::exception_prefix(weights, prefix, p, cap, result.stats);
                result.exception_prefix_frontier = true;
            }
            else {
                auto group_bound = fast_paths ? detail::tail_group_bound(weights, prefix, k)
                    : detail::TailGroupBound{ std::bit_ceil(n),0 };
                Index Q = group_bound.maximum;
                if (Q < std::bit_ceil(n) && std::uint64_t(Q)* cap <= 4 * std::uint64_t(n)) {
                    flat = detail::CappedForest(prefix, K, Q, result.stats).run();
                    result.bounded_ratio_frontier = group_bound.prefix == 0;
                    result.bounded_tail_frontier = group_bound.prefix > 0;
                    result.maximum_group = Q; result.exceptional_prefix = group_bound.prefix;
                }
                else if (price_slack && !compressed && !residue_intervals) {
                    auto priced = detail::construct_price_slack(weights, prefix, k);
                    priced.stats.huffman_ms = result.stats.huffman_ms;
                    priced.stats.huffman_bits = result.stats.huffman_bits;
                    return priced;
                }
                else {
                    flat = residue_intervals
                        ? detail::ResidueForest(weights, prefix, std::min(n, K), result.stats).run()
                        : compressed
                        ? detail::CompressedForest(weights, prefix, std::min(n, K), result.stats).run()
                        : detail::Forest(prefix, std::min(n, K), result.stats).visit(1, 0);
                }
            }
        }
        result.stats.forest_ms = detail::elapsed(start);
        start = detail::Clock::now();
        if (result.bounded_ratio_frontier) {
            result.bits = k * prefix.back() + flat.costs[K - 1];
            result.flat_capacity = K; result.endpoint = flat.endpoints[K - 1];
        }
        else {
            auto promotion = detail::promotions(weights, k, result.stats);
            result.stats.promotion_ms = detail::elapsed(start);
            result.bits = std::numeric_limits<Cost>::max();
            for (Index a = 1; a <= std::min(n, K); ++a) {
                if (flat.costs[a - 1] == std::numeric_limits<Cost>::max())continue;
                Cost value = k * prefix.back() + flat.costs[a - 1] - promotion[K - a];
                if (value < result.bits) {
                    result.bits = value; result.flat_capacity = a; result.endpoint = flat.endpoints[a - 1];
                }
            }
        }
        start = detail::Clock::now();
        result.lengths = detail::reconstruct_bounded(weights, prefix, k, result.endpoint, result.flat_capacity, result.bits);
        result.stats.reconstruction_ms = detail::elapsed(start);
        return result;
    }

    // Independent canonical interval verification. No decoder is timed here.
    inline void verify(const std::vector<Cost>& weights, unsigned k, const Result& result) {
        if (weights.size() != result.lengths.size()) throw std::logic_error("wrong output size");
        unsigned maximum = *std::max_element(result.lengths.begin(), result.lengths.end());
        if (maximum >= 63) throw std::logic_error("canonical verifier needs lengths below 63");
        Cost bits = 0;
        std::uint64_t code = 0;
        unsigned previous = 0;
        std::vector<unsigned> table(std::size_t{ 1 } << k, 0);
        for (std::size_t i = 0; i < weights.size(); ++i) {
            unsigned length = result.lengths[i];
            if (!length || length < previous) throw std::logic_error("unsorted or zero length");
            code <<= length - previous;
            if (code >= (std::uint64_t{ 1 } << length)) throw std::logic_error("Kraft violation");
            bits += weights[i] * length;
            std::uint64_t first = length <= k ? code << (k - length) : code >> (length - k);
            std::uint64_t last = length <= k ? ((code + 1) << (k - length)) - 1 : first;
            for (auto entry = first; entry <= last; ++entry) {
                if (table[entry] && table[entry] != length) throw std::logic_error("length lookup conflict");
                table[entry] = length;
            }
            ++code; previous = length;
        }
        if (bits != result.bits) throw std::logic_error("weighted length differs from claimed cost");
    }
} // namespace chunked_huffman

// End embedded chunked_huffman.hpp
#endif

namespace HuffEncodeV6_1_1
{
    void fillHuffLens(vector <array<int32_t, 2> >& cntPar, vector <uint32_t>& huffLens, uint32_t dictSize,
        int32_t i, uint32_t depth)
    {
        if (i < dictSize)
        {
            huffLens[i] = depth;
            return;
        }

        fillHuffLens(cntPar, huffLens, dictSize, cntPar[i][0], depth + 1);
        fillHuffLens(cntPar, huffLens, dictSize, cntPar[i][1], depth + 1);
    }

    void huffEncode(uint32_t* codes, uint32_t cntCodes, uint32_t dictSize, uint32_t* stream,
        uint32_t& streamLen, uint8_t* huffTable, uint32_t& huffTableLen)
    {
        // Optimal CQH construction (Algorithm 4), replacing the rounding heuristic.
        vector<chunked_huffman::Cost> weights(dictSize, 0);
        for (uint32_t index = 0; index < cntCodes; ++index) ++weights[codes[index]];
        auto optimum = chunked_huffman::construct(weights, LOOKUP_BITS, false, false, false, false);
        chunked_huffman::verify(weights, LOOKUP_BITS, optimum);
        vector<uint32_t> huffLens(optimum.lengths.begin(), optimum.lengths.end());
        vector<uint32_t> huffCodes(dictSize);
        uint32_t minHuffCodeLen = huffLens.front();
        uint32_t maxHuffCodeLen = huffLens.back();
        vector<int32_t> cntCodesPerLen(32, 0);
        for (auto length : huffLens) ++cntCodesPerLen[length];
        cout << "Optimal CQH payload bits: " << optimum.bits << "\n";

        // make codes
        huffCodes[0] = 0;
        for (int32_t i = 1; i < dictSize; i++)
        {
            huffCodes[i] = (huffCodes[i - 1] + 1) << (huffLens[i] - huffLens[i - 1]);
        }

        cout << "Min/Max huff code len: " << minHuffCodeLen << " " << maxHuffCodeLen << "\n";

        // encode
        uint64_t buffer = 0;
        uint32_t bufferShift = 64;
        streamLen = 0;

        for (int32_t i = 0; i < cntCodes; i++)
        {
            uint32_t code = codes[i];
            uint32_t codeLen = huffLens[code];
            uint64_t huffCode = huffCodes[code];
            bufferShift -= codeLen;
            buffer |= huffCode << bufferShift;

            if (bufferShift <= 32)
            {
                stream[streamLen] = buffer >> 32;
                buffer <<= 32;
                bufferShift += 32;
                streamLen++;
            }
        }

        stream[streamLen] = buffer >> 32;
        stream[streamLen + 1] = buffer & 0xFFFFFFFF;
        stream[streamLen + 2] = 0;
        stream[streamLen + 3] = 0;
        stream[streamLen + 4] = 0;
        stream[streamLen + 5] = 0;
        stream[streamLen + 6] = 0;
        stream[streamLen + 7] = 0;
        streamLen += 8;

        for (int32_t i = 0; i + 1 < streamLen; i += 2)
        {
            swap(stream[i], stream[i + 1]);
        }

        huffTableLen = 0;
        *(uint32_t*)(huffTable + huffTableLen) = minHuffCodeLen;
        huffTableLen += 4;
        *(uint32_t*)(huffTable + huffTableLen) = maxHuffCodeLen;
        huffTableLen += 4;
        for (int32_t i = minHuffCodeLen; i <= maxHuffCodeLen; i++)
        {
            *(uint32_t*)(huffTable + huffTableLen) = cntCodesPerLen[i];
            huffTableLen += 4;
        }
    }
}

#define CODES_PER_BITSTREAM 2
#define CODES_BLOCK_SIZE (CODES_PER_BITSTREAM * 64u)


namespace HuffDecodeV6_1_1
{
    uint32_t t_minHuffLen, t_maxHuffLen;
    uint32_t t_cntCodesPerLen[32];
    uint32_t t_firstCode[32], t_firstHuffCode[32];
    uint32_t t_firstCodeDiff[32]; // = t_firstCode[i] - t_firstHuffCode[i] (2 operation -> 1 operation)
    uint64_t t_limit[32];

#if HUFF_TYPE == 6'1'1
    int8_t t_first[LOOKUP_SIZE];
#else
    int8_t t_first[2];
#endif

    void precompute(uint8_t* huffTable, uint32_t huffTableLen, uint32_t dictSize)
    {
        int32_t huffTablePos = 0;

        t_minHuffLen = *(uint32_t*)(huffTable + huffTablePos);
        huffTablePos += 4;
        t_maxHuffLen = *(uint32_t*)(huffTable + huffTablePos);
        huffTablePos += 4;
        for (int32_t i = t_minHuffLen; i <= t_maxHuffLen; i++)
        {
            t_cntCodesPerLen[i] = *(uint32_t*)(huffTable + huffTablePos);
            huffTablePos += 4;
        }

        int32_t lastHuffCode, lastHuffCodeLen;

        t_firstCode[t_minHuffLen] = 0;
        t_firstHuffCode[t_minHuffLen] = 0;
        t_firstCodeDiff[t_minHuffLen] = t_firstCode[t_minHuffLen] - t_firstHuffCode[t_minHuffLen];
        lastHuffCode = t_firstHuffCode[t_minHuffLen] + t_cntCodesPerLen[t_minHuffLen] - 1;
        lastHuffCodeLen = t_minHuffLen;

        for (int32_t i = t_minHuffLen + 1; i <= t_maxHuffLen; i++)
        {
            if (t_cntCodesPerLen[i] > 0)
            {
                t_firstCode[i] = t_firstCode[lastHuffCodeLen] + t_cntCodesPerLen[lastHuffCodeLen];
                t_firstHuffCode[i] = (lastHuffCode + 1) << (i - lastHuffCodeLen);
                t_firstCodeDiff[i] = t_firstCode[i] - t_firstHuffCode[i];
                lastHuffCode = t_firstHuffCode[i] + t_cntCodesPerLen[i] - 1;
                lastHuffCodeLen = i;
            }
            else
            {
                t_firstCode[i] = t_firstHuffCode[i] = t_firstCodeDiff[i] = -1;
            }
        }

        t_limit[t_maxHuffLen] = 1ull << 32;
        lastHuffCode = t_firstHuffCode[t_maxHuffLen];
        lastHuffCodeLen = t_maxHuffLen;
        for (int32_t i = t_maxHuffLen - 1; i >= t_minHuffLen; i--)
        {
            if (t_cntCodesPerLen[i] > 0)
            {
                t_limit[i] = (((uint64_t)lastHuffCode) << (32 - lastHuffCodeLen));
                lastHuffCode = t_firstHuffCode[i];
                lastHuffCodeLen = i;
            }
            else
            {
                t_limit[i] = (((uint64_t)lastHuffCode) << (32 - lastHuffCodeLen));
            }
        }

        for (int32_t firstBits = 0; firstBits < LOOKUP_SIZE; firstBits++)
        {
            int32_t l = t_minHuffLen;
            uint32_t blockCode = (firstBits << (32 - LOOKUP_BITS));

            while (blockCode >= t_limit[l])
            {
                l++;
            }

            t_first[firstBits] = l;
        }
    }

    void huffDecode(uint32_t* codes, uint32_t cntCodes, uint32_t dictSize, uint32_t* stream,
        uint32_t streamLen)
    {
        uint32_t tmpCodes[CODES_BLOCK_SIZE];
        uint32_t tmpLens[CODES_BLOCK_SIZE];

        uint64_t* stream64 = (uint64_t*)stream;

        uint64_t bitStream = stream64[0];
        int32_t bitStreamRequiredShift = 0, streamPos = 0;
        int32_t lookupShift = 64 - LOOKUP_BITS;

        __m256i v32 = _mm256_set1_epi32(32);

        for (int32_t codeI = 0; codeI < cntCodes; codeI += CODES_BLOCK_SIZE)
        {
            int32_t codesInBlock = min(CODES_BLOCK_SIZE, cntCodes - codeI);

            for (int32_t i = 0; i < codesInBlock; i += CODES_PER_BITSTREAM)
            {
                for (int32_t j = 0; j < CODES_PER_BITSTREAM; j++)
                {
                    uint32_t blockCode = bitStream >> 32;
                    int32_t l = t_first[bitStream >> lookupShift];

                    uint32_t curCodeI = j + i;

                    bitStreamRequiredShift += l;
                    bitStream <<= l;

                    tmpCodes[curCodeI] = blockCode;
                    tmpLens[curCodeI] = l;
                }

                if (bitStreamRequiredShift > 64)
                {
                    bitStreamRequiredShift -= 64;
                    streamPos++;
                    bitStream |= stream64[streamPos] << bitStreamRequiredShift;
                }
                bitStream |= stream64[streamPos + 1] >> (64 - bitStreamRequiredShift);
            }

            for (int32_t i = 0; i < CODES_BLOCK_SIZE; i += 8)
            {
                // load intermediate value of `blockCode` and `l`
                __m256i codes_8 = _mm256_loadu_si256((__m256i*) & tmpCodes[i]);
                __m256i lens_8 = _mm256_loadu_si256((__m256i*) & tmpLens[i]);

                // blockCode >>= 32 - l
                __m256i shifted_8 = _mm256_srlv_epi32(codes_8, _mm256_sub_epi32(v32, lens_8));
                // load (lookup) value of t_firstCodeDiff[l]
                __m256i lookup_8 = _mm256_i32gather_epi32((const int32_t*)t_firstCodeDiff, lens_8, 4);

                // blockCode += t_firstCodeDiff[l]
                __m256i result_8 = _mm256_add_epi32(shifted_8, lookup_8);
                // store decoded codes
                _mm256_storeu_si256((__m256i*) & codes[codeI + i], result_8);
            }
        }
    }
}

