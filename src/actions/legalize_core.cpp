#include "spdlog/spdlog.h"
#include "legalize_core.h"

#include <algorithm>
#include <cmath>
#include <cstring>
#include <limits>
#include <utility>

#include "greedy_legalize/src/function_cpu.h"
#include "abacus_legalize/src/abacus_legalize_cpu.h"

namespace ecc {

int dpLegalizeCore(const std::vector<LegalizeRowSeg>& segs, int site_w,
                   int site_h, std::vector<LegalizeNode>& nodes,
                   int num_movable, double padding_sites,
                   std::vector<double>& out_x, std::vector<int>& out_row,
                   int& base_x_out, int& base_y_out, int& num_rows_out) {
    const int int_max = std::numeric_limits<int>::max();
    const int int_min = std::numeric_limits<int>::min();
    if (segs.empty() || site_w <= 0 || site_h <= 0 || num_movable < 0 ||
        nodes.size() > static_cast<size_t>(int_max) ||
        static_cast<size_t>(num_movable) > nodes.size() ||
        !std::isfinite(padding_sites) || padding_sites < 0 ||
        padding_sites > double(int_max) / site_w) {
        spdlog::debug("dp-legalize: invalid rows, site size, node count or padding");
        return -1;
    }
    int base_x = segs[0].origin_x;
    int base_y = segs[0].origin_y;
    for (auto& row : segs) {
        base_x = std::min(base_x, row.origin_x);
        base_y = std::min(base_y, row.origin_y);
    }
    long long max_right_ll = 0;
    // Segmented rows (macros splitting rows) are fine for the bin-based
    // ops; only require all segments to share one site grid.
    int max_y = base_y;
    for (auto& row : segs) {
        const long long right =
            static_cast<long long>(row.origin_x) +
            static_cast<long long>(row.site_count) * site_w;
        if (row.site_count <= 0 || right > int_max ||
            static_cast<long long>(row.origin_y) + site_h > int_max ||
            (static_cast<long long>(row.origin_x) - base_x) % site_w != 0 ||
            (static_cast<long long>(row.origin_y) - base_y) % site_h != 0) {
            spdlog::debug("dp-legalize: row segment at ({},{}) off site grid, "
                          "empty or out of range, inapplicable",
                          row.origin_x, row.origin_y);
            return -1;
        }
        max_right_ll = std::max(max_right_ll, right - base_x);
        max_y = std::max(max_y, row.origin_y);
    }
    const long long height = static_cast<long long>(max_y) - base_y + site_h;
    if (max_right_ll > int_max || height > int_max) {
        spdlog::debug("dp-legalize: row grid exceeds supported coordinate range");
        return -1;
    }
    const int max_right = static_cast<int>(max_right_ll);
    const int num_rows = static_cast<int>(height / site_h);

    for (size_t i = 0; i < nodes.size(); ++i) {
        const auto& nd = nodes[i];
        if (!std::isfinite(nd.x) || !std::isfinite(nd.y) ||
            !std::isfinite(nd.w) || !std::isfinite(nd.h) ||
            nd.x < int_min || nd.y < int_min || nd.w <= 0 || nd.h <= 0 ||
            nd.w > int_max || nd.h > int_max ||
            nd.x + nd.w > int_max || nd.y + nd.h > int_max ||
            nd.fixed != (i >= static_cast<size_t>(num_movable))) {
            spdlog::debug("dp-legalize: invalid node {}", i);
            return -1;
        }
        if (i < static_cast<size_t>(num_movable) &&
            (nd.h != site_h || nd.w > max_right ||
             std::fabs(nd.w - std::round(nd.w)) > 1e-9 ||
             static_cast<long long>(std::llround(nd.w)) % site_w != 0)) {
            spdlog::debug("dp-legalize: unsupported movable dimensions at {}", i);
            return -1;
        }
    }

    const double core_xh = double(base_x + max_right);
    const double core_yh = double(base_y + num_rows * site_h);
    using Interval = std::pair<double, double>;
    std::vector<std::vector<Interval>> row_obstacles(num_rows);
    auto add_obstacle = [&](int rid_lo, int rid_hi, double x0, double x1) {
        if (rid_hi < rid_lo || rid_hi < 0 || rid_lo >= num_rows) {
            return;
        }
        x0 = std::max(x0, double(base_x));
        x1 = std::min(x1, core_xh);
        if (x1 <= x0) {
            return;
        }
        // Align obstacle bounds outward to site boundaries so greedy blanks,
        // abacus subrows, and legality checks share the exact usable sites.
        const long long s0 =
            static_cast<long long>(std::floor((x0 - double(base_x) + 1e-9) / site_w));
        const long long s1 =
            static_cast<long long>(std::ceil((x1 - double(base_x) - 1e-9) / site_w));
        x0 = std::max(double(base_x), double(base_x + s0 * site_w));
        x1 = std::min(core_xh, double(base_x + s1 * site_w));
        if (x1 <= x0) {
            return;
        }
        rid_lo = std::max(0, std::min(num_rows - 1, rid_lo));
        rid_hi = std::max(0, std::min(num_rows - 1, rid_hi));
        for (int rid = rid_lo; rid <= rid_hi; ++rid) {
            row_obstacles[rid].emplace_back(x0, x1);
        }
    };
    auto clamp_node_y = [&](const LegalizeNode& nd) {
        return std::max(double(base_y), std::min(nd.y, core_yh - nd.h));
    };
    auto covered_rows = [&](const LegalizeNode& nd) {
        const double y0 = std::max(nd.y, double(base_y));
        const double y1 = std::min(nd.y + nd.h, core_yh);
        if (y1 <= y0) {
            return std::make_pair(0, -1);
        }
        return std::make_pair(static_cast<int>(std::floor((y0 - base_y) / site_h)),
                              static_cast<int>(std::ceil((y1 - base_y) / site_h)) - 1);
    };

    // Fixed instances and row gaps are both obstacles. Build their union per
    // row before handing the geometry to DreamPlace so no fixed nodes overlap.
    for (int j = num_movable; j < static_cast<int>(nodes.size()); ++j) {
        const LegalizeNode& nd = nodes[j];
        // Fixed I/O pads and the pad ring can sit outside the standard-cell
        // row area. Clamping them into the core fabric creates fictitious
        // obstacles along the boundary rows and cascades cells across the
        // design. Preserve their physical coordinates and discard only those
        // that do not intersect the row area.
        const auto covered = covered_rows(nd);
        add_obstacle(covered.first, covered.second, nd.x, nd.x + nd.w);
    }

    std::vector<std::vector<std::pair<int, int>>> seg_ints(num_rows);
    for (auto& row : segs) {
        const int rid = (row.origin_y - base_y) / site_h;
        seg_ints[rid].emplace_back(
            row.origin_x,
            static_cast<int>(static_cast<long long>(row.origin_x) +
                             static_cast<long long>(row.site_count) * site_w));
    }
    const int core_x0 = base_x;
    const int core_x1 = base_x + max_right;
    for (int r = 0; r < num_rows; ++r) {
        auto& ivs = seg_ints[r];
        std::sort(ivs.begin(), ivs.end());
        int cursor = core_x0;
        for (auto& iv : ivs) {
            if (iv.first > cursor && iv.first - cursor >= site_w) {
                add_obstacle(r, r, cursor, iv.first);
            }
            cursor = std::max(cursor, iv.second);
        }
        if (core_x1 - cursor >= site_w) {
            // An absent y stays at its physical grid index and is blocked
            // across the full width, never fabricated as a usable ROW.
            add_obstacle(r, r, cursor, core_x1);
        }
    }

    for (int r = 0; r < num_rows; ++r) {
        auto& obstacles = row_obstacles[r];
        std::sort(obstacles.begin(), obstacles.end(),
                  [](const Interval& lhs, const Interval& rhs) {
                      return lhs.first < rhs.first ||
                             (lhs.first == rhs.first && lhs.second < rhs.second);
                  });
        std::vector<Interval> merged;
        for (const Interval& obstacle : obstacles) {
            if (merged.empty() || obstacle.first > merged.back().second) {
                merged.push_back(obstacle);
            } else {
                merged.back().second = std::max(merged.back().second, obstacle.second);
            }
        }
        obstacles.swap(merged);
    }

    const int max_pad_sites =
        padding_sites > 0.0
            ? std::max(0, static_cast<int>(std::ceil(padding_sites - 1e-9)))
            : 0;
    const double pad_dbu = double(max_pad_sites) * site_w;

    // Preserve an already-legal placement when its padding compliance is
    // sufficient. Site/row legality and non-overlap are mandatory; padding is
    // allowed to be best effort, matching the legalizer's padding behavior.
    constexpr int kPaddingComplianceNumerator = 4;
    constexpr int kPaddingComplianceDenominator = 5;
    auto placement_legal = [&](const std::vector<double>& xx,
                               const std::vector<double>& yy,
                               std::vector<std::vector<int>>& row_cells) {
        row_cells.assign(num_rows, {});
        for (int i = 0; i < num_movable; ++i) {
            if (!std::isfinite(xx[i]) || !std::isfinite(yy[i]) ||
                xx[i] < base_x || xx[i] + nodes[i].w > core_xh ||
                yy[i] < base_y || yy[i] + site_h > core_yh) {
                return false;
            }
            const long long x = std::llround(xx[i]);
            const long long y = std::llround(yy[i]);
            if (std::fabs(xx[i] - double(x)) > 1e-9 ||
                std::fabs(yy[i] - double(y)) > 1e-9 ||
                (x - base_x) % site_w != 0 || (y - base_y) % site_h != 0) {
                return false;
            }
            const long long rid = (y - base_y) / site_h;
            if (rid < 0 || rid >= num_rows) {
                return false;
            }
            const auto& segs_at_y = seg_ints[rid];
            if (!std::any_of(segs_at_y.begin(), segs_at_y.end(),
                             [&](const std::pair<int, int>& seg) {
                                 return x >= seg.first &&
                                        x + nodes[i].w <= seg.second;
                             })) {
                return false;
            }
            row_cells[rid].push_back(i);
        }
        for (int r = 0; r < num_rows; ++r) {
            auto& cell_ids = row_cells[r];
            std::sort(cell_ids.begin(), cell_ids.end(),
                      [&](int lhs, int rhs) { return xx[lhs] < xx[rhs]; });
            const auto& obstacles = row_obstacles[r];
            size_t obstacle_idx = 0;
            double previous_end = base_x;
            for (int cell_id : cell_ids) {
                const double x0 = xx[cell_id];
                const double x1 = x0 + nodes[cell_id].w;
                while (obstacle_idx < obstacles.size() &&
                       obstacles[obstacle_idx].second <= x0 + 1e-9) {
                    ++obstacle_idx;
                }
                if ((obstacle_idx < obstacles.size() &&
                     obstacles[obstacle_idx].first < x1 - 1e-9) ||
                    x0 < previous_end - 1e-9) {
                    return false;
                }
                previous_end = x1;
            }
        }
        return true;
    };
    auto publish = [&](const std::vector<double>& xx,
                       const std::vector<double>& yy) {
        std::vector<double> result_x(num_movable);
        std::vector<int> result_row(num_movable);
        for (int i = 0; i < num_movable; ++i) {
            result_x[i] = double(std::llround(xx[i]));
            result_row[i] = static_cast<int>(std::llround((yy[i] - base_y) / site_h));
        }
        out_x.swap(result_x);
        out_row.swap(result_row);
        base_x_out = base_x;
        base_y_out = base_y;
        num_rows_out = num_rows;
    };
    std::vector<double> input_x, input_y;
    input_x.reserve(num_movable);
    input_y.reserve(num_movable);
    for (int i = 0; i < num_movable; ++i) {
        input_x.push_back(nodes[i].x);
        input_y.push_back(nodes[i].y);
    }
    std::vector<std::vector<int>> input_row_cells;
    const bool input_legal = placement_legal(input_x, input_y, input_row_cells);

    int padding_pair_count = 0;
    int padding_pair_compliant = 0;
    if (input_legal) {
        struct RowInterval {
            double x0;
            double x1;
            bool movable;
        };
        std::vector<std::vector<RowInterval>> row_intervals(num_rows);
        for (int r = 0; r < num_rows; ++r) {
            for (int cell_id : input_row_cells[r]) {
                row_intervals[r].push_back(
                    {nodes[cell_id].x, nodes[cell_id].x + nodes[cell_id].w, true});
            }
        }
        for (int j = num_movable; j < static_cast<int>(nodes.size()); ++j) {
            const LegalizeNode& nd = nodes[j];
            const double x0 = std::max(double(base_x), nd.x);
            const double x1 = std::min(core_xh, nd.x + nd.w);
            if (x1 <= x0) {
                continue;
            }
            const auto covered = covered_rows(nd);
            for (int rid = covered.first; rid <= covered.second; ++rid) {
                row_intervals[rid].push_back({x0, x1, false});
            }
        }
        for (auto& intervals : row_intervals) {
            std::sort(intervals.begin(), intervals.end(),
                      [](const RowInterval& lhs, const RowInterval& rhs) {
                          return lhs.x0 < rhs.x0 ||
                                 (lhs.x0 == rhs.x0 && lhs.x1 < rhs.x1);
                      });
            std::vector<RowInterval> merged;
            for (const RowInterval& interval : intervals) {
                if (merged.empty() || interval.x0 >= merged.back().x1 - 1e-9) {
                    merged.push_back(interval);
                } else {
                    merged.back().x1 = std::max(merged.back().x1, interval.x1);
                    merged.back().movable = merged.back().movable || interval.movable;
                }
            }
            for (size_t i = 1; i < merged.size(); ++i) {
                if (!merged[i - 1].movable && !merged[i].movable) {
                    continue;
                }
                ++padding_pair_count;
                const double gap = merged[i].x0 - merged[i - 1].x1;
                if (gap + 1e-9 >= pad_dbu) {
                    ++padding_pair_compliant;
                }
            }
        }
    }
    const bool padding_compliant =
        padding_pair_count == 0 ||
        static_cast<long long>(padding_pair_compliant) *
                kPaddingComplianceDenominator >=
            static_cast<long long>(padding_pair_count) *
                kPaddingComplianceNumerator;
    if (input_legal && padding_compliant) {
        publish(input_x, input_y);
        spdlog::debug("dp-legalize: input already legal, preserving placement "
                      "(padding {}/{})",
                      padding_pair_compliant, padding_pair_count);
        return 0;
    }
    if (input_legal) {
        spdlog::debug("dp-legalize: input padding compliance {}/{} is below {}%",
                      padding_pair_compliant, padding_pair_count,
                      kPaddingComplianceNumerator * 100 /
                          kPaddingComplianceDenominator);
    }

    std::vector<std::vector<Interval>> row_subrows(num_rows);
    for (int r = 0; r < num_rows; ++r) {
        double cursor = double(base_x);
        for (const Interval& obstacle : row_obstacles[r]) {
            if (obstacle.first > cursor) {
                row_subrows[r].emplace_back(cursor, obstacle.first);
            }
            cursor = std::max(cursor, obstacle.second);
        }
        if (core_xh > cursor) {
            row_subrows[r].emplace_back(cursor, core_xh);
        }
    }

    auto aligned_width = [&](double w) {
        return std::ceil((w - 1e-9) / site_w) * site_w;
    };

    // Solve Greedy + Abacus with single-sided right-hand cell padding
    // (sx[i] = w[i] + pad) directly inside the operators so row balancing and
    // quadratic in-row Abacus shift cells both left and right instead of
    // overflowing core_xh via a post-hoc rightward sweep.
    auto try_solve_with_padding = [&](int req_pad_sites,
                                      std::vector<double>& sol_x,
                                      std::vector<double>& sol_y,
                                      int& degraded_subrows) -> bool {
        degraded_subrows = 0;
        const double req_pad_dbu = double(req_pad_sites) * site_w;
        std::vector<double> sx, sy, px, py, wts;
        sx.reserve(nodes.size());
        sy.reserve(nodes.size());
        px.reserve(nodes.size());
        py.reserve(nodes.size());
        wts.reserve(nodes.size());

        for (int i = 0; i < num_movable; ++i) {
            const LegalizeNode& nd = nodes[i];
            const double eff_w = nd.w + req_pad_dbu;
            if (eff_w > core_xh - double(base_x) + 1e-9) {
                return false;
            }
            const double cx =
                std::max(double(base_x), std::min(nd.x, core_xh - eff_w));
            const double cy = clamp_node_y(nd);
            sx.push_back(eff_w);
            sy.push_back(nd.h);
            px.push_back(cx);
            py.push_back(cy);
            wts.push_back(1.0);
        }
        for (int r = 0; r < num_rows; ++r) {
            for (const Interval& obstacle : row_obstacles[r]) {
                sx.push_back(obstacle.second - obstacle.first);
                sy.push_back(site_h);
                px.push_back(obstacle.first);
                py.push_back(base_y + r * site_h);
                wts.push_back(1.0);
            }
        }
        if (sx.size() > static_cast<size_t>(int_max)) {
            if (req_pad_sites == 0) {
                spdlog::debug("dp-legalize: too many obstacle fragments");
            }
            return false;
        }
        const int num_nodes = static_cast<int>(sx.size());
        sol_x = px;
        sol_y = py;

        DreamPlace::LegalizationDB<double> db;
        memset(&db, 0, sizeof(db));
        db.init_x = px.data();
        db.init_y = py.data();
        db.node_size_x = sx.data();
        db.node_size_y = sy.data();
        db.node_weights = wts.data();
        db.x = sol_x.data();
        db.y = sol_y.data();
        db.xl = base_x;
        db.yl = base_y;
        db.xh = core_xh;
        db.yh = core_yh;
        db.site_width = site_w;
        db.row_height = site_h;
        db.bin_size_x = db.xh - db.xl;
        db.bin_size_y = site_h;
        db.num_bins_x = 1;
        db.num_bins_y = num_rows;
        db.num_sites_x = max_right / site_w;
        db.num_sites_y = num_rows;
        db.num_nodes = num_nodes;
        db.num_movable_nodes = num_movable;
        db.num_regions = 0;

        const int unplaced = DreamPlace::greedyLegalizationCPU(
            db, px.data(), py.data(), sx.data(), sy.data(), sol_x.data(),
            sol_y.data(), db.xl, db.yl, db.xh, db.yh, db.site_width,
            db.row_height, db.num_bins_x, db.num_bins_y, num_nodes,
            num_movable);
        if (unplaced > 0) {
            if (req_pad_sites == 0) {
                spdlog::debug("dp-legalize: greedy left {} unplaced cells, inapplicable",
                              unplaced);
            }
            return false;
        }

        // Partition each row into usable subrows, sort cells by target center,
        // and adapt per-subrow padding so every subrow stays within capacity
        // before calling Abacus.
        std::vector<std::vector<std::vector<int>>> subrow_cells(num_rows);
        for (int r = 0; r < num_rows; ++r) {
            subrow_cells[r].resize(row_subrows[r].size());
        }
        for (int i = 0; i < num_movable; ++i) {
            const int r = static_cast<int>(std::llround((sol_y[i] - base_y) / site_h));
            if (r < 0 || r >= num_rows ||
                std::fabs(sol_y[i] - (base_y + r * site_h)) > 1e-6) {
                if (req_pad_sites == 0) {
                    spdlog::debug("dp-legalize: cell {} off row grid at y={:.1f}, "
                                  "inapplicable",
                                  i, sol_y[i]);
                }
                return false;
            }
            const auto& subs = row_subrows[r];
            int matched_sub = -1;
            for (size_t s = 0; s < subs.size(); ++s) {
                if (sol_x[i] >= subs[s].first - 1e-6 &&
                    sol_x[i] + nodes[i].w <= subs[s].second + 1e-6) {
                    matched_sub = static_cast<int>(s);
                    break;
                }
            }
            if (matched_sub < 0) {
                if (req_pad_sites == 0) {
                    spdlog::debug("dp-legalize: cell {} [{:.0f},{:.0f}] outside usable "
                                  "subrows on row {}, inapplicable",
                                  i, sol_x[i], sol_x[i] + nodes[i].w, r);
                }
                return false;
            }
            subrow_cells[r][matched_sub].push_back(i);
        }

        for (int r = 0; r < num_rows; ++r) {
            const auto& subs = row_subrows[r];
            for (size_t s = 0; s < subs.size(); ++s) {
                auto& cids = subrow_cells[r][s];
                if (cids.empty()) {
                    continue;
                }
                std::sort(cids.begin(), cids.end(), [&](int lhs, int rhs) {
                    const double cl = nodes[lhs].x + 0.5 * nodes[lhs].w;
                    const double cr = nodes[rhs].x + 0.5 * nodes[rhs].w;
                    return cl < cr || (cl == cr && lhs < rhs);
                });
                double raw_w = 0.0;
                for (int ci : cids) {
                    raw_w += aligned_width(nodes[ci].w);
                }
                const double sub_cap = subs[s].second - subs[s].first;
                if (raw_w > sub_cap + 1e-6) {
                    if (req_pad_sites == 0) {
                        spdlog::debug("dp-legalize: row {} subrow [{:.0f},{:.0f}] "
                                      "overfull (mov {:.0f} > cap {:.0f}), inapplicable",
                                      r, subs[s].first, subs[s].second, raw_w, sub_cap);
                    }
                    return false;
                }

                // Choose the largest per-cell right-padding (up to
                // max_pad_sites) that fits in this subrow; if dropping only the
                // rightmost cell's trailing pad fits, preserve all inter-cell
                // gaps in the subrow.
                int sub_pad_sites = 0;
                bool trim_last_pad = false;
                for (int p = max_pad_sites; p >= 1; --p) {
                    const double pad_w = double(p) * site_w;
                    if (raw_w + double(cids.size()) * pad_w <= sub_cap + 1e-6) {
                        sub_pad_sites = p;
                        trim_last_pad = false;
                        break;
                    }
                    if (raw_w + double(cids.size() - 1) * pad_w <= sub_cap + 1e-6) {
                        sub_pad_sites = p;
                        trim_last_pad = true;
                        break;
                    }
                }
                if (max_pad_sites > 0 && sub_pad_sites < max_pad_sites &&
                    cids.size() > 1) {
                    ++degraded_subrows;
                }

                double cursor = subs[s].first;
                for (size_t idx = 0; idx < cids.size(); ++idx) {
                    const int ci = cids[idx];
                    const bool is_last = (idx + 1 == cids.size());
                    const double pad_i = (is_last && trim_last_pad)
                                             ? 0.0
                                             : double(sub_pad_sites) * site_w;
                    sx[ci] = aligned_width(nodes[ci].w) + pad_i;
                    px[ci] = std::max(subs[s].first,
                                      std::min(nodes[ci].x, subs[s].second - sx[ci]));
                    sol_x[ci] = cursor;
                    cursor += sx[ci];
                }
            }
        }

        DreamPlace::abacusLegalizationCPU(
            px.data(), py.data(), sx.data(), sy.data(), wts.data(),
            sol_x.data(), sol_y.data(), db.xl, db.yl, db.xh, db.yh,
            db.site_width, db.row_height, db.num_bins_x, db.num_bins_y,
            num_nodes, num_movable);

        std::vector<std::vector<int>> verified_rows;
        if (!placement_legal(sol_x, sol_y, verified_rows)) {
            if (req_pad_sites == 0) {
                spdlog::debug("dp-legalize: abacus did not produce a legal placement");
            }
            return false;
        }
        return true;
    };

    std::vector<double> x, y;
    int degraded_subrows = 0;
    bool solved = false;
    for (int try_pad = max_pad_sites; try_pad >= 0; --try_pad) {
        if (try_solve_with_padding(try_pad, x, y, degraded_subrows)) {
            solved = true;
            break;
        }
    }
    if (!solved) {
        return -1;
    }
    if (degraded_subrows > 0) {
        spdlog::debug("dp-legalize: {} subrows relaxed padding", degraded_subrows);
    }

    publish(x, y);
    return 0;
}

} // namespace ecc
