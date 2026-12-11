// SPDX-License-Identifier: Apache-2.0
#include "placement.h"
#include "legalize_core.h"
#include "dpl/Opendp.h"
#include "odb/db.h"
#include "spdlog/spdlog.h"
#include <algorithm>
#include <climits>
#include <cmath>
#include <map>
#include <stdexcept>
#include <string>
#include <unordered_set>

namespace ecc {
static bool legalizeAbacus(odb::dbBlock* block, unsigned padding_sites) {
    // Regions and placement blockages remain OpenDP responsibilities.
    if (!block->getRegions().empty() || !block->getBlockages().empty()) {
        return false;
    }
    std::vector<odb::dbRow*> rows;
    for (auto* row : block->getRows()) {
        rows.push_back(row);
    }
    if (rows.empty()) {
        spdlog::debug("dp-legalize: no rows, fall back to detailed_placement");
        return false;
    }
    auto* site = rows[0]->getSite();
    if (!site || static_cast<long long>(site->getWidth()) <= 0 ||
        static_cast<long long>(site->getHeight()) <= 0 ||
        static_cast<long long>(site->getWidth()) > INT_MAX ||
        static_cast<long long>(site->getHeight()) > INT_MAX) {
        spdlog::debug("dp-legalize: invalid row site, inapplicable");
        return false;
    }
    const int site_w = static_cast<int>(site->getWidth());
    const int site_h = static_cast<int>(site->getHeight());
    std::vector<LegalizeRowSeg> segs;
    std::map<int, odb::dbOrientType> orient_of_y;
    for (auto* row : rows) {
        if (!row->getSite() ||
            static_cast<int>(row->getSite()->getWidth()) != site_w ||
            static_cast<int>(row->getSite()->getHeight()) != site_h ||
            row->getDirection() != odb::dbRowDir::HORIZONTAL ||
            row->getSiteCount() <= 0 ||
            (row->getSiteCount() > 1 && row->getSpacing() != site_w) ||
            row->getOrient().isRightAngleRotation()) {
            spdlog::debug("dp-legalize: unsupported row geometry, inapplicable");
            return false;
        }
        segs.push_back(
            {row->getOrigin().x(), row->getOrigin().y(), row->getSiteCount()});
        const int ry = row->getOrigin().y();
        const auto [it, inserted] = orient_of_y.emplace(ry, row->getOrient());
        if (!inserted && it->second != row->getOrient()) {
            spdlog::debug("dp-legalize: inconsistent orient at y={}, fall back", ry);
            return false;
        }
    }

    std::vector<LegalizeNode> nodes;
    std::vector<odb::dbInst*> insts;
    for (auto* inst : block->getInsts()) {
        if (inst->isFixed()) {
            continue;
        }
        auto* master = inst->getMaster();
        if (!master->isCore()) {
            return false;
        }
        if (static_cast<int>(master->getHeight()) != site_h ||
            master->getSite() != site) {
            spdlog::debug("dp-legalize: multi-row movable cell {}, fall back",
                          master->getName().c_str());
            return false;
        }
        int ix = 0, iy = 0;
        inst->getLocation(ix, iy);
        insts.push_back(inst);
        nodes.push_back({double(ix), double(iy), double(master->getWidth()),
                         double(master->getHeight()), false});
    }
    const int num_movable = static_cast<int>(insts.size());
    for (auto* inst : block->getInsts()) {
        // Any fixed instance (macros included) is an obstacle for the ops.
        if (!inst->isFixed()) {
            continue;
        }
        auto* bbox = inst->getBBox();
        int x_min = bbox->xMin();
        int y_min = bbox->yMin();
        int x_max = bbox->xMax();
        int y_max = bbox->yMax();
        if (inst->getHalo() != nullptr) {
            odb::Rect halo = inst->getTransformedHalo();
            x_min -= halo.xMin();
            y_min -= halo.yMin();
            x_max += halo.xMax();
            y_max += halo.yMax();
        }
        nodes.push_back({double(x_min), double(y_min), double(x_max - x_min),
                         double(y_max - y_min), true});
    }
    if (num_movable == 0) {
        return true;
    }

    // Match IncrementalAbacus::init(): if uniform cell padding would push
    // padded utilization above 90% of available row sites, adapt padding down
    // so dense layouts are not scrambled across the die.
    unsigned eff_padding = padding_sites;
    if (eff_padding > 0) {
        long long total_sites = 0;
        for (const auto& s : segs) {
            total_sites += std::max(0, s.site_count);
        }
        long long raw_sites = 0;
        for (int i = 0; i < num_movable; ++i) {
            raw_sites += static_cast<long long>(std::llround(nodes[i].w / site_w));
        }
        const long long padded_budget = (total_sites * 9LL) / 10LL;
        while (eff_padding > 0 &&
               raw_sites + static_cast<long long>(num_movable) * eff_padding >
                   padded_budget) {
            --eff_padding;
        }
        if (eff_padding < padding_sites) {
            spdlog::info("dp-legalize: dense layout adapted padding {} -> {} sites",
                         padding_sites, eff_padding);
        }
    }

    std::vector<double> out_x;
    std::vector<int> out_row;
    int base_x = 0, base_y = 0, num_rows = 0;
    if (dpLegalizeCore(segs, site_w, site_h, nodes, num_movable,
                       static_cast<double>(eff_padding), out_x, out_row,
                       base_x, base_y, num_rows) != 0) {
        return false;
    }

    // The core has checked segment membership and all overlaps. Resolve the
    // entire result against actual ROW orientations before mutating OpenDB.
    if (out_x.size() != insts.size() || out_row.size() != insts.size() ||
        num_rows <= 0) {
        spdlog::debug("dp-legalize: incomplete result, discarding placement");
        return false;
    }
    struct Candidate {
        int x;
        int y;
        odb::dbOrientType orient;
    };
    std::vector<Candidate> candidates;
    candidates.reserve(insts.size());
    for (int i = 0; i < num_movable; ++i) {
        const long long ry =
            static_cast<long long>(base_y) +
            static_cast<long long>(out_row[i]) * site_h;
        if (out_row[i] < 0 || out_row[i] >= num_rows ||
            ry < INT_MIN || ry > INT_MAX || !std::isfinite(out_x[i]) ||
            out_x[i] < INT_MIN || out_x[i] > INT_MAX ||
            std::fabs(out_x[i] - std::round(out_x[i])) > 1e-9 ||
            (std::llround(out_x[i]) - base_x) % site_w != 0) {
            spdlog::debug("dp-legalize: invalid candidate {}, discarding placement", i);
            return false;
        }
        const auto orient = orient_of_y.find(static_cast<int>(ry));
        if (orient == orient_of_y.end()) {
            spdlog::debug("dp-legalize: candidate {} has no ROW at y={}", i, ry);
            return false;
        }
        candidates.push_back({static_cast<int>(std::llround(out_x[i])),
                              static_cast<int>(ry), orient->second});
    }

    double max_disp = 0.0;
    for (int i = 0; i < num_movable; ++i) {
        const auto& candidate = candidates[i];
        insts[i]->setOrient(candidate.orient);
        insts[i]->setLocation(candidate.x, candidate.y);
        insts[i]->setPlacementStatus(odb::dbPlacementStatus::PLACED);
        max_disp = std::max(max_disp, std::abs(out_x[i] - nodes[i].x) +
                                          std::abs(candidate.y - nodes[i].y));
    }
    spdlog::debug("dp-legalize: placed {} cells, max displacement {:.0f} dbu",
                  num_movable, max_disp);
    return true;
}

static bool hasSparseRows(odb::dbBlock* block, std::string& error) {
    std::map<int, long long> row_tops;
    for (auto* row : block->getRows()) {
        auto* site = row->getSite();
        if (!site || site->getHeight() == 0 || row->getSiteCount() <= 0) {
            error = "invalid ROW geometry; stopping legalization";
            return true;
        }
        const int y = row->getOrigin().y();
        const long long top =
            static_cast<long long>(y) + static_cast<long long>(site->getHeight());
        const auto [it, inserted] = row_tops.emplace(y, top);
        if (!inserted) {
            it->second = std::max(it->second, top);
        }
    }
    if (!row_tops.empty()) {
        long long covered_top = row_tops.begin()->second;
        for (const auto& [y, top] : row_tops) {
            if (y > covered_top) {
                error = "native legalization failed on a sparse ROW grid; "
                        "refusing unsafe OpenDP fallback";
                return true;
            }
            covered_top = std::max(covered_top, top);
        }
    }
    return false;
}

void legalizeRepairPlacement(odb::dbBlock* block, dpl::Opendp* placer,
                             const std::vector<odb::dbInst*>& protected_instances,
                             bool incremental, PlacementLegalizer legalizer,
                             unsigned padding_sites) {
    if (!block || !placer || block->getRows().empty()) {
        throw std::runtime_error(
            "repair legalization requires a placer and core rows");
    }
    const std::unordered_set<odb::dbInst*> protected_set(protected_instances.begin(),
                                                         protected_instances.end());
    std::vector<std::pair<odb::dbInst*, odb::dbPlacementStatus>> statuses;
    for (auto* inst : block->getInsts()) {
        if (!inst->isFixed() &&
            (inst->isDoNotTouch() || protected_set.contains(inst))) {
            statuses.emplace_back(inst, inst->getPlacementStatus());
            inst->setPlacementStatus(odb::dbPlacementStatus::LOCKED);
        }
    }
    const auto restore = [&]() {
        for (const auto& [inst, status] : statuses) {
            inst->setPlacementStatus(status);
        }
    };
    try {
        // Default DPL minimizes movement better than the negotiation/abacus
        // mode on the repair workloads. Never treat a placed flag as legality.
        if (legalizer == PlacementLegalizer::Abacus) {
            bool abacus_ok = legalizeAbacus(block, padding_sites);
            if (!abacus_ok && padding_sites > 0) {
                abacus_ok = legalizeAbacus(block, /*padding_sites=*/0);
            }
            if (!abacus_ok) {
                std::string sparse_error;
                if (hasSparseRows(block, sparse_error)) {
                    throw std::runtime_error(sparse_error);
                }
                placer->detailedPlacement(0, 0, "", incremental);
            }
        } else {
            placer->detailedPlacement(0, 0, "", incremental);
        }
        placer->checkPlacement(false);
    } catch (...) {
        restore();
        throw;
    }
    restore();
}

PhysicalUtilization computePhysicalRowUtilization(odb::dbBlock* block) {
    PhysicalUtilization out;
    if (!block) {
        return out;
    }

    std::vector<odb::Rect> obstacles;
    for (auto* inst : block->getInsts()) {
        if (!inst || !inst->getMaster()) {
            continue;
        }
        auto* master = inst->getMaster();
        if (master->isFiller()) {
            continue;
        }
        const double inst_area =
            double(master->getWidth()) * double(master->getHeight());
        if (inst->isFixed()) {
            out.fixed_area_dbu2 += inst_area;
            obstacles.push_back(inst->getBBox()->getBox());
        } else {
            out.movable_area_dbu2 += inst_area;
        }
    }
    for (auto* blk : block->getBlockages()) {
        if (!blk || blk->isSoft()) {
            continue;
        }
        obstacles.push_back(blk->getBBox()->getBox());
    }

    std::vector<odb::Rect> row_rects;
    for (auto* row : block->getRows()) {
        if (!row) {
            continue;
        }
        const odb::Rect rb = row->getBBox();
        if (rb.dx() > 0 && rb.dy() > 0) {
            row_rects.push_back(rb);
        }
    }

    // Compute the exact 2D geometric union of all row rectangles minus fixed
    // obstacles/hard blockages. Deduplicating overlapping row sets (e.g.
    // alias/multi-site rows covering the same coordinates) prevents
    // double-counting placeable area.
    double row_placeable = 0.0;
    if (!row_rects.empty()) {
        std::vector<int> ys;
        ys.reserve(2 * (row_rects.size() + obstacles.size()));
        for (const auto& r : row_rects) {
            ys.push_back(r.yMin());
            ys.push_back(r.yMax());
        }
        for (const auto& ob : obstacles) {
            if (ob.dx() > 0 && ob.dy() > 0) {
                ys.push_back(ob.yMin());
                ys.push_back(ob.yMax());
            }
        }
        std::sort(ys.begin(), ys.end());
        ys.erase(std::unique(ys.begin(), ys.end()), ys.end());

        auto mergeIntervals = [](std::vector<std::pair<int, int>>& ivs) {
            if (ivs.empty()) {
                return;
            }
            std::sort(ivs.begin(), ivs.end());
            size_t out_idx = 0;
            for (size_t i = 1; i < ivs.size(); ++i) {
                if (ivs[i].first <= ivs[out_idx].second) {
                    ivs[out_idx].second =
                        std::max(ivs[out_idx].second, ivs[i].second);
                } else {
                    ivs[++out_idx] = ivs[i];
                }
            }
            ivs.resize(out_idx + 1);
        };

        std::vector<std::pair<int, int>> row_ivs;
        std::vector<std::pair<int, int>> obs_ivs;
        for (size_t yi = 0; yi + 1 < ys.size(); ++yi) {
            const int y0 = ys[yi];
            const int y1 = ys[yi + 1];
            if (y1 <= y0) {
                continue;
            }
            row_ivs.clear();
            for (const auto& r : row_rects) {
                if (r.yMin() <= y0 && r.yMax() >= y1) {
                    row_ivs.emplace_back(r.xMin(), r.xMax());
                }
            }
            if (row_ivs.empty()) {
                continue;
            }
            mergeIntervals(row_ivs);

            obs_ivs.clear();
            for (const auto& ob : obstacles) {
                if (ob.dx() > 0 && ob.yMin() <= y0 && ob.yMax() >= y1) {
                    obs_ivs.emplace_back(ob.xMin(), ob.xMax());
                }
            }
            mergeIntervals(obs_ivs);

            long long free_dx = 0;
            size_t oi = 0;
            for (const auto& [rl, rr] : row_ivs) {
                int cur = rl;
                while (oi < obs_ivs.size() && obs_ivs[oi].second <= cur) {
                    ++oi;
                }
                size_t oj = oi;
                while (oj < obs_ivs.size() && obs_ivs[oj].first < rr) {
                    if (obs_ivs[oj].first > cur) {
                        free_dx += static_cast<long long>(obs_ivs[oj].first - cur);
                    }
                    cur = std::max(cur, obs_ivs[oj].second);
                    if (cur >= rr) {
                        break;
                    }
                    ++oj;
                }
                if (cur < rr) {
                    free_dx += static_cast<long long>(rr - cur);
                }
            }
            row_placeable += static_cast<double>(free_dx) *
                             static_cast<double>(y1 - y0);
        }
    }

    if (row_placeable > 0.0) {
        out.placeable_area_dbu2 = row_placeable;
    } else {
        const odb::Rect core = block->getCoreArea();
        const double core_area = (core.dx() > 0 && core.dy() > 0)
                                     ? double(core.dx()) * double(core.dy())
                                     : 0.0;
        out.placeable_area_dbu2 = std::max(0.0, core_area - out.fixed_area_dbu2);
    }

    if (out.placeable_area_dbu2 > 0.0) {
        out.util = out.movable_area_dbu2 / out.placeable_area_dbu2;
    } else {
        out.util = 1.0;
    }
    return out;
}
} // namespace ecc
