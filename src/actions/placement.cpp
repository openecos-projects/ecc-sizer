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

    double row_placeable = 0.0;
    std::vector<std::pair<int, int>> spans;
    for (auto* row : block->getRows()) {
        if (!row) {
            continue;
        }
        const odb::Rect rb = row->getBBox();
        if (rb.dx() <= 0 || rb.dy() <= 0) {
            continue;
        }
        spans.clear();
        for (const auto& ob : obstacles) {
            if (ob.yMax() <= rb.yMin() || ob.yMin() >= rb.yMax()) {
                continue;
            }
            const int x0 = std::max(rb.xMin(), ob.xMin());
            const int x1 = std::min(rb.xMax(), ob.xMax());
            if (x1 > x0) {
                spans.emplace_back(x0, x1);
            }
        }
        int blocked_dx = 0;
        if (!spans.empty()) {
            std::sort(spans.begin(), spans.end());
            int cur_l = spans[0].first;
            int cur_r = spans[0].second;
            for (size_t i = 1; i < spans.size(); ++i) {
                if (spans[i].first <= cur_r) {
                    cur_r = std::max(cur_r, spans[i].second);
                } else {
                    blocked_dx += (cur_r - cur_l);
                    cur_l = spans[i].first;
                    cur_r = spans[i].second;
                }
            }
            blocked_dx += (cur_r - cur_l);
        }
        const int free_dx = std::max(0, rb.dx() - blocked_dx);
        row_placeable += double(free_dx) * double(rb.dy());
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
