// SPDX-License-Identifier: Apache-2.0
#include "actions/incremental_abacus.h"

#include <algorithm>
#include <array>
#include <climits>
#include <cmath>
#include <limits>
#include <map>
#include <unordered_set>

#include "spdlog/spdlog.h"

namespace ecc {

namespace {

constexpr double kInfCost = std::numeric_limits<double>::infinity();

int clampSiteX(double q_over_e, int sx_min, int sx_max, int sw) {
    const long long raw = std::llround(q_over_e);
    const long long lo = static_cast<long long>(sx_min);
    const long long hi = static_cast<long long>(sx_max - sw);
    return static_cast<int>(std::clamp(raw, lo, std::max(lo, hi)));
}

} // namespace

bool IncrementalAbacus::init(
    odb::dbBlock* block,
    const std::vector<odb::dbInst*>& protected_instances,
    unsigned right_pad_sites) {
    active_ = false;
    original_cell_count_ = 0;
    block_ = nullptr;
    site_ = nullptr;
    right_pad_sites_ = 0;
    subrows_.clear();
    row_to_subrows_.clear();
    cells_.clear();
    inst_to_id_.clear();
    tx_stack_.clear();
    pending_cells_.clear();
    pending_rebind_.clear();
    overflow_failed_ = false;
    total_moved_cells_ = 0;
    max_disp_dbu_ = 0.0;

    if (!block || !block->getRegions().empty()) {
        return false;
    }

    std::vector<odb::dbRow*> rows;
    for (auto* row : block->getRows()) {
        rows.push_back(row);
    }
    if (rows.empty()) {
        return false;
    }

    auto* site = rows[0]->getSite();
    if (!site || static_cast<long long>(site->getWidth()) <= 0 ||
        static_cast<long long>(site->getHeight()) <= 0 ||
        static_cast<long long>(site->getWidth()) > INT_MAX ||
        static_cast<long long>(site->getHeight()) > INT_MAX) {
        return false;
    }
    const int site_w = static_cast<int>(site->getWidth());
    const int site_h = static_cast<int>(site->getHeight());

    int base_x = rows[0]->getOrigin().x();
    int base_y = rows[0]->getOrigin().y();
    int max_y = base_y;
    for (auto* row : rows) {
        if (!row->getSite() ||
            static_cast<int>(row->getSite()->getWidth()) != site_w ||
            static_cast<int>(row->getSite()->getHeight()) != site_h ||
            row->getDirection() != odb::dbRowDir::HORIZONTAL ||
            row->getSiteCount() <= 0 ||
            (row->getSiteCount() > 1 && row->getSpacing() != site_w) ||
            row->getOrient().isRightAngleRotation()) {
            return false;
        }
        base_x = std::min(base_x, row->getOrigin().x());
        base_y = std::min(base_y, row->getOrigin().y());
        max_y = std::max(max_y, row->getOrigin().y());
    }

    long long max_right_ll = 0;
    std::map<int, odb::dbOrientType> orient_of_y;
    for (auto* row : rows) {
        const long long ox = row->getOrigin().x();
        const long long oy = row->getOrigin().y();
        const long long right =
            ox + static_cast<long long>(row->getSiteCount()) * site_w;
        if (right > INT_MAX || oy + site_h > INT_MAX ||
            (ox - base_x) % site_w != 0 || (oy - base_y) % site_h != 0) {
            return false;
        }
        max_right_ll = std::max(max_right_ll, right - base_x);
        const auto [it, ins] =
            orient_of_y.emplace(row->getOrigin().y(), row->getOrient());
        if (!ins && it->second != row->getOrient()) {
            return false;
        }
    }
    const long long height =
        static_cast<long long>(max_y) - static_cast<long long>(base_y) + site_h;
    if (max_right_ll <= 0 || max_right_ll > INT_MAX || height <= 0 ||
        height > INT_MAX) {
        return false;
    }

    const int num_rows = static_cast<int>(height / site_h);
    const int max_sites = static_cast<int>(max_right_ll / site_w);
    const int core_xh = base_x + max_sites * site_w;
    const int core_yh = base_y + num_rows * site_h;

    const std::unordered_set<odb::dbInst*> protected_set(
        protected_instances.begin(), protected_instances.end());

    // 1. Collect per-row raw segment intervals from dbRows.
    using SInterval = std::pair<int, int>; // [sx_min, sx_max) in site units
    std::vector<std::vector<SInterval>> row_segs(num_rows);
    for (auto* row : rows) {
        const int rid = (row->getOrigin().y() - base_y) / site_h;
        const int sx0 = (row->getOrigin().x() - base_x) / site_w;
        const int sx1 = sx0 + row->getSiteCount();
        row_segs[rid].emplace_back(sx0, sx1);
    }

    // 2. Collect fixed/locked obstacles per row (including transformed halos).
    std::vector<std::vector<SInterval>> row_obs(num_rows);
    auto addObstacle = [&](int x_min, int y_min, int x_max, int y_max) {
        const int y0 = std::max(y_min, base_y);
        const int y1 = std::min(y_max, core_yh);
        if (y1 <= y0) {
            return;
        }
        const int x0 = std::max(x_min, base_x);
        const int x1 = std::min(x_max, core_xh);
        if (x1 <= x0) {
            return;
        }
        const int rid_lo =
            std::clamp((y0 - base_y) / site_h, 0, num_rows - 1);
        const int rid_hi =
            std::clamp((y1 - base_y - 1) / site_h, 0, num_rows - 1);
        const int sx0 = std::max(
            0, static_cast<int>(std::floor(double(x0 - base_x) / site_w)));
        const int sx1 = std::min(
            max_sites,
            static_cast<int>(std::ceil(double(x1 - base_x) / site_w)));
        if (sx1 <= sx0) {
            return;
        }
        for (int r = rid_lo; r <= rid_hi; ++r) {
            row_obs[r].emplace_back(sx0, sx1);
        }
    };

    // Match OpenDP (dbToOpendp.cpp / Grid.cpp): hard placement blockages carve
    // obstacles out of subrows, while soft blockages do not restrict detailed
    // placement legalization. Partial density blockages fall back to OpenDP.
    for (auto* blockage : block->getBlockages()) {
        if (!blockage || blockage->isSoft()) {
            continue;
        }
        if (blockage->getMaxDensity() > 0.0f) {
            return false;
        }
        if (auto* box = blockage->getBBox()) {
            addObstacle(box->xMin(), box->yMin(), box->xMax(), box->yMax());
        }
    }

    std::vector<odb::dbInst*> movable_insts;
    movable_insts.reserve(block->getInsts().size());
    for (auto* inst : block->getInsts()) {
        auto* master = inst->getMaster();
        const bool is_phys_only =
            master && (master->isFiller() || master->isEndCap() ||
                       master->getType() == odb::dbMasterType::CORE_WELLTAP);
        const bool is_locked = inst->isFixed() || inst->isDoNotTouch() ||
                               protected_set.contains(inst) || is_phys_only;
        if (is_locked) {
            if (inst->isPlaced()) {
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
                addObstacle(x_min, y_min, x_max, y_max);
            }
            continue;
        }
        if (!master || !master->isCore() ||
            static_cast<int>(master->getHeight()) != site_h ||
            master->getSite() != site ||
            master->getWidth() <= 0 ||
            static_cast<int>(master->getWidth()) % site_w != 0) {
            return false;
        }
        movable_insts.push_back(inst);
    }

    // 3. Subtract merged obstacles from merged row segments -> free Subrows.
    row_to_subrows_.assign(num_rows, {});
    for (int r = 0; r < num_rows; ++r) {
        auto& segs = row_segs[r];
        if (segs.empty()) {
            continue;
        }
        const int y_dbu = base_y + r * site_h;
        const auto oit = orient_of_y.find(y_dbu);
        if (oit == orient_of_y.end()) {
            continue;
        }
        std::sort(segs.begin(), segs.end());
        std::vector<SInterval> merged_segs;
        for (const auto& iv : segs) {
            if (merged_segs.empty() || iv.first > merged_segs.back().second) {
                merged_segs.push_back(iv);
            } else {
                merged_segs.back().second =
                    std::max(merged_segs.back().second, iv.second);
            }
        }
        auto& obs = row_obs[r];
        std::sort(obs.begin(), obs.end());
        std::vector<SInterval> merged_obs;
        for (const auto& iv : obs) {
            if (merged_obs.empty() || iv.first > merged_obs.back().second) {
                merged_obs.push_back(iv);
            } else {
                merged_obs.back().second =
                    std::max(merged_obs.back().second, iv.second);
            }
        }

        for (const auto& seg : merged_segs) {
            int cur = seg.first;
            for (const auto& ob : merged_obs) {
                if (ob.second <= cur) {
                    continue;
                }
                if (ob.first >= seg.second) {
                    break;
                }
                if (ob.first > cur) {
                    Subrow sr;
                    sr.id = static_cast<int>(subrows_.size());
                    sr.row_idx = r;
                    sr.y_dbu = y_dbu;
                    sr.orient = oit->second;
                    sr.sx_min = cur;
                    sr.sx_max = ob.first;
                    row_to_subrows_[r].push_back(sr.id);
                    subrows_.push_back(std::move(sr));
                }
                cur = std::max(cur, ob.second);
            }
            if (cur < seg.second) {
                Subrow sr;
                sr.id = static_cast<int>(subrows_.size());
                sr.row_idx = r;
                sr.y_dbu = y_dbu;
                sr.orient = oit->second;
                sr.sx_min = cur;
                sr.sx_max = seg.second;
                row_to_subrows_[r].push_back(sr.id);
                subrows_.push_back(std::move(sr));
            }
        }
    }
    if (subrows_.empty()) {
        return false;
    }

    block_ = block;
    site_ = site;
    site_w_ = site_w;
    site_h_ = site_h;
    base_x_ = base_x;
    base_y_ = base_y;
    num_rows_ = num_rows;
    max_sites_ = max_sites;

    // 4. Populate initial movable cells into their containing subrows.
    //    When right_pad_sites > 0, enforce uniform single-sided right padding
    //    on every movable cell (automatically stepping down to 0 if an
    //    ultra-dense block cannot accommodate uniform padding).
    long long total_subrow_cap = 0;
    for (const auto& sr : subrows_) {
        total_subrow_cap += std::max(0, sr.sx_max - sr.sx_min);
    }
    long long total_raw_sw = 0;
    for (auto* inst : movable_insts) {
        total_raw_sw += static_cast<int>(inst->getMaster()->getWidth()) / site_w_;
    }
    int max_try_pad = static_cast<int>(right_pad_sites);
    // Require at least 10% chip-wide padded headroom before locking uniform
    // right-side padding during live ECO search; denser chips adapt down to 0
    // here while keeping verified incremental legality through Stage::Legalize.
    const long long padded_cap_budget = (total_subrow_cap * 9LL) / 10LL;
    while (max_try_pad > 0 &&
           total_raw_sw +
                   static_cast<long long>(movable_insts.size()) * max_try_pad >
               padded_cap_budget) {
        --max_try_pad;
    }

    for (int eff_pad = max_try_pad; eff_pad >= 0; --eff_pad) {
        right_pad_sites_ = eff_pad;
        cells_.clear();
        inst_to_id_.clear();
        pending_cells_.clear();
        pending_rebind_.clear();
        tx_stack_.clear();
        overflow_failed_ = false;
        total_moved_cells_ = 0;
        max_disp_dbu_ = 0.0;
        for (auto& sr : subrows_) {
            sr.cells.clear();
            sr.clusters.clear();
            sr.used_sites = 0;
        }

        cells_.reserve(movable_insts.size() + 256);
        inst_to_id_.reserve(movable_insts.size() * 2 + 512);
        std::vector<int> needs_reinsert;

        for (auto* inst : movable_insts) {
            int ix = 0, iy = 0;
            inst->getLocation(ix, iy);
            const int sw =
                static_cast<int>(inst->getMaster()->getWidth()) / site_w_ +
                right_pad_sites_;
            const int tsx = static_cast<int>(
                std::llround(double(ix - base_x_) / double(site_w_)));
            const int trow = std::clamp(
                static_cast<int>(
                    std::llround(double(iy - base_y_) / double(site_h_))),
                0, num_rows_ - 1);

            const int cid = static_cast<int>(cells_.size());
            CellRec rec;
            rec.inst = inst;
            rec.name = inst->getName();
            rec.target_sx = tsx;
            rec.target_row = trow;
            rec.orig_sx = tsx;
            rec.orig_row = trow;
            rec.sw = sw;
            rec.cur_subrow = -1;
            rec.cur_sx = tsx;
            rec.alive = true;
            rec.is_original = true;
            cells_.push_back(rec);
            inst_to_id_.emplace(inst, cid);

            // Try exact containing subrow on trow:
            const bool exact_y = (iy == base_y_ + trow * site_h_);
            const bool exact_x = ((ix - base_x_) % site_w_ == 0);
            int matched_sr = -1;
            if (exact_y && exact_x) {
                for (int sr_id : row_to_subrows_[trow]) {
                    const auto& sr = subrows_[sr_id];
                    if (tsx >= sr.sx_min && tsx + sw <= sr.sx_max) {
                        matched_sr = sr_id;
                        break;
                    }
                }
            }
            if (matched_sr >= 0 &&
                subrows_[matched_sr].used_sites + sw <=
                    subrows_[matched_sr].sx_max - subrows_[matched_sr].sx_min) {
                auto& sr = subrows_[matched_sr];
                sr.cells.push_back(cid);
                sr.used_sites += sw;
                cells_[cid].cur_subrow = matched_sr;
                cells_[cid].cur_sx = tsx;
            } else {
                needs_reinsert.push_back(cid);
            }
        }

        // 5. Sort cells in every subrow and build initial non-overlapping clusters.
        for (int sr_id = 0; sr_id < static_cast<int>(subrows_.size()); ++sr_id) {
            auto& sr = subrows_[sr_id];
            if (sr.cells.empty()) {
                continue;
            }
            std::sort(sr.cells.begin(), sr.cells.end(), [&](int a, int b) {
                if (cells_[a].cur_sx != cells_[b].cur_sx) {
                    return cells_[a].cur_sx < cells_[b].cur_sx;
                }
                return a < b;
            });

            // Fast check: already strictly legal in this subrow?
            bool has_overlap = false;
            int prev_end = sr.sx_min;
            for (int cid : sr.cells) {
                if (cells_[cid].cur_sx < prev_end ||
                    cells_[cid].cur_sx + cells_[cid].sw > sr.sx_max) {
                    has_overlap = true;
                    break;
                }
                prev_end = cells_[cid].cur_sx + cells_[cid].sw;
            }
            if (!has_overlap) {
                // Preserve exact input positions as 1-cell (or touching) clusters!
                sr.clusters.reserve(sr.cells.size());
                for (int i = 0; i < static_cast<int>(sr.cells.size()); ++i) {
                    const int cid = sr.cells[i];
                    const auto& c = cells_[cid];
                    if (!sr.clusters.empty() &&
                        sr.clusters.back().sx + sr.clusters.back().sw ==
                            c.cur_sx) {
                        auto& cl = sr.clusters.back();
                        cl.q += double(c.target_sx - cl.sw);
                        cl.e += 1.0;
                        cl.sw += c.sw;
                        cl.end_idx = i + 1;
                    } else {
                        Cluster cl;
                        cl.sx = c.cur_sx;
                        cl.sw = c.sw;
                        cl.e = 1.0;
                        cl.q = double(c.target_sx);
                        cl.begin_idx = i;
                        cl.end_idx = i + 1;
                        sr.clusters.push_back(cl);
                    }
                }
            } else {
                collapseSubrowCells(sr_id, /*record_pending=*/true);
            }
        }

        // 6. Place any initially out-of-subrow / overflowing cells cleanly.
        bool reinsert_ok = true;
        for (int cid : needs_reinsert) {
            const int best_sr = selectBestSubrow(cid, /*prefer_sparse=*/false);
            if (best_sr < 0) {
                reinsert_ok = false;
                break;
            }
            placeCellInSubrow(cid, best_sr, /*is_trial=*/false,
                              /*prefer_sparse=*/false);
        }

        if (reinsert_ok) {
            active_ = true;
            original_cell_count_ = movable_insts.size();
            if (verifyLegal()) {
                if (right_pad_sites > 0 &&
                    static_cast<unsigned>(right_pad_sites_) < right_pad_sites) {
                    spdlog::info(
                        "inc-abacus: dense layout adapted right_pad {} -> {} sites",
                        right_pad_sites, right_pad_sites_);
                }
                spdlog::debug(
                    "inc-abacus: initialized {} cells across {} subrows "
                    "({} rows, site {}x{}, right_pad={})",
                    cells_.size(), subrows_.size(), num_rows_, site_w_, site_h_,
                    right_pad_sites_);
                return true;
            }
            active_ = false;
        }
    }
    return false;
}

void IncrementalAbacus::flushPendingRebinds() {
    if (!block_ || pending_rebind_.empty()) {
        return;
    }
    auto rebinds = std::move(pending_rebind_);
    pending_rebind_.clear();

    // Two-pass rebind cleanly handles OpenDB dbTable pointer swaps when
    // undoEco recreates multiple destroyed instances in LIFO order.
    for (const auto& [cid, name] : rebinds) {
        if (cid < 0 || static_cast<size_t>(cid) >= cells_.size() ||
            !cells_[cid].alive) {
            continue;
        }
        auto* old_ptr = cells_[cid].inst;
        if (old_ptr) {
            const auto it = inst_to_id_.find(old_ptr);
            if (it != inst_to_id_.end() && it->second == cid) {
                inst_to_id_.erase(it);
            }
        }
        cells_[cid].inst = nullptr;
    }
    for (const auto& [cid, name] : rebinds) {
        if (cid < 0 || static_cast<size_t>(cid) >= cells_.size() ||
            !cells_[cid].alive) {
            continue;
        }
        auto* live = block_->findInst(name.c_str());
        if (live) {
            cells_[cid].inst = live;
            inst_to_id_[live] = cid;
        } else {
            spdlog::debug("inc-abacus: rebind failed for cid={} name='{}'", cid,
                          name);
            overflow_failed_ = true;
        }
    }
}

void IncrementalAbacus::touchSubrow(int sr_id) {
    if (tx_stack_.empty() || sr_id < 0 ||
        sr_id >= static_cast<int>(subrows_.size())) {
        return;
    }
    auto& frame = tx_stack_.back();
    frame.saved_subrows.try_emplace(sr_id, subrows_[sr_id]);
}

void IncrementalAbacus::touchCell(int cid) {
    if (tx_stack_.empty() || cid < 0 ||
        cid >= static_cast<int>(cells_.size())) {
        return;
    }
    auto& frame = tx_stack_.back();
    if (static_cast<size_t>(cid) < frame.orig_num_cells) {
        frame.saved_cells.try_emplace(cid, cells_[cid]);
    }
}

void IncrementalAbacus::touchInstMap(odb::dbInst* inst) {
    if (tx_stack_.empty() || !inst) {
        return;
    }
    const auto it = inst_to_id_.find(inst);
    const int old_id = (it == inst_to_id_.end()) ? -1 : it->second;
    tx_stack_.back().saved_inst_map.emplace_back(inst, old_id);
}

void IncrementalAbacus::beginTx() {
    flushPendingRebinds();
    TxFrame frame;
    frame.orig_num_cells = cells_.size();
    frame.saved_overflow_failed = overflow_failed_;
    frame.saved_pending_cells = pending_cells_;
    tx_stack_.push_back(std::move(frame));
}

void IncrementalAbacus::commitTx() {
    flushPendingRebinds();
    if (tx_stack_.empty()) {
        return;
    }
    if (tx_stack_.size() == 1u) {
        tx_stack_.pop_back();
        return;
    }
    TxFrame child = std::move(tx_stack_.back());
    tx_stack_.pop_back();
    TxFrame& parent = tx_stack_.back();
    for (auto& [sr_id, sr] : child.saved_subrows) {
        parent.saved_subrows.try_emplace(sr_id, std::move(sr));
    }
    for (auto& [cid, rec] : child.saved_cells) {
        if (static_cast<size_t>(cid) < parent.orig_num_cells) {
            parent.saved_cells.try_emplace(cid, rec);
        }
    }
    for (const auto& entry : child.saved_inst_map) {
        parent.saved_inst_map.push_back(entry);
    }
    for (auto& rc : child.removed_cells) {
        if (static_cast<size_t>(rc.first) < parent.orig_num_cells) {
            parent.removed_cells.push_back(std::move(rc));
        }
    }
}

void IncrementalAbacus::rollbackTx() {
    if (tx_stack_.empty()) {
        return;
    }
    TxFrame frame = std::move(tx_stack_.back());
    tx_stack_.pop_back();
    for (auto& [sr_id, sr] : frame.saved_subrows) {
        subrows_[sr_id] = std::move(sr);
    }
    cells_.resize(frame.orig_num_cells);
    for (const auto& [cid, rec] : frame.saved_cells) {
        if (static_cast<size_t>(cid) < cells_.size()) {
            cells_[cid] = rec;
        }
    }
    for (auto it = frame.saved_inst_map.rbegin();
         it != frame.saved_inst_map.rend(); ++it) {
        if (it->second < 0) {
            inst_to_id_.erase(it->first);
        } else {
            inst_to_id_[it->first] = it->second;
        }
    }
    for (auto& rc : frame.removed_cells) {
        if (static_cast<size_t>(rc.first) < frame.orig_num_cells) {
            pending_rebind_.push_back(std::move(rc));
        }
    }
    overflow_failed_ = frame.saved_overflow_failed;
    pending_cells_ = std::move(frame.saved_pending_cells);
}

void IncrementalAbacus::collapseSubrowCells(int sr_id, bool record_pending) {
    auto& sr = subrows_[sr_id];
    sr.clusters.clear();
    if (sr.cells.empty()) {
        return;
    }
    sr.clusters.reserve(sr.cells.size());
    for (int i = 0; i < static_cast<int>(sr.cells.size()); ++i) {
        const int cid = sr.cells[i];
        const auto& c = cells_[cid];
        const int ideal_sx = clampSiteX(double(c.target_sx), sr.sx_min, sr.sx_max, c.sw);
        if (sr.clusters.empty() ||
            sr.clusters.back().sx + sr.clusters.back().sw <= ideal_sx) {
            Cluster cl;
            cl.sx = ideal_sx;
            cl.sw = c.sw;
            cl.e = 1.0;
            cl.q = double(c.target_sx);
            cl.begin_idx = i;
            cl.end_idx = i + 1;
            sr.clusters.push_back(cl);
        } else {
            auto& cl = sr.clusters.back();
            cl.q += double(c.target_sx - cl.sw);
            cl.e += 1.0;
            cl.sw += c.sw;
            cl.end_idx = i + 1;
            cl.sx = clampSiteX(cl.q / cl.e, sr.sx_min, sr.sx_max, cl.sw);
            while (sr.clusters.size() >= 2u) {
                auto& prev = sr.clusters[sr.clusters.size() - 2u];
                auto& curr = sr.clusters.back();
                if (prev.sx + prev.sw <= curr.sx) {
                    break;
                }
                prev.q += curr.q - curr.e * double(prev.sw);
                prev.e += curr.e;
                prev.sw += curr.sw;
                prev.end_idx = curr.end_idx;
                prev.sx = clampSiteX(prev.q / prev.e, sr.sx_min, sr.sx_max,
                                     prev.sw);
                sr.clusters.pop_back();
            }
        }
    }
    for (const auto& cl : sr.clusters) {
        int x = cl.sx;
        for (int i = cl.begin_idx; i < cl.end_idx; ++i) {
            const int cid = sr.cells[i];
            if (cells_[cid].cur_sx != x || cells_[cid].cur_subrow != sr_id) {
                touchCell(cid);
                cells_[cid].cur_sx = x;
                cells_[cid].cur_subrow = sr_id;
                if (record_pending) {
                    pending_cells_.push_back(cid);
                }
            }
            x += cells_[cid].sw;
        }
    }
}

void IncrementalAbacus::detachCellFromSubrow(int cid) {
    const int sr_id = cells_[cid].cur_subrow;
    if (sr_id < 0) {
        return;
    }
    touchSubrow(sr_id);
    touchCell(cid);
    auto& sr = subrows_[sr_id];
    const auto it = std::find(sr.cells.begin(), sr.cells.end(), cid);
    if (it != sr.cells.end()) {
        const int pos = static_cast<int>(it - sr.cells.begin());
        sr.cells.erase(it);
        sr.used_sites -= cells_[cid].sw;

        // Rebuild cluster descriptors ONLY for the affected cluster while
        // keeping all remaining cells at their exact current legal positions
        // (zero disturbance to innocent neighbors!).
        int cl_idx = -1;
        for (int k = 0; k < static_cast<int>(sr.clusters.size()); ++k) {
            if (pos >= sr.clusters[k].begin_idx && pos < sr.clusters[k].end_idx) {
                cl_idx = k;
                break;
            }
        }
        if (cl_idx >= 0) {
            const int b = sr.clusters[cl_idx].begin_idx;
            const int e = sr.clusters[cl_idx].end_idx - 1; // post-erase end
            // Shift subsequent cluster index ranges down by 1.
            for (int k = cl_idx + 1; k < static_cast<int>(sr.clusters.size());
                 ++k) {
                --sr.clusters[k].begin_idx;
                --sr.clusters[k].end_idx;
            }
            sr.clusters.erase(sr.clusters.begin() + cl_idx);

            // Split [b, e) into touching runs preserving exact cur_sx:
            std::vector<Cluster> repl;
            for (int i = b; i < e; ++i) {
                const int oid = sr.cells[i];
                const auto& oc = cells_[oid];
                if (!repl.empty() &&
                    repl.back().sx + repl.back().sw == oc.cur_sx) {
                    auto& cl = repl.back();
                    cl.q += double(oc.target_sx - cl.sw);
                    cl.e += 1.0;
                    cl.sw += oc.sw;
                    cl.end_idx = i + 1;
                } else {
                    Cluster cl;
                    cl.sx = oc.cur_sx;
                    cl.sw = oc.sw;
                    cl.e = 1.0;
                    cl.q = double(oc.target_sx);
                    cl.begin_idx = i;
                    cl.end_idx = i + 1;
                    repl.push_back(cl);
                }
            }
            sr.clusters.insert(sr.clusters.begin() + cl_idx, repl.begin(),
                               repl.end());
        }
    }
    cells_[cid].cur_subrow = -1;
}

double IncrementalAbacus::placeCellInSubrow(int cid, int sr_id, bool is_trial,
                                            bool prefer_sparse) {
    const auto& sr_const = subrows_[sr_id];
    const auto& cell = cells_[cid];
    const int cap_sites = sr_const.sx_max - sr_const.sx_min;
    if (sr_const.used_sites + cell.sw > cap_sites) {
        return kInfCost;
    }

    // Insertion position ordered by center x (existing cells use their live
    // legal center_x, matching user's abacus.cpp updateOrder!).
    const double ins_cx = double(cell.target_sx) + 0.5 * double(cell.sw);
    int pos = static_cast<int>(
        std::lower_bound(sr_const.cells.begin(), sr_const.cells.end(), ins_cx,
                         [&](int other_id, double key) {
                             const auto& o = cells_[other_id];
                             return double(o.cur_sx) + 0.5 * double(o.sw) < key;
                         }) -
        sr_const.cells.begin());

    // Local copy of clusters & cell order for bidirectional collapse.
    // Note: a typical subrow has ~10..80 cells, so local scratch copy is <1 us!
    std::vector<int> trial_cells = sr_const.cells;
    trial_cells.insert(trial_cells.begin() + pos, cid);

    std::vector<Cluster> trial_clusters;
    trial_clusters.reserve(sr_const.clusters.size() + 2u);

    // Find which existing cluster `pos` falls into (or between).
    int active_k = -1;
    for (int k = 0; k < static_cast<int>(sr_const.clusters.size()); ++k) {
        const auto& cl = sr_const.clusters[k];
        if (pos <= cl.begin_idx) {
            if (active_k < 0) {
                // Insert new singleton cluster for `cid` right before `k`:
                Cluster nc;
                nc.sx = clampSiteX(double(cell.target_sx), sr_const.sx_min,
                                   sr_const.sx_max, cell.sw);
                nc.sw = cell.sw;
                nc.e = 1.0;
                nc.q = double(cell.target_sx);
                nc.begin_idx = pos;
                nc.end_idx = pos + 1;
                active_k = static_cast<int>(trial_clusters.size());
                trial_clusters.push_back(nc);
            }
            Cluster shifted = cl;
            shifted.begin_idx += 1;
            shifted.end_idx += 1;
            trial_clusters.push_back(shifted);
        } else if (pos < cl.end_idx) {
            // `cid` lands strictly inside existing cluster `cl`: rebuild this
            // single cluster with `cid` spliced in at `pos`.
            Cluster merged;
            merged.begin_idx = cl.begin_idx;
            merged.end_idx = cl.end_idx + 1;
            merged.sw = 0;
            merged.e = 0.0;
            merged.q = 0.0;
            for (int i = merged.begin_idx; i < merged.end_idx; ++i) {
                const auto& mc = cells_[trial_cells[i]];
                merged.q += double(mc.target_sx - merged.sw);
                merged.e += 1.0;
                merged.sw += mc.sw;
            }
            merged.sx = clampSiteX(merged.q / merged.e, sr_const.sx_min,
                                   sr_const.sx_max, merged.sw);
            active_k = static_cast<int>(trial_clusters.size());
            trial_clusters.push_back(merged);
        } else {
            trial_clusters.push_back(cl);
        }
    }
    if (active_k < 0) {
        Cluster nc;
        nc.sx = clampSiteX(double(cell.target_sx), sr_const.sx_min,
                           sr_const.sx_max, cell.sw);
        nc.sw = cell.sw;
        nc.e = 1.0;
        nc.q = double(cell.target_sx);
        nc.begin_idx = pos;
        nc.end_idx = pos + 1;
        active_k = static_cast<int>(trial_clusters.size());
        trial_clusters.push_back(nc);
    }

    // Bidirectional Abacus collapse around `active_k` (user's abacus.h lines 125-172):
    while (true) {
        auto& cur = trial_clusters[active_k];
        cur.sx = clampSiteX(cur.q / cur.e, sr_const.sx_min, sr_const.sx_max,
                            cur.sw);
        if (active_k > 0 &&
            trial_clusters[active_k - 1].sx + trial_clusters[active_k - 1].sw >
                cur.sx) {
            auto& prev = trial_clusters[active_k - 1];
            prev.q += cur.q - cur.e * double(prev.sw);
            prev.e += cur.e;
            prev.sw += cur.sw;
            prev.end_idx = cur.end_idx;
            trial_clusters.erase(trial_clusters.begin() + active_k);
            --active_k;
            continue;
        }
        if (active_k + 1 < static_cast<int>(trial_clusters.size()) &&
            cur.sx + cur.sw > trial_clusters[active_k + 1].sx) {
            const auto& next = trial_clusters[active_k + 1];
            cur.q += next.q - next.e * double(cur.sw);
            cur.e += next.e;
            cur.sw += next.sw;
            cur.end_idx = next.end_idx;
            trial_clusters.erase(trial_clusters.begin() + (active_k + 1));
            continue;
        }
        break;
    }

    // Compute exact quadratic displacement delta over ONLY the single final
    // merged cluster `trial_clusters[active_k]`:
    const auto& final_cl = trial_clusters[active_k];
    const bool protect_orig_neighbors =
        prefer_zero_disp_insert_ && !cell.is_original;
    double inc_cost = 0.0;
    int x = final_cl.sx;
    for (int i = final_cl.begin_idx; i < final_cl.end_idx; ++i) {
        const int id = trial_cells[i];
        const auto& c = cells_[id];
        const double dx_after = double(x - c.target_sx) * double(site_w_);
        if (id == cid) {
            const double dy_after =
                double(sr_const.row_idx - c.target_row) * double(site_h_);
            inc_cost += dx_after * dx_after + dy_after * dy_after;
        } else {
            const double dx_before =
                double(c.cur_sx - c.target_sx) * double(site_w_);
            const double delta_sq = dx_after * dx_after - dx_before * dx_before;
            if (protect_orig_neighbors && c.is_original) {
                const double moved_dbu =
                    std::abs(double(x - c.cur_sx)) * double(site_w_);
                inc_cost += 16.0 * std::max(0.0, delta_sq) +
                            16.0 * moved_dbu * moved_dbu;
            } else {
                inc_cost += delta_sq;
            }
        }
        x += c.sw;
    }

    // Mild congestion-avoidance bias for newly inserted buffers so they prefer
    // nearby subrows with free whitespace instead of jamming 98%-full rows.
    if (prefer_sparse && cap_sites > 0) {
        const double after_util =
            double(sr_const.used_sites + cell.sw) / double(cap_sites);
        if (after_util > 0.85) {
            const double excess = after_util - 0.85;
            inc_cost += double(site_w_) * double(site_w_) * 6.0 * excess *
                        (1.0 / std::max(0.02, 1.0 - after_util));
        }
    }

    if (is_trial) {
        return inc_cost;
    }

    // Commit into subrow `sr_id` & record touched cells:
    touchSubrow(sr_id);
    auto& sr = subrows_[sr_id];
    sr.cells = std::move(trial_cells);
    sr.clusters = std::move(trial_clusters);
    sr.used_sites += cell.sw;

    x = sr.clusters[active_k].sx;
    for (int i = sr.clusters[active_k].begin_idx;
         i < sr.clusters[active_k].end_idx; ++i) {
        const int id = sr.cells[i];
        if (id == cid || cells_[id].cur_sx != x ||
            cells_[id].cur_subrow != sr_id) {
            touchCell(id);
            cells_[id].cur_sx = x;
            cells_[id].cur_subrow = sr_id;
            pending_cells_.push_back(id);
        }
        x += cells_[id].sw;
    }
    return inc_cost;
}

int IncrementalAbacus::selectBestSubrow(int cid, bool prefer_sparse,
                                        int preferred_sr) {
    const auto& c = cells_[cid];
    double best_cost = kInfCost;
    int best_sr = -1;

    auto evalSubrow = [&](int sr_id) {
        const auto& sr = subrows_[sr_id];
        if (sr.used_sites + c.sw > sr.sx_max - sr.sx_min) {
            return;
        }
        // Fast lower-bound prune on vertical + horizontal subrow distance:
        const double dy = double(sr.row_idx - c.target_row) * double(site_h_);
        double dx_lb = 0.0;
        if (c.target_sx < sr.sx_min) {
            dx_lb = double(sr.sx_min - c.target_sx) * double(site_w_);
        } else if (c.target_sx + c.sw > sr.sx_max) {
            dx_lb = double(c.target_sx + c.sw - sr.sx_max) * double(site_w_);
        }
        if (dx_lb * dx_lb + dy * dy >= best_cost) {
            return;
        }
        const double cost =
            placeCellInSubrow(cid, sr_id, /*is_trial=*/true, prefer_sparse);
        if (cost < best_cost) {
            best_cost = cost;
            best_sr = sr_id;
        }
    };

    if (preferred_sr >= 0 && preferred_sr < static_cast<int>(subrows_.size())) {
        evalSubrow(preferred_sr);
    }

    // Expanding row window around target_row (matches user's abacus.cpp
    // windowSize=4, expanding automatically only if local rows are full!).
    const std::array<int, 4> windows = {4, 12, 32, num_rows_};
    int evaluated_lo = c.target_row + 1;
    int evaluated_hi = c.target_row;
    for (int win : windows) {
        const int r_lo = std::max(0, c.target_row - win);
        const int r_hi = std::min(num_rows_ - 1, c.target_row + win);
        for (int r = r_lo; r <= r_hi; ++r) {
            if (r >= evaluated_lo && r <= evaluated_hi) {
                continue;
            }
            for (int sr_id : row_to_subrows_[r]) {
                if (sr_id == preferred_sr) {
                    continue;
                }
                evalSubrow(sr_id);
            }
        }
        evaluated_lo = r_lo;
        evaluated_hi = r_hi;
        if (best_sr >= 0) {
            // Once a feasible row is found within window, stop unless the
            // vertical distance to the next ring is still cheaper than best_cost.
            const double next_dy = double(win + 1) * double(site_h_);
            if (next_dy * next_dy >= best_cost) {
                break;
            }
        }
    }
    return best_sr;
}

bool IncrementalAbacus::insertCell(odb::dbInst* inst, int target_x_dbu,
                                   int target_y_dbu) {
    if (!active_ || !inst || !inst->getMaster()) {
        return false;
    }
    flushPendingRebinds();
    auto* master = inst->getMaster();
    if (!master->isCore() || static_cast<int>(master->getHeight()) != site_h_ ||
        master->getSite() != site_ || master->getWidth() <= 0 ||
        static_cast<int>(master->getWidth()) % site_w_ != 0) {
        overflow_failed_ = true;
        return false;
    }
    if (const auto it = inst_to_id_.find(inst);
        it != inst_to_id_.end() && cells_[it->second].alive) {
        return moveCell(inst, target_x_dbu, target_y_dbu);
    }

    const int sw =
        static_cast<int>(master->getWidth()) / site_w_ + right_pad_sites_;
    const int tsx = std::clamp(
        static_cast<int>(
            std::llround(double(target_x_dbu - base_x_) / double(site_w_))),
        0, std::max(0, max_sites_ - sw));
    const int trow = std::clamp(
        static_cast<int>(
            std::llround(double(target_y_dbu - base_y_) / double(site_h_))),
        0, num_rows_ - 1);

    const int cid = static_cast<int>(cells_.size());
    CellRec rec;
    rec.inst = inst;
    rec.name = inst->getName();
    rec.target_sx = tsx;
    rec.target_row = trow;
    rec.orig_sx = tsx;
    rec.orig_row = trow;
    rec.sw = sw;
    rec.cur_subrow = -1;
    rec.cur_sx = tsx;
    rec.alive = true;
    rec.is_original = false;

    if (prefer_zero_disp_insert_) {
        int gap_sr = -1;
        int gap_sx = tsx;
        const int max_row_rad = zero_disp_max_row_rad_;
        const int max_l1_dbu = zero_disp_max_l1_rows_ * site_h_;
        if (findNearestZeroDispGap(tsx, trow, sw, max_row_rad, max_l1_dbu,
                                   gap_sr, gap_sx)) {
            rec.target_sx = gap_sx;
            rec.target_row = subrows_[gap_sr].row_idx;
            rec.cur_sx = gap_sx;
            cells_.push_back(rec);
            touchInstMap(inst);
            inst_to_id_[inst] = cid;
            placeCellInSubrow(cid, gap_sr, /*is_trial=*/false,
                              /*prefer_sparse=*/false);
            return true;
        }
    }

    cells_.push_back(rec);
    touchInstMap(inst);
    inst_to_id_[inst] = cid;

    const int best_sr = selectBestSubrow(cid, /*prefer_sparse=*/true);
    if (best_sr < 0) {
        // Undo new cell entry cleanly and mark overflow so fallback legalizes.
        cells_.pop_back();
        inst_to_id_.erase(inst);
        overflow_failed_ = true;
        return false;
    }
    placeCellInSubrow(cid, best_sr, /*is_trial=*/false,
                      /*prefer_sparse=*/true);
    return true;
}

bool IncrementalAbacus::findNearestZeroDispGap(int target_sx, int target_row,
                                               int sw, int max_row_radius,
                                               int max_l1_dbu, int& out_sr,
                                               int& out_sx) const {
    out_sr = -1;
    out_sx = target_sx;
    if (!active_ || sw <= 0) {
        return false;
    }
    int best_l1 = max_l1_dbu + 1;
    auto checkRow = [&](int r) {
        if (r < 0 || r >= num_rows_) {
            return;
        }
        const int dy = std::abs(r - target_row) * site_h_;
        if (dy >= best_l1) {
            return;
        }
        for (int sr_id : row_to_subrows_[r]) {
            const auto& sr = subrows_[sr_id];
            if (sr.used_sites + sw > sr.sx_max - sr.sx_min) {
                continue;
            }
            // Quick horizontal prune against subrow span:
            int dx_min = 0;
            if (target_sx + sw <= sr.sx_min) {
                dx_min = (sr.sx_min - target_sx) * site_w_;
            } else if (target_sx >= sr.sx_max) {
                dx_min = (target_sx - (sr.sx_max - sw)) * site_w_;
            }
            if (dy + dx_min >= best_l1) {
                continue;
            }
            auto evalGap = [&](int g_lo, int g_hi) {
                if (g_hi - g_lo < sw) {
                    return;
                }
                const int sx = std::clamp(target_sx, g_lo, g_hi - sw);
                const int l1 = dy + std::abs(sx - target_sx) * site_w_;
                if (l1 < best_l1) {
                    best_l1 = l1;
                    out_sr = sr_id;
                    out_sx = sx;
                }
            };
            int prev_end = sr.sx_min;
            for (const auto& cl : sr.clusters) {
                if (cl.sx > prev_end) {
                    evalGap(prev_end, cl.sx);
                }
                prev_end = cl.sx + cl.sw;
            }
            if (sr.sx_max > prev_end) {
                evalGap(prev_end, sr.sx_max);
            }
        }
    };
    checkRow(target_row);
    for (int dr = 1; dr <= max_row_radius; ++dr) {
        if (dr * site_h_ >= best_l1) {
            break;
        }
        checkRow(target_row - dr);
        checkRow(target_row + dr);
    }
    return out_sr >= 0;
}

double IncrementalAbacus::simulateSubrowOrigDispDbu(int tsx, int sw, int sr_id,
                                                    int ignore_cid,
                                                    int& out_landed_sx) const {
    out_landed_sx = tsx;
    if (sr_id < 0 || sr_id >= static_cast<int>(subrows_.size())) {
        return kInfCost;
    }
    const auto& sr = subrows_[sr_id];
    const int cap_sites = sr.sx_max - sr.sx_min;
    int base_used = sr.used_sites;
    if (ignore_cid >= 0 && cells_[ignore_cid].cur_subrow == sr_id) {
        base_used -= cells_[ignore_cid].sw;
    }
    if (base_used + sw > cap_sites) {
        return kInfCost;
    }

    const int n_sr = static_cast<int>(sr.cells.size());
    const double ins_cx = double(tsx) + 0.5 * double(sw);
    const int ideal_cand_sx = clampSiteX(double(tsx), sr.sx_min, sr.sx_max, sw);

    // Binary-search insertion position by cell center in the sorted subrow.
    auto cellCenter = [&](int oid) -> double {
        const auto& c = cells_[oid];
        return double(c.cur_sx) + 0.5 * double(c.sw);
    };
    int lo = 0, hi = n_sr;
    while (lo < hi) {
        const int mid = lo + (hi - lo) / 2;
        if (cellCenter(sr.cells[mid]) < ins_cx) {
            lo = mid + 1;
        } else {
            hi = mid;
        }
    }
    const int ins_pos = lo;

    // Locate ignore_cid in this subrow (if present) via local scan / binary search.
    int ig_pos = -1;
    if (ignore_cid >= 0 && cells_[ignore_cid].cur_subrow == sr_id) {
        const double ig_cx = cellCenter(ignore_cid);
        int ilo = 0, ihi = n_sr;
        while (ilo < ihi) {
            const int mid = ilo + (ihi - ilo) / 2;
            if (cellCenter(sr.cells[mid]) < ig_cx) {
                ilo = mid + 1;
            } else {
                ihi = mid;
            }
        }
        for (int k = std::max(0, ilo - 2); k < std::min(n_sr, ilo + 3); ++k) {
            if (sr.cells[k] == ignore_cid) {
                ig_pos = k;
                break;
            }
        }
        if (ig_pos < 0) {
            for (int k = 0; k < n_sr; ++k) {
                if (sr.cells[k] == ignore_cid) {
                    ig_pos = k;
                    break;
                }
            }
        }
    }

    // O(log N) exact zero-overlap fast path:
    // Case A: brand-new insertion strictly fitting inside an existing gap.
    if (ig_pos < 0) {
        const int left_lim =
            (ins_pos > 0)
                ? (cells_[sr.cells[ins_pos - 1]].cur_sx +
                   cells_[sr.cells[ins_pos - 1]].sw)
                : sr.sx_min;
        const int right_lim =
            (ins_pos < n_sr) ? cells_[sr.cells[ins_pos]].cur_sx : sr.sx_max;
        if (left_lim <= ideal_cand_sx && ideal_cand_sx + sw <= right_lim) {
            out_landed_sx = ideal_cand_sx;
            if (ignore_cid >= 0 && cells_[ignore_cid].is_original) {
                const auto& oc = cells_[ignore_cid];
                const int before_row = (oc.cur_subrow >= 0)
                                           ? subrows_[oc.cur_subrow].row_idx
                                           : oc.orig_row;
                const double before_l1 =
                    std::abs(double(oc.cur_sx - oc.orig_sx)) * site_w_ +
                    std::abs(double(before_row - oc.orig_row)) * site_h_;
                const double after_l1 =
                    std::abs(double(ideal_cand_sx - oc.orig_sx)) * site_w_ +
                    std::abs(double(sr.row_idx - oc.orig_row)) * site_h_;
                return after_l1 - before_l1;
            }
            return 0.0;
        }
    } else {
        // Case B: in-place resize of an isolated singleton cluster whose new
        // width still fits strictly inside its existing free whitespace gap.
        const auto& oc = cells_[ignore_cid];
        const int left_lim =
            (ig_pos > 0)
                ? (cells_[sr.cells[ig_pos - 1]].cur_sx +
                   cells_[sr.cells[ig_pos - 1]].sw)
                : sr.sx_min;
        const int right_lim =
            (ig_pos + 1 < n_sr) ? cells_[sr.cells[ig_pos + 1]].cur_sx
                                : sr.sx_max;
        const bool was_isolated =
            (ig_pos == 0 || left_lim < oc.cur_sx) &&
            (ig_pos + 1 == n_sr || oc.cur_sx + oc.sw < right_lim);
        if (was_isolated && left_lim <= ideal_cand_sx &&
            ideal_cand_sx + sw <= right_lim) {
            out_landed_sx = ideal_cand_sx;
            if (!oc.is_original) {
                return 0.0;
            }
            const double before_dx =
                std::abs(double(oc.cur_sx - oc.orig_sx)) * site_w_;
            const double after_dx =
                std::abs(double(ideal_cand_sx - oc.orig_sx)) * site_w_;
            return after_dx - before_dx;
        }
    }

    // Exact whitespace-barrier local windowing (O(local cluster) with thread-local
    // scratch buffers and automatic full-subrow fallback if boundaries touch).
    auto collapseWindow = [&](int win_l, int win_r, int bound_sx_min,
                              int bound_sx_max, bool& hit_boundary,
                              int& landed_sx) -> double {
        thread_local std::vector<int> trial_cells;
        thread_local std::vector<Cluster> trial_clusters;
        trial_cells.clear();
        trial_clusters.clear();
        const int win_len = win_r - win_l;
        if (static_cast<int>(trial_cells.capacity()) < win_len + 1) {
            trial_cells.reserve(static_cast<size_t>(win_len) + 1u);
        }
        bool inserted = false;
        for (int k = win_l; k < win_r; ++k) {
            const int oid = sr.cells[k];
            if (oid == ignore_cid) {
                continue;
            }
            if (!inserted && cellCenter(oid) >= ins_cx) {
                trial_cells.push_back(-1);
                inserted = true;
            }
            trial_cells.push_back(oid);
        }
        if (!inserted) {
            trial_cells.push_back(-1);
        }

        for (int i = 0; i < static_cast<int>(trial_cells.size()); ++i) {
            const int id = trial_cells[i];
            const int c_tsx = (id < 0) ? tsx : cells_[id].target_sx;
            const int c_sw = (id < 0) ? sw : cells_[id].sw;
            const int ideal_sx =
                clampSiteX(double(c_tsx), sr.sx_min, sr.sx_max, c_sw);
            if (trial_clusters.empty() ||
                trial_clusters.back().sx + trial_clusters.back().sw <= ideal_sx) {
                Cluster cl;
                cl.sx = ideal_sx;
                cl.sw = c_sw;
                cl.e = 1.0;
                cl.q = double(c_tsx);
                cl.begin_idx = i;
                cl.end_idx = i + 1;
                trial_clusters.push_back(cl);
            } else {
                auto& cl = trial_clusters.back();
                cl.q += double(c_tsx - cl.sw);
                cl.e += 1.0;
                cl.sw += c_sw;
                cl.end_idx = i + 1;
                cl.sx = clampSiteX(cl.q / cl.e, sr.sx_min, sr.sx_max, cl.sw);
                while (trial_clusters.size() >= 2u) {
                    auto& prev = trial_clusters[trial_clusters.size() - 2u];
                    auto& curr = trial_clusters.back();
                    if (prev.sx + prev.sw <= curr.sx) {
                        break;
                    }
                    prev.q += curr.q - curr.e * double(prev.sw);
                    prev.e += curr.e;
                    prev.sw += curr.sw;
                    prev.end_idx = curr.end_idx;
                    prev.sx =
                        clampSiteX(prev.q / prev.e, sr.sx_min, sr.sx_max, prev.sw);
                    trial_clusters.pop_back();
                }
            }
        }

        hit_boundary = false;
        if (!trial_clusters.empty()) {
            if (win_l > 0 && trial_clusters.front().sx <= bound_sx_min) {
                hit_boundary = true;
            }
            if (win_r < n_sr &&
                trial_clusters.back().sx + trial_clusters.back().sw >=
                    bound_sx_max) {
                hit_boundary = true;
            }
        }
        if (hit_boundary) {
            return 0.0;
        }

        double delta_orig_l1 = 0.0;
        for (const auto& cl : trial_clusters) {
            int x = cl.sx;
            for (int i = cl.begin_idx; i < cl.end_idx; ++i) {
                const int id = trial_cells[i];
                if (id < 0) {
                    landed_sx = x;
                    if (ignore_cid >= 0 && cells_[ignore_cid].is_original) {
                        const auto& oc = cells_[ignore_cid];
                        const int before_row =
                            (oc.cur_subrow >= 0) ? subrows_[oc.cur_subrow].row_idx
                                                 : oc.orig_row;
                        const double before_l1 =
                            std::abs(double(oc.cur_sx - oc.orig_sx)) * site_w_ +
                            std::abs(double(before_row - oc.orig_row)) * site_h_;
                        const double after_l1 =
                            std::abs(double(x - oc.orig_sx)) * site_w_ +
                            std::abs(double(sr.row_idx - oc.orig_row)) * site_h_;
                        delta_orig_l1 += (after_l1 - before_l1);
                    }
                    x += sw;
                } else {
                    const auto& c = cells_[id];
                    if (c.is_original && x != c.cur_sx) {
                        const double before_dx =
                            std::abs(double(c.cur_sx - c.orig_sx)) * site_w_;
                        const double after_dx =
                            std::abs(double(x - c.orig_sx)) * site_w_;
                        delta_orig_l1 += (after_dx - before_dx);
                    }
                    x += c.sw;
                }
            }
        }
        return delta_orig_l1;
    };

    // Expand window [win_l, win_r) around [anchor_l, anchor_r) until each side
    // stops at a strict whitespace gap with cumulative absorbed free space >= req_gap.
    const int anchor_l = (ig_pos >= 0) ? std::min(ins_pos, ig_pos) : ins_pos;
    const int anchor_r =
        (ig_pos >= 0) ? std::max(ins_pos, ig_pos + 1) : ins_pos;
    const int req_gap =
        (ig_pos >= 0) ? std::max(1, std::abs(sw - cells_[ignore_cid].sw) + 2)
                      : (sw + 2);
    if (n_sr > 24) {
        int win_l = anchor_l;
        int free_l = 0;
        while (win_l > 0) {
            const int prev_right =
                cells_[sr.cells[win_l - 1]].cur_sx + cells_[sr.cells[win_l - 1]].sw;
            const int cur_left =
                (win_l < n_sr) ? cells_[sr.cells[win_l]].cur_sx : sr.sx_max;
            const int gap = std::max(0, cur_left - prev_right);
            if (gap > 0) {
                free_l += gap;
                if (free_l >= req_gap && prev_right < ideal_cand_sx) {
                    break;
                }
            }
            --win_l;
        }
        int win_r = anchor_r;
        int free_r = 0;
        while (win_r < n_sr) {
            const int prev_right =
                (win_r > 0) ? (cells_[sr.cells[win_r - 1]].cur_sx +
                               cells_[sr.cells[win_r - 1]].sw)
                            : sr.sx_min;
            const int next_left = cells_[sr.cells[win_r]].cur_sx;
            const int gap = std::max(0, next_left - prev_right);
            if (gap > 0) {
                free_r += gap;
                if (free_r >= req_gap && ideal_cand_sx + sw < next_left) {
                    break;
                }
            }
            ++win_r;
        }
        if (win_l > 0 || win_r < n_sr) {
            const int bound_l =
                (win_l > 0)
                    ? (cells_[sr.cells[win_l - 1]].cur_sx +
                       cells_[sr.cells[win_l - 1]].sw)
                    : sr.sx_min;
            const int bound_r =
                (win_r < n_sr) ? cells_[sr.cells[win_r]].cur_sx : sr.sx_max;
            bool hit_boundary = false;
            int local_landed = tsx;
            const double local_disp = collapseWindow(
                win_l, win_r, bound_l, bound_r, hit_boundary, local_landed);
            if (!hit_boundary) {
                out_landed_sx = local_landed;
                return local_disp;
            }
        }
    }

    bool dummy_hit = false;
    return collapseWindow(0, n_sr, sr.sx_min, sr.sx_max, dummy_hit,
                          out_landed_sx);
}

IncrementalAbacus::InsertDispEstimate
IncrementalAbacus::estimateInsertDisplacement(int target_x_dbu,
                                              int target_y_dbu, int cell_w_dbu,
                                              double dbu_per_micron) const {
    InsertDispEstimate est;
    est.snapped_x_dbu = target_x_dbu;
    est.snapped_y_dbu = target_y_dbu;
    if (!active_ || cell_w_dbu <= 0 || cell_w_dbu % site_w_ != 0 ||
        dbu_per_micron <= 0.0) {
        return est;
    }
    const int sw = cell_w_dbu / site_w_ + right_pad_sites_;
    const int tsx = std::clamp(
        static_cast<int>(
            std::llround(double(target_x_dbu - base_x_) / double(site_w_))),
        0, std::max(0, max_sites_ - sw));
    const int trow = std::clamp(
        static_cast<int>(
            std::llround(double(target_y_dbu - base_y_) / double(site_h_))),
        0, num_rows_ - 1);

    if (prefer_zero_disp_insert_) {
        int gap_sr = -1;
        int gap_sx = tsx;
        if (findNearestZeroDispGap(tsx, trow, sw, zero_disp_max_row_rad_,
                                   zero_disp_max_l1_rows_ * site_h_, gap_sr,
                                   gap_sx)) {
            est.feasible = true;
            est.orig_disp_delta_um = 0.0;
            est.snapped_x_dbu = base_x_ + gap_sx * site_w_;
            est.snapped_y_dbu = subrows_[gap_sr].y_dbu;
            return est;
        }
    }

    double best_score = kInfCost;
    double best_orig_l1_dbu = 0.0;
    int best_sr = -1;
    int best_sx = tsx;
    const int r_lo = std::max(0, trow - 4);
    const int r_hi = std::min(num_rows_ - 1, trow + 4);
    for (int r = r_lo; r <= r_hi; ++r) {
        for (int sr_id : row_to_subrows_[r]) {
            int landed_sx = tsx;
            const double orig_l1 =
                simulateSubrowOrigDispDbu(tsx, sw, sr_id, -1, landed_sx);
            if (!std::isfinite(orig_l1)) {
                continue;
            }
            const double detour =
                std::abs(double(landed_sx - tsx)) * site_w_ +
                std::abs(double(r - trow)) * site_h_;
            const double score = 8.0 * std::max(0.0, orig_l1) + detour;
            if (score < best_score) {
                best_score = score;
                best_orig_l1_dbu = orig_l1;
                best_sr = sr_id;
                best_sx = landed_sx;
            }
        }
    }
    if (best_sr >= 0) {
        est.feasible = true;
        est.orig_disp_delta_um =
            std::max(0.0, best_orig_l1_dbu) / dbu_per_micron;
        est.snapped_x_dbu = base_x_ + best_sx * site_w_;
        est.snapped_y_dbu = subrows_[best_sr].y_dbu;
    }
    return est;
}

double IncrementalAbacus::estimateResizeDisplacementUm(
    odb::dbInst* inst, int new_width_dbu, double dbu_per_micron) const {
    if (!active_ || !inst || new_width_dbu <= 0 ||
        new_width_dbu % site_w_ != 0 || dbu_per_micron <= 0.0) {
        return 0.0;
    }
    const auto it = inst_to_id_.find(inst);
    if (it == inst_to_id_.end() || !cells_[it->second].alive) {
        return 0.0;
    }
    const int cid = it->second;
    const auto& c = cells_[cid];
    const int new_sw = new_width_dbu / site_w_ + right_pad_sites_;
    if (new_sw <= c.sw) {
        return 0.0; // Same width or downsize = strictly 0 displacement!
    }
    const int sr_id = c.cur_subrow;
    if (sr_id < 0 || sr_id >= static_cast<int>(subrows_.size())) {
        return 0.0;
    }
    const auto& sr = subrows_[sr_id];
    const auto pos_it = std::find(sr.cells.begin(), sr.cells.end(), cid);
    if (pos_it != sr.cells.end()) {
        const int pos = static_cast<int>(pos_it - sr.cells.begin());
        const int prev_end =
            (pos > 0) ? (cells_[sr.cells[pos - 1]].cur_sx +
                         cells_[sr.cells[pos - 1]].sw)
                      : sr.sx_min;
        const int next_sx =
            (pos + 1 < static_cast<int>(sr.cells.size()))
                ? cells_[sr.cells[pos + 1]].cur_sx
                : sr.sx_max;
        if (c.cur_sx + new_sw <= next_sx) {
            return 0.0; // Fits directly into right whitespace = 0 displacement!
        }
        if (prefer_zero_disp_insert_ && prev_end + new_sw <= next_sx) {
            if (!c.is_original) {
                return 0.0;
            }
            const int new_sx = next_sx - new_sw;
            const double before_dx =
                std::abs(double(c.cur_sx - c.orig_sx)) * site_w_;
            const double after_dx =
                std::abs(double(new_sx - c.orig_sx)) * site_w_;
            return std::max(0.0, after_dx - before_dx) / dbu_per_micron;
        }
    }
    int landed_sx = c.cur_sx;
    double delta_dbu =
        simulateSubrowOrigDispDbu(c.target_sx, new_sw, sr_id, cid, landed_sx);
    if (!std::isfinite(delta_dbu)) {
        // Subrow overflow: estimate move to nearest neighboring row.
        double best_dbu = kInfCost;
        const int trow = sr.row_idx;
        for (int dr = 1; dr <= 4; ++dr) {
            for (int r : {trow - dr, trow + dr}) {
                if (r < 0 || r >= num_rows_) {
                    continue;
                }
                for (int nsr : row_to_subrows_[r]) {
                    int nsx = c.target_sx;
                    const double d = simulateSubrowOrigDispDbu(
                        c.target_sx, new_sw, nsr, cid, nsx);
                    if (std::isfinite(d) && d < best_dbu) {
                        best_dbu = d;
                    }
                }
            }
            if (std::isfinite(best_dbu)) {
                break;
            }
        }
        delta_dbu = std::isfinite(best_dbu)
                        ? best_dbu
                        : double(site_h_) * 4.0;
    }
    return std::max(0.0, delta_dbu) / dbu_per_micron;
}

bool IncrementalAbacus::removeCell(odb::dbInst* inst) {
    if (!active_ || !inst) {
        return true;
    }
    flushPendingRebinds();
    const auto it = inst_to_id_.find(inst);
    if (it == inst_to_id_.end()) {
        return true;
    }
    const int cid = it->second;
    if (!cells_[cid].alive) {
        return true;
    }
    if (!tx_stack_.empty() &&
        static_cast<size_t>(cid) < tx_stack_.back().orig_num_cells) {
        tx_stack_.back().removed_cells.emplace_back(cid, cells_[cid].name);
    }
    detachCellFromSubrow(cid);
    touchCell(cid);
    cells_[cid].alive = false;
    cells_[cid].inst = nullptr;
    touchInstMap(inst);
    inst_to_id_.erase(it);
    return true;
}

bool IncrementalAbacus::resizeCell(odb::dbInst* inst, int new_width_dbu) {
    if (!active_ || !inst) {
        return false;
    }
    flushPendingRebinds();
    if (new_width_dbu <= 0 || new_width_dbu % site_w_ != 0) {
        overflow_failed_ = true;
        return false;
    }
    const auto it = inst_to_id_.find(inst);
    if (it == inst_to_id_.end() || !cells_[it->second].alive) {
        return true; // Fixed/locked or untracked cell; nothing to legalize.
    }
    const int cid = it->second;
    const int new_sw = new_width_dbu / site_w_ + right_pad_sites_;
    const int old_sw = cells_[cid].sw;
    if (new_sw == old_sw) {
        return true; // Zero-displacement!
    }

    const int sr_id = cells_[cid].cur_subrow;
    if (sr_id < 0) {
        touchCell(cid);
        cells_[cid].sw = new_sw;
        const int best_sr = selectBestSubrow(cid, /*prefer_sparse=*/false);
        if (best_sr < 0) {
            overflow_failed_ = true;
            return false;
        }
        placeCellInSubrow(cid, best_sr, /*is_trial=*/false,
                          /*prefer_sparse=*/false);
        return true;
    }

    auto& sr = subrows_[sr_id];
    const auto pos_it = std::find(sr.cells.begin(), sr.cells.end(), cid);
    if (pos_it == sr.cells.end()) {
        overflow_failed_ = true;
        return false;
    }
    const int pos = static_cast<int>(pos_it - sr.cells.begin());
    const int prev_end =
        (pos > 0) ? (cells_[sr.cells[pos - 1]].cur_sx +
                     cells_[sr.cells[pos - 1]].sw)
                  : sr.sx_min;
    const int next_sx =
        (pos + 1 < static_cast<int>(sr.cells.size()))
            ? cells_[sr.cells[pos + 1]].cur_sx
            : sr.sx_max;

    // Fast path 1: Downsize OR upsize that fits directly into existing right
    // whitespace (or left+right local gap when whitespace-first mode is on)
    // without disturbing ANY neighbor (0 bystander displacement/dirty nets!).
    const bool fits_right =
        (new_sw < old_sw || cells_[cid].cur_sx + new_sw <= next_sx);
    const bool fits_local_gap =
        (!fits_right && prefer_zero_disp_insert_ &&
         prev_end + new_sw <= next_sx);
    if (fits_right || fits_local_gap) {
        touchSubrow(sr_id);
        touchCell(cid);
        sr.used_sites += (new_sw - old_sw);
        cells_[cid].sw = new_sw;
        if (fits_local_gap) {
            const int new_sx = next_sx - new_sw;
            if (cells_[cid].cur_sx != new_sx) {
                cells_[cid].cur_sx = new_sx;
                pending_cells_.push_back(cid);
            }
        }

        // Rebuild cluster descriptors around `pos` while keeping EVERY other
        // cell's exact cur_sx unchanged!
        int cl_idx = -1;
        for (int k = 0; k < static_cast<int>(sr.clusters.size()); ++k) {
            if (pos >= sr.clusters[k].begin_idx &&
                pos < sr.clusters[k].end_idx) {
                cl_idx = k;
                break;
            }
        }
        if (cl_idx >= 0) {
            const int start_k = fits_local_gap ? std::max(0, cl_idx - 1) : cl_idx;
            const int b = sr.clusters[start_k].begin_idx;
            int end_k = cl_idx + 1;
            int e = sr.clusters[cl_idx].end_idx;
            while (end_k < static_cast<int>(sr.clusters.size()) &&
                   cells_[sr.cells[e - 1]].cur_sx +
                           cells_[sr.cells[e - 1]].sw ==
                       sr.clusters[end_k].sx) {
                e = sr.clusters[end_k].end_idx;
                ++end_k;
            }
            sr.clusters.erase(sr.clusters.begin() + start_k,
                              sr.clusters.begin() + end_k);
            std::vector<Cluster> repl;
            for (int i = b; i < e; ++i) {
                const int oid = sr.cells[i];
                const auto& oc = cells_[oid];
                if (!repl.empty() &&
                    repl.back().sx + repl.back().sw == oc.cur_sx) {
                    auto& cl = repl.back();
                    cl.q += double(oc.target_sx - cl.sw);
                    cl.e += 1.0;
                    cl.sw += oc.sw;
                    cl.end_idx = i + 1;
                } else {
                    Cluster cl;
                    cl.sx = oc.cur_sx;
                    cl.sw = oc.sw;
                    cl.e = 1.0;
                    cl.q = double(oc.target_sx);
                    cl.begin_idx = i;
                    cl.end_idx = i + 1;
                    repl.push_back(cl);
                }
            }
            sr.clusters.insert(sr.clusters.begin() + start_k, repl.begin(),
                               repl.end());
        }
        return true;
    }

    // General upsize path: detach from current subrow, update width, and
    // re-insert into optimal subrow (evaluating current subrow first!).
    detachCellFromSubrow(cid);
    touchCell(cid);
    cells_[cid].sw = new_sw;
    if (prefer_zero_disp_insert_ && !cells_[cid].is_original) {
        int gap_sr = -1;
        int gap_sx = cells_[cid].target_sx;
        if (findNearestZeroDispGap(cells_[cid].target_sx,
                                   cells_[cid].target_row, new_sw,
                                   zero_disp_max_row_rad_,
                                   zero_disp_max_l1_rows_ * site_h_, gap_sr,
                                   gap_sx)) {
            cells_[cid].target_sx = gap_sx;
            cells_[cid].target_row = subrows_[gap_sr].row_idx;
            placeCellInSubrow(cid, gap_sr, /*is_trial=*/false,
                              /*prefer_sparse=*/false);
            return true;
        }
    }
    const int best_sr =
        selectBestSubrow(cid, /*prefer_sparse=*/false, /*preferred_sr=*/sr_id);
    if (best_sr < 0) {
        overflow_failed_ = true;
        return false;
    }
    placeCellInSubrow(cid, best_sr, /*is_trial=*/false,
                      /*prefer_sparse=*/false);
    return true;
}

bool IncrementalAbacus::moveCell(odb::dbInst* inst, int target_x_dbu,
                                 int target_y_dbu) {
    if (!active_ || !inst) {
        return false;
    }
    flushPendingRebinds();
    const auto it = inst_to_id_.find(inst);
    if (it == inst_to_id_.end() || !cells_[it->second].alive) {
        return false;
    }
    const int cid = it->second;
    const int sw = cells_[cid].sw;
    const int tsx = std::clamp(
        static_cast<int>(
            std::llround(double(target_x_dbu - base_x_) / double(site_w_))),
        0, std::max(0, max_sites_ - sw));
    const int trow = std::clamp(
        static_cast<int>(
            std::llround(double(target_y_dbu - base_y_) / double(site_h_))),
        0, num_rows_ - 1);

    detachCellFromSubrow(cid);
    touchCell(cid);
    cells_[cid].target_sx = tsx;
    cells_[cid].target_row = trow;
    const int best_sr = selectBestSubrow(cid, /*prefer_sparse=*/false);
    if (best_sr < 0) {
        overflow_failed_ = true;
        return false;
    }
    placeCellInSubrow(cid, best_sr, /*is_trial=*/false,
                      /*prefer_sparse=*/false);
    return true;
}

unsigned IncrementalAbacus::applyPendingToDb(
    std::vector<odb::dbInst*>* moved_insts) {
    if (!active_) {
        return 0u;
    }
    flushPendingRebinds();
    if (pending_cells_.empty()) {
        return 0u;
    }
    std::sort(pending_cells_.begin(), pending_cells_.end());
    pending_cells_.erase(
        std::unique(pending_cells_.begin(), pending_cells_.end()),
        pending_cells_.end());

    unsigned moved = 0;
    for (int cid : pending_cells_) {
        if (cid < 0 || cid >= static_cast<int>(cells_.size())) {
            continue;
        }
        const auto& c = cells_[cid];
        if (!c.alive || !c.inst || c.cur_subrow < 0) {
            continue;
        }
        const auto& sr = subrows_[c.cur_subrow];
        const int nx = base_x_ + c.cur_sx * site_w_;
        const int ny = sr.y_dbu;
        int ox = 0, oy = 0;
        c.inst->getLocation(ox, oy);
        const bool need_move =
            (ox != nx || oy != ny || c.inst->getOrient() != sr.orient ||
             c.inst->getPlacementStatus() != odb::dbPlacementStatus::PLACED);
        if (need_move) {
            c.inst->setOrient(sr.orient);
            c.inst->setLocation(nx, ny);
            c.inst->setPlacementStatus(odb::dbPlacementStatus::PLACED);
            ++moved;
            ++total_moved_cells_;
            const double disp =
                std::abs(double(nx - (base_x_ + c.target_sx * site_w_))) +
                std::abs(double(ny - (base_y_ + c.target_row * site_h_)));
            max_disp_dbu_ = std::max(max_disp_dbu_, disp);
            if (moved_insts) {
                moved_insts->push_back(c.inst);
            }
        }
    }
    pending_cells_.clear();
    return moved;
}

bool IncrementalAbacus::verifySubrow(int sr_id) const {
    const auto& sr = subrows_[sr_id];
    int cursor = sr.sx_min;
    int sum_w = 0;
    for (int cid : sr.cells) {
        if (cid < 0 || cid >= static_cast<int>(cells_.size()) ||
            !cells_[cid].alive || cells_[cid].cur_subrow != sr_id) {
            return false;
        }
        const auto& c = cells_[cid];
        if (c.cur_sx < cursor || c.cur_sx + c.sw > sr.sx_max) {
            return false;
        }
        cursor = c.cur_sx + c.sw;
        sum_w += c.sw;
    }
    if (sum_w != sr.used_sites) {
        return false;
    }
    int cl_idx_cursor = 0;
    int cl_x_cursor = sr.sx_min;
    for (const auto& cl : sr.clusters) {
        if (cl.begin_idx != cl_idx_cursor || cl.end_idx <= cl.begin_idx ||
            cl.end_idx > static_cast<int>(sr.cells.size()) ||
            cl.sx < cl_x_cursor || cl.sx + cl.sw > sr.sx_max) {
            return false;
        }
        int x = cl.sx;
        for (int i = cl.begin_idx; i < cl.end_idx; ++i) {
            if (cells_[sr.cells[i]].cur_sx != x) {
                return false;
            }
            x += cells_[sr.cells[i]].sw;
        }
        if (x != cl.sx + cl.sw) {
            return false;
        }
        cl_idx_cursor = cl.end_idx;
        cl_x_cursor = cl.sx + cl.sw;
    }
    return cl_idx_cursor == static_cast<int>(sr.cells.size());
}

bool IncrementalAbacus::verifyLegal() {
    if (!active_) {
        return false;
    }
    flushPendingRebinds();
    if (overflow_failed_) {
        spdlog::debug("inc-abacus: verifyLegal failed due to overflow/rebind flag");
        return false;
    }
    size_t placed_count = 0;
    for (int sr_id = 0; sr_id < static_cast<int>(subrows_.size()); ++sr_id) {
        if (!verifySubrow(sr_id)) {
            spdlog::debug("inc-abacus: verifyLegal failed on subrow {}", sr_id);
            return false;
        }
        placed_count += subrows_[sr_id].cells.size();
    }
    size_t alive_count = 0;
    for (const auto& c : cells_) {
        if (!c.alive) {
            continue;
        }
        if (c.cur_subrow < 0 || !c.inst) {
            spdlog::debug("inc-abacus: verifyLegal unplaced/null alive cell '{}'",
                          c.name);
            return false;
        }
        ++alive_count;
    }
    if (alive_count != placed_count) {
        spdlog::debug("inc-abacus: verifyLegal count mismatch alive={} placed={}",
                      alive_count, placed_count);
        return false;
    }
    return true;
}

double IncrementalAbacus::subrowUtilization(odb::dbInst* inst) {
    if (!active_ || !inst) {
        return 0.0;
    }
    flushPendingRebinds();
    const auto it = inst_to_id_.find(inst);
    if (it == inst_to_id_.end()) {
        return 0.0;
    }
    const auto& c = cells_[it->second];
    if (!c.alive || c.cur_subrow < 0 ||
        c.cur_subrow >= static_cast<int>(subrows_.size())) {
        return 0.0;
    }
    const auto& sr = subrows_[c.cur_subrow];
    const int cap = sr.sx_max - sr.sx_min;
    const int phys_used = std::max(
        0, sr.used_sites - static_cast<int>(sr.cells.size()) * right_pad_sites_);
    return cap > 0 ? double(phys_used) / double(cap) : 0.0;
}

double IncrementalAbacus::averageSubrowUtilization() const {
    if (!active_ || subrows_.empty()) {
        return 0.0;
    }
    long long used = 0;
    long long cap = 0;
    for (const auto& sr : subrows_) {
        const long long phys_used = std::max<long long>(
            0LL,
            static_cast<long long>(sr.used_sites) -
                static_cast<long long>(sr.cells.size()) * right_pad_sites_);
        used += phys_used;
        cap += std::max(0, sr.sx_max - sr.sx_min);
    }
    return cap > 0 ? double(used) / double(cap) : 0.0;
}

double IncrementalAbacus::quantileSubrowUtilization(double quantile) const {
    if (!active_ || subrows_.empty()) {
        return 0.0;
    }
    std::vector<double> utils;
    utils.reserve(subrows_.size());
    for (const auto& sr : subrows_) {
        const int cap = sr.sx_max - sr.sx_min;
        if (cap >= 8) {
            const int phys_used = std::max(
                0, sr.used_sites -
                       static_cast<int>(sr.cells.size()) * right_pad_sites_);
            utils.push_back(
                std::clamp(double(phys_used) / double(cap), 0.0, 1.0));
        }
    }
    if (utils.empty()) {
        return averageSubrowUtilization();
    }
    const double q = std::clamp(quantile, 0.0, 1.0);
    const size_t idx = std::min<size_t>(
        utils.size() - 1,
        static_cast<size_t>(std::floor(q * double(utils.size() - 1) + 0.5)));
    std::nth_element(utils.begin(), utils.begin() + static_cast<ptrdiff_t>(idx),
                     utils.end());
    return utils[idx];
}

double IncrementalAbacus::localDensityAt(int x_dbu, int y_dbu, int half_w_dbu,
                                         int half_h_rows) const {
    if (!active_ || site_w_ <= 0 || site_h_ <= 0 || num_rows_ <= 0) {
        return 0.0;
    }
    const int cx = static_cast<int>(
        std::llround(double(x_dbu - base_x_) / double(site_w_)));
    const int cy = std::clamp(
        static_cast<int>(
            std::llround(double(y_dbu - base_y_) / double(site_h_))),
        0, num_rows_ - 1);
    const int hw = std::max(1, half_w_dbu / site_w_);
    const int wx0 = cx - hw;
    const int wx1 = cx + hw;
    const int r_lo = std::max(0, cy - std::max(0, half_h_rows));
    const int r_hi = std::min(num_rows_ - 1, cy + std::max(0, half_h_rows));

    long long occ = 0;
    long long avail = 0;
    for (int r = r_lo; r <= r_hi; ++r) {
        for (int sr_id : row_to_subrows_[r]) {
            const auto& sr = subrows_[sr_id];
            const int ov0 = std::max(wx0, sr.sx_min);
            const int ov1 = std::min(wx1, sr.sx_max);
            if (ov1 <= ov0) {
                continue;
            }
            avail += (ov1 - ov0);
            const auto it = std::lower_bound(
                sr.clusters.begin(), sr.clusters.end(), ov0,
                [](const Cluster& cl, int x) { return cl.sx + cl.sw <= x; });
            for (auto jt = it; jt != sr.clusters.end() && jt->sx < ov1; ++jt) {
                if (right_pad_sites_ == 0) {
                    const int c0 = std::max(ov0, jt->sx);
                    const int c1 = std::min(ov1, jt->sx + jt->sw);
                    if (c1 > c0) {
                        occ += (c1 - c0);
                    }
                } else {
                    for (int idx = jt->begin_idx; idx < jt->end_idx; ++idx) {
                        const auto& cell = cells_[sr.cells[idx]];
                        const int c0 = std::max(ov0, cell.cur_sx);
                        const int c1 = std::min(
                            ov1, cell.cur_sx + cell.sw - right_pad_sites_);
                        if (c1 > c0) {
                            occ += (c1 - c0);
                        }
                    }
                }
            }
        }
    }
    if (avail <= 0) {
        return 1.0;
    }
    return std::clamp(double(occ) / double(avail), 0.0, 1.0);
}

bool IncrementalAbacus::findLowDensityTarget(int target_x_dbu, int target_y_dbu,
                                             int cell_w_dbu,
                                             int search_radius_dbu,
                                             double max_util, int& out_x_dbu,
                                             int& out_y_dbu) const {
    out_x_dbu = target_x_dbu;
    out_y_dbu = target_y_dbu;
    if (!active_ || site_w_ <= 0 || site_h_ <= 0 || num_rows_ <= 0) {
        return true;
    }
    const int sw =
        std::max(1, (cell_w_dbu + site_w_ - 1) / site_w_) + right_pad_sites_;
    const int tsx = static_cast<int>(
        std::llround(double(target_x_dbu - base_x_) / double(site_w_)));
    const int trow = std::clamp(
        static_cast<int>(
            std::llround(double(target_y_dbu - base_y_) / double(site_h_))),
        0, num_rows_ - 1);
    const int rad_s = std::max(sw, search_radius_dbu / site_w_);
    const int rad_r = std::clamp(search_radius_dbu / site_h_, 1, 8);
    const int wx0 = tsx - rad_s;
    const int wx1 = tsx + rad_s;
    const int dens_hw = std::max(3 * site_h_, 4 * cell_w_dbu);

    const int r_lo = std::max(0, trow - rad_r);
    const int r_hi = std::min(num_rows_ - 1, trow + rad_r);

    double best_score = 1e30;
    bool found = false;

    auto considerGap = [&](int gx0, int gx1, int row_y_dbu, double sr_util) {
        if (gx1 - gx0 < sw) {
            return;
        }
        const int sx = std::clamp(tsx, gx0, gx1 - sw);
        const int cand_x = base_x_ + sx * site_w_;
        const double dist = std::abs(double(cand_x - target_x_dbu)) +
                            std::abs(double(row_y_dbu - target_y_dbu));
        const double loc_u = localDensityAt(cand_x, row_y_dbu, dens_hw, 2);
        const double eff_u = 0.65 * loc_u + 0.35 * sr_util;
        const double dens_pen =
            eff_u > max_util
                ? (eff_u - max_util) * 6.0 * double(search_radius_dbu)
                : eff_u * 0.25 * double(site_h_);
        const double score = dist + dens_pen;
        if (score < best_score) {
            best_score = score;
            out_x_dbu = cand_x;
            out_y_dbu = row_y_dbu;
            found = true;
        }
    };

    for (int r = r_lo; r <= r_hi; ++r) {
        for (int sr_id : row_to_subrows_[r]) {
            const auto& sr = subrows_[sr_id];
            const int sr_cap = sr.sx_max - sr.sx_min;
            if (sr_cap - sr.used_sites < sw) {
                continue;
            }
            const int b0 = std::max(sr.sx_min, wx0);
            const int b1 = std::min(sr.sx_max, wx1);
            if (b1 - b0 < sw) {
                continue;
            }
            const int phys_used = std::max(
                0, sr.used_sites -
                       static_cast<int>(sr.cells.size()) * right_pad_sites_);
            const double sr_u =
                sr_cap > 0 ? double(phys_used) / double(sr_cap) : 1.0;
            int prev_end = b0;
            const auto it = std::lower_bound(
                sr.clusters.begin(), sr.clusters.end(), b0,
                [](const Cluster& cl, int x) { return cl.sx + cl.sw <= x; });
            for (auto jt = it; jt != sr.clusters.end() && jt->sx < b1; ++jt) {
                if (jt->sx > prev_end) {
                    considerGap(prev_end, jt->sx, sr.y_dbu, sr_u);
                }
                prev_end = std::max(prev_end, jt->sx + jt->sw);
            }
            if (b1 > prev_end) {
                considerGap(prev_end, b1, sr.y_dbu, sr_u);
            }
        }
    }

    if (!found) {
        // Fallback: pick any feasible subrow in window with lowest local density
        for (int r = r_lo; r <= r_hi; ++r) {
            for (int sr_id : row_to_subrows_[r]) {
                const auto& sr = subrows_[sr_id];
                const int sr_cap = sr.sx_max - sr.sx_min;
                if (sr_cap - sr.used_sites < sw) {
                    continue;
                }
                const int sx = std::clamp(tsx, sr.sx_min, sr.sx_max - sw);
                const int cand_x = base_x_ + sx * site_w_;
                const double dist = std::abs(double(cand_x - target_x_dbu)) +
                                    std::abs(double(sr.y_dbu - target_y_dbu));
                if (dist > double(search_radius_dbu) * 1.5) {
                    continue;
                }
                const double loc_u =
                    localDensityAt(cand_x, sr.y_dbu, dens_hw, 2);
                const double score =
                    dist + (loc_u > max_util
                                ? (loc_u - max_util) * 8.0 *
                                      double(search_radius_dbu)
                                : 0.0);
                if (score < best_score) {
                    best_score = score;
                    out_x_dbu = cand_x;
                    out_y_dbu = sr.y_dbu;
                    found = true;
                }
            }
        }
    }
    return found;
}

IncrementalAbacus::PlacementFeasibility
IncrementalAbacus::queryBufferSite(int x_dbu, int y_dbu, int cell_w_dbu,
                                   int search_radius_dbu,
                                   double max_local_density) const {
    PlacementFeasibility res;
    res.wire_pass_ok = true;
    res.snapped_x = x_dbu;
    res.snapped_y = y_dbu;
    if (!active_ || site_w_ <= 0 || site_h_ <= 0 || num_rows_ <= 0) {
        res.place_buf_ok = true;
        return res;
    }
    const int eff_w = std::max(site_w_, cell_w_dbu);
    const int dens_hw = std::max(3 * site_h_, 4 * eff_w);
    const double raw_d = localDensityAt(x_dbu, y_dbu, dens_hw, 2);
    res.local_density = raw_d;

    int sx = x_dbu;
    int sy = y_dbu;
    const int eff_rad = std::max(2 * site_h_, search_radius_dbu);
    if (!findLowDensityTarget(x_dbu, y_dbu, eff_w, eff_rad, max_local_density,
                              sx, sy)) {
        res.place_buf_ok = false;
        return res;
    }
    const double snapped_d = localDensityAt(sx, sy, dens_hw, 2);
    res.snapped_x = sx;
    res.snapped_y = sy;
    res.local_density = snapped_d;
    res.place_buf_ok = (snapped_d <= max_local_density);
    return res;
}

} // namespace ecc
