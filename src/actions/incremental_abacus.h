// SPDX-License-Identifier: Apache-2.0
// Incremental cluster-based Abacus legalizer for ECO sizing & buffering.
// Adapted from incremental Abacus cluster collapse/delete/insert (Xueyan Zhao,
// DREAMPlace contest/layer_assignment/abacus.{h,cpp}), extended to OpenDB
// multi-subrow obstacle grids, exact integer site-grid alignment, and
// O(touched-subrows) nested transaction rollback synchronized with EcoTransaction.
#pragma once

#include <cstddef>
#include <string>
#include <unordered_map>
#include <utility>
#include <vector>

#include "odb/db.h"
#include "odb/dbTypes.h"

namespace ecc {

class IncrementalAbacus {
  public:
    IncrementalAbacus() = default;

    // Initialize subrow grid and cell clusters from current OpenDB block.
    // Returns false if the block has unsupported geometry (regions, blockages,
    // multi-row movable cells, or non-uniform rows) so callers fall back cleanly
    // to full legalizeRepairPlacement().
    bool init(odb::dbBlock* block,
              const std::vector<odb::dbInst*>& protected_instances = {},
              unsigned right_pad_sites = 0);

    bool active() const { return active_; }
    size_t originalCellCount() const { return original_cell_count_; }
    void setPreferZeroDispInsert(bool enable, int max_row_radius = 4,
                                 int max_l1_rows = 6) {
        prefer_zero_disp_insert_ = enable;
        zero_disp_max_row_rad_ = std::max(1, max_row_radius);
        zero_disp_max_l1_rows_ = std::max(1, max_l1_rows);
    }
    bool preferZeroDispInsert() const { return prefer_zero_disp_insert_; }
    unsigned rightPadSites() const {
        return static_cast<unsigned>(right_pad_sites_);
    }
    int siteWidth() const { return site_w_; }
    int siteHeight() const { return site_h_; }
    int numRows() const { return num_rows_; }
    int numSubrows() const { return static_cast<int>(subrows_.size()); }

    // Nested transaction stack mirroring EcoTransaction::begin/commit/rollback.
    void beginTx();
    void commitTx();
    void rollbackTx();

    // Incremental ECO placement operations (all operate in O(touched cluster)):
    //   - insertCell: place a newly created movable instance near (target_x, target_y)
    //   - resizeCell: update width after swapMaster (0-disp fast path if space fits)
    //   - removeCell: remove a deleted movable instance without disturbing neighbors
    //   - moveCell  : relocate an existing movable instance near (target_x, target_y)
    // Returns false only if no subrow on the chip has enough free sites.
    bool insertCell(odb::dbInst* inst, int target_x_dbu, int target_y_dbu);
    bool resizeCell(odb::dbInst* inst, int new_width_dbu);
    bool removeCell(odb::dbInst* inst);
    bool moveCell(odb::dbInst* inst, int target_x_dbu, int target_y_dbu);

    // Flush ONLY cells whose (x, y, orient, status) changed since the last flush
    // into OpenDB (must be called inside the active EcoTransaction).
    // Returns number of OpenDB instances whose geometry actually moved.
    unsigned applyPendingToDb(std::vector<odb::dbInst*>* moved_insts = nullptr);

    // Clear pending dirty list without writing (called automatically on rollback).
    void clearPending() { pending_cells_.clear(); }

    // Fast O(N) legality invariant audit (exact site bounds, zero overlaps,
    // all alive cells placed, zero overflow failures).
    bool verifyLegal();

    // Diagnostics & density-awareness queries for AreaRecovery / Clone / Move.
    double subrowUtilization(odb::dbInst* inst);
    double averageSubrowUtilization() const;
    // Upper-quantile (e.g. P95) subrow utilization across non-trivial subrows,
    // exposing localized placement hotspots even when chip-average util is ~70%.
    double quantileSubrowUtilization(double quantile = 0.95) const;
    // Exact site-level local utilization in [0, 1] around (x_dbu, y_dbu) within
    // +/- half_w_dbu and +/- half_h_rows (returns 1.0 if blocked by macros).
    double localDensityAt(int x_dbu, int y_dbu, int half_w_dbu,
                          int half_h_rows = 2) const;
    // Snap (target_x_dbu, target_y_dbu) to the nearest low-density whitespace
    // pocket within search_radius_dbu that can accommodate cell_w_dbu.
    bool findLowDensityTarget(int target_x_dbu, int target_y_dbu,
                              int cell_w_dbu, int search_radius_dbu,
                              double max_util, int& out_x_dbu,
                              int& out_y_dbu) const;

    // Dual-state spatial feasibility check for repeater/clone insertion:
    //   - wire_pass_ok : always true (wire-only DP states may cross dense bins)
    //   - place_buf_ok : true iff a legal low-density pocket (<= max_local_density)
    //                    exists within search_radius_dbu around (x_dbu, y_dbu)
    struct PlacementFeasibility {
        bool wire_pass_ok = true;
        bool place_buf_ok = true;
        int snapped_x = 0;
        int snapped_y = 0;
        double local_density = 0.0;
    };
    PlacementFeasibility queryBufferSite(int x_dbu, int y_dbu, int cell_w_dbu,
                                         int search_radius_dbu,
                                         double max_local_density = 0.92) const;

    // Exact O(touched-cluster) read-only legalization displacement estimators
    // measuring L1 displacement delta over ORIGINAL baseline cells only (new
    // repeaters carry zero baseline displacement penalty).
    struct InsertDispEstimate {
        bool feasible = false;
        double orig_disp_delta_um = 0.0;
        int snapped_x_dbu = 0;
        int snapped_y_dbu = 0;
    };
    InsertDispEstimate estimateInsertDisplacement(
        int target_x_dbu, int target_y_dbu, int cell_w_dbu,
        double dbu_per_micron) const;
    double estimateResizeDisplacementUm(odb::dbInst* inst, int new_width_dbu,
                                        double dbu_per_micron) const;

    unsigned totalMovedCells() const { return total_moved_cells_; }
    double maxDisplacementDbu() const { return max_disp_dbu_; }

  private:
    struct CellRec {
        odb::dbInst* inst = nullptr;
        std::string name;       // stable OpenDB name captured while live
        int target_sx = 0;      // preferred site x (relative to base_x_)
        int target_row = 0;     // preferred row index (relative to base_y_)
        int orig_sx = 0;        // baseline site x at init()
        int orig_row = 0;       // baseline row index at init()
        int sw = 0;             // width in site units
        int cur_subrow = -1;    // subrow index, or -1 if unplaced/removed
        int cur_sx = 0;         // legal site x (relative to base_x_)
        bool alive = false;
        bool is_original = false;
    };

    struct Cluster {
        int sx = 0;             // integer site x
        int sw = 0;             // total width in sites
        double e = 0.0;         // total cell count/weight
        double q = 0.0;         // quadratic linear term
        int begin_idx = 0;      // [begin_idx, end_idx) in Subrow::cells
        int end_idx = 0;
    };

    struct Subrow {
        int id = 0;
        int row_idx = 0;
        int y_dbu = 0;
        odb::dbOrientType orient = odb::dbOrientType::R0;
        int sx_min = 0;
        int sx_max = 0;
        int used_sites = 0;
        std::vector<int> cells;       // cell_ids ordered left-to-right (non-overlapping)
        std::vector<Cluster> clusters;
    };

    struct TxFrame {
        std::unordered_map<int, Subrow> saved_subrows;
        std::unordered_map<int, CellRec> saved_cells;
        std::vector<std::pair<odb::dbInst*, int>> saved_inst_map;
        std::vector<std::pair<int, std::string>> removed_cells;
        std::vector<int> saved_pending_cells;
        size_t orig_num_cells = 0;
        bool saved_overflow_failed = false;
    };

    void flushPendingRebinds();
    void touchSubrow(int sr_id);
    void touchCell(int cid);
    void touchInstMap(odb::dbInst* inst);

    // Evaluate inserting cell `cid` into subrow `sr_id` (trial or commit).
    // When `is_trial == true`, `sr_id` and `cells_` are NOT mutated.
    // Returns incremental quadratic displacement cost (or +inf if infeasible).
    double placeCellInSubrow(int cid, int sr_id, bool is_trial,
                             bool prefer_sparse);

    // Remove cell `cid` from its current subrow without shifting other cells.
    void detachCellFromSubrow(int cid);

    // Rebuild exact legal clusters for a subrow from scratch (used only on
    // subrow init or when collapsing an in-place width growth).
    void collapseSubrowCells(int sr_id, bool record_pending);

    // Find best feasible subrow near (target_sx, target_row). Returns -1 if none.
    int selectBestSubrow(int cid, bool prefer_sparse, int preferred_sr = -1);

    // Find nearest empty whitespace gap >= sw within local row/L1 radius so a
    // new buffer can land with strictly zero displacement of existing cells.
    bool findNearestZeroDispGap(int target_sx, int target_row, int sw,
                                int max_row_radius, int max_l1_dbu,
                                int& out_sr, int& out_sx) const;

    // Pure read-only simulation of inserting a cell of width `sw` at `tsx` into
    // `sr_id` (optionally detaching `ignore_cid` first for resize dry-run).
    // Returns exact L1 original-cell displacement delta in DBU (or +inf).
    double simulateSubrowOrigDispDbu(int tsx, int sw, int sr_id, int ignore_cid,
                                     int& out_landed_sx) const;

    // Verify a single subrow has zero overlaps and exact bounds.
    bool verifySubrow(int sr_id) const;

    bool active_ = false;
    bool prefer_zero_disp_insert_ = false;
    int zero_disp_max_row_rad_ = 4;
    int zero_disp_max_l1_rows_ = 6;
    size_t original_cell_count_ = 0;
    odb::dbBlock* block_ = nullptr;
    odb::dbSite* site_ = nullptr;
    int site_w_ = 0;
    int site_h_ = 0;
    int base_x_ = 0;
    int base_y_ = 0;
    int num_rows_ = 0;
    int max_sites_ = 0;
    int right_pad_sites_ = 0;

    std::vector<Subrow> subrows_;
    std::vector<std::vector<int>> row_to_subrows_;
    std::vector<CellRec> cells_;
    std::unordered_map<odb::dbInst*, int> inst_to_id_;
    std::vector<TxFrame> tx_stack_;
    std::vector<int> pending_cells_;
    std::vector<std::pair<int, std::string>> pending_rebind_;
    bool overflow_failed_ = false;

    unsigned total_moved_cells_ = 0;
    double max_disp_dbu_ = 0.0;
};

} // namespace ecc
