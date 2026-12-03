// SPDX-FileCopyrightText: 2026 ICT, CAS
// SPDX-License-Identifier: Apache-2.0

#pragma once

#include <cstddef>
#include <cstdint>
#include <optional>
#include <string>
#include <string_view>
#include <unordered_map>
#include <vector>

namespace odb {
class dbBlock;
class dbInst;
class dbITerm;
class dbMaster;
class dbNet;
class dbObject;
} // namespace odb

namespace dpl {
class Opendp;
}
namespace ecc {

// Owns one OpenDB journal. Nested transactions must finish in LIFO order;
// committing a child merges its edits into the suspended parent. Timing and
// placement refresh remain explicit algorithm policy, including after rollback.
class EcoTransaction {
  public:
    explicit EcoTransaction(odb::dbBlock* block);
    ~EcoTransaction();
    EcoTransaction(const EcoTransaction&) = delete;
    EcoTransaction& operator=(const EcoTransaction&) = delete;
    EcoTransaction(EcoTransaction&&) = delete;
    EcoTransaction& operator=(EcoTransaction&&) = delete;

    bool active() const { return active_; }
    // Snapshot a net's dbITerm linked-list order before structural/pin edits;
    // restored identically on rollback() so OpenDB undo_disconnectObject()
    // never reverses pin order and perturbs FastRoute/FLUTE tie-breaking.
    // Call ONLY while incremental GR/parasitic DB callbacks are paused (e.g.
    // inside LocalConeEvaluator::TrialScope) so re-linking never fires live
    // route invalidations.
    void preserveNetPinOrder(odb::dbNet* net);
    void suspend();
    void commit();
    void rollback();

  private:
    odb::dbBlock* block_;
    bool active_ = true;
    bool suspended_ = false;
    std::unordered_map<uint32_t, std::vector<odb::dbITerm*>>
        preserved_net_orders_;
};

struct BufferLocation {
    int x = 0;
    int y = 0;
};

struct BufferInsertionOptions {
    std::optional<BufferLocation> location;
    std::string buffer_name_prefix = "buf";
    std::string net_name_prefix = "net";
    bool loads_on_different_nets = false;
};

enum class BufferInsertionStatus {
    kSuccess,
    kInvalidNet,
    kInvalidBufferMaster,
    kMissingDriver,
    kInvalidLoad,
    kLoadsOnDifferentNets,
    kInsertionFailed,
};

struct BufferInsertionResult {
    BufferInsertionStatus status = BufferInsertionStatus::kInsertionFailed;
    std::string message;
    odb::dbInst* buffer = nullptr;
    odb::dbITerm* input_pin = nullptr;
    odb::dbITerm* output_pin = nullptr;
    odb::dbNet* input_net = nullptr;
    odb::dbNet* output_net = nullptr;
    std::vector<odb::dbNet*> affected_nets;

    bool ok() const { return status == BufferInsertionStatus::kSuccess; }
    explicit operator bool() const { return ok(); }
};

struct CellReplacement {
    odb::dbInst* instance = nullptr;
    odb::dbMaster* master = nullptr;
};

// Physical/pin compatibility only; algorithms establish logical equivalence.
bool compatibleCellMasters(odb::dbMaster* from, odb::dbMaster* to);
// Reject protected instances and incompatible masters. Timing refresh belongs
// to the caller; an unchanged master is a successful no-op.
bool replaceCell(const CellReplacement& replacement);

// Return base_name if unused in block, or base_name_<k> guaranteed not to
// collide with any existing dbInst / dbNet (safe across repeated sizer passes).
std::string makeUniqueInstName(odb::dbBlock* block, std::string_view base_name);
std::string makeUniqueNetName(odb::dbBlock* block, std::string_view base_name);

struct BufferInsertion {
    odb::dbNet* net = nullptr;
    std::vector<odb::dbObject*> loads;
    odb::dbMaster* master = nullptr;
    BufferInsertionOptions options;
};

// A forest on one existing net. Nodes are in postorder; children must precede
// parents and have one parent at most. Direct loads remain on the original net
// until this plan is applied. Unmentioned loads stay directly on that net.
// Plans are valid only for the unchanged design snapshot that produced them.
struct BufferTreeNode {
    odb::dbMaster* master = nullptr;
    BufferLocation location;
    std::vector<odb::dbObject*> loads;
    std::vector<std::size_t> children;
};
struct BufferTreePlan {
    odb::dbNet* net = nullptr;
    std::vector<BufferTreeNode> nodes;
    std::optional<CellReplacement> driver_replacement;
};
struct BufferTreeEdits {
    std::vector<BufferInsertionResult> insertions;
    std::vector<std::size_t> roots;
    bool driver_replaced = false;
};
// Validate the complete topology (and optional root driver replacement) before
// any edit, then apply in postorder inside the caller's ECO. Also permits
// nodes.empty() when driver_replacement is present. No ranking, timing checks
// or commit. The caller owns an ECO and must roll back if insertion fails;
// returned pins are invalid after that rollback.
BufferTreeEdits applyBufferTree(const BufferTreePlan& plan,
                                const BufferInsertionOptions& naming = {});

// Apply every supplied insertion; the caller owns rollback on any failure.
unsigned insertBuffers(const std::vector<BufferInsertion>& insertions);

// Validates and applies buffer edits to OpenDB. Candidate selection and
// acceptance belong to algorithms; this layer has no Resizer dependency.
class OpenDbBufferInserter {
  public:
    static BufferInsertionResult
    insertBufferAfterDriver(odb::dbNet* net, odb::dbMaster* buffer_master,
                            const BufferInsertionOptions& options = {});

    static BufferInsertionResult
    insertBufferBeforeLoad(odb::dbObject* load, odb::dbMaster* buffer_master,
                           const BufferInsertionOptions& options = {});

    static BufferInsertionResult
    insertBufferBeforeLoads(odb::dbNet* net, const std::vector<odb::dbObject*>& loads,
                            odb::dbMaster* buffer_master,
                            const BufferInsertionOptions& options = {});
};

} // namespace ecc
