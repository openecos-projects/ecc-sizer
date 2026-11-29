#include "replay_capture.h"
#include "odb/db.h"
#include "odb/dbBlockCallBackObj.h"
#include <algorithm>
#include <atomic>
#include <charconv>
#include <chrono>
#include <unordered_map>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <mutex>
#include <map>
#include <optional>

namespace ecc::replay {
namespace {
std::atomic<bool> disabled{false};

void quote(std::ostream& stream, const std::string& text) {
    stream << '"';
    for(unsigned char c : text) {
        if(c == '"' || c == '\\')
            stream << '\\' << c;
        else if(c < 32)
            stream << "\\u00" << std::hex << std::setw(2) << std::setfill('0')
                   << unsigned(c) << std::dec;
        else
            stream << c;
    }
    stream << '"';
}
// Pin coordinates follow the master, orientation and bounding box. Only
// edits that can change connectivity need a baseline for the terminal nets.
using TerminalNets = std::vector<std::string>;

const char* netName(odb::dbITerm* term) {
    auto* net = term->getNet();
    return net ? net->getConstName() : "";
}

TerminalNets terminalNets(odb::dbInst* inst) {
    TerminalNets nets;
    for(auto* term : inst->getITerms()) {
        nets.emplace_back(netName(term));
    }
    return nets;
}

struct InstanceState {
    explicit InstanceState(odb::dbInst* inst)
        : master_name(inst->getMaster()->getName()), orient(inst->getOrient()),
          status(inst->getPlacementStatus()), bbox(inst->getBBox()->getBox()) {}

    bool matches(odb::dbInst* inst) const {
        if(master_name != inst->getMaster()->getConstName() ||
           orient != inst->getOrient() || status != inst->getPlacementStatus() ||
           bbox != inst->getBBox()->getBox())
            return false;
        if(!original_nets)
            return true;
        auto terms = inst->getITerms();
        return std::equal(original_nets->begin(), original_nets->end(),
                          terms.begin(), terms.end(),
                          [](const std::string& name, odb::dbITerm* term) {
                              return name == netName(term);
                          });
    }

    std::string master_name;
    odb::dbOrientType orient;
    odb::dbPlacementStatus status;
    odb::Rect bbox;
    std::unique_ptr<TerminalNets> original_nets;
};

void writeInstance(std::ostream& stream, odb::dbInst* inst, const std::string& name) {
    const auto bbox = inst->getBBox()->getBox();
    stream << "{\"kind\":";
    quote(stream, inst->getMaster()->isBlock() ? "macro" : "instance");
    stream << ",\"name\":";
    quote(stream, name);
    stream << ",\"master\":";
    quote(stream, inst->getMaster()->getName());
    stream << ",\"orient\":";
    quote(stream, inst->getOrient().getString());
    stream << ",\"placed\":" << (inst->isPlaced() ? "true" : "false");
    stream << ",\"fixed\":" << (inst->isFixed() ? "true" : "false");
    stream << ",\"bbox\":[" << bbox.xMin() << ',' << bbox.yMin() << ','
           << bbox.xMax() << ',' << bbox.yMax() << ']';
    // ECC's patch scope replaces the object. It derives a translate delta
    // only when the incoming absolute pin positions match the movement.
    stream << ",\"pins\":{";
    bool first = true;
    for(auto* term : inst->getITerms()) {
        int x = 0, y = 0;
        if(!term->getAvgXY(&x, &y))
            continue;
        if(!first)
            stream << ',';
        first = false;
        quote(stream, term->getMTerm()->getName());
        stream << ":{\"net\":";
        quote(stream, netName(term));
        stream << ",\"position\":[" << x << ',' << y << "]}";
    }
    stream << "}}";
}
}  // namespace

bool enabled() noexcept {
    const auto* directory = std::getenv("ECC_REPLAY_CAPTURE_DIR");
    return directory && *directory && !disabled.load(std::memory_order_relaxed);
}

namespace {
long long replayOffset() noexcept {
    const char* text = std::getenv("ECC_REPLAY_OFFSET_NS");
    if(!text || !*text)
        return 0LL;
    try {
        std::size_t end = 0;
        const auto offset = std::stoll(text, &end);
        if(text[end] == '\0')
            return offset;
    } catch(const std::exception&) {
        // Malformed and out-of-range offsets both use the default clock.
    }
    try {
        std::cerr << "Warning: invalid ECC_REPLAY_OFFSET_NS, using 0\n";
    } catch(...) {
        // A failed warning must not prevent writer initialization.
    }
    return 0LL;
}

struct WriterState {
    std::mutex mutex;
    std::chrono::steady_clock::time_point started =
        std::chrono::steady_clock::now();
    long long offset = replayOffset();
    unsigned long sequence = 0;
};
WriterState& writerState() {
    static WriterState value;
    return value;
}
template < typename Content >
void write(const char* phase, const char* domain, const char* scope,
           Content&& content) noexcept {
    const char* dir_env = nullptr;
    std::filesystem::path temp;
    std::unique_lock< std::mutex > lock;
    const auto reportFailure = [&](const char* message) noexcept {
        try {
            if(disabled.exchange(true))
                return;
            if(!temp.empty()) {
                std::error_code ec;
                std::filesystem::remove(temp, ec);
            }
            std::cerr << "Replay capture failed: " << message << '\n';
            if(lock.owns_lock() && dir_env && *dir_env)
                std::ofstream(std::filesystem::path(dir_env) / "error.json")
                    << "{\"error\":\"sizer capture failed\"}";
        } catch(...) {
        }
    };
    try {
        dir_env = std::getenv("ECC_REPLAY_CAPTURE_DIR");
        if(!dir_env || !*dir_env)
            return;
        auto& state = writerState();
        lock = std::unique_lock< std::mutex >(state.mutex);
        if(disabled.load())
            return;
        const auto started = state.started;
        const auto offset = state.offset;
        auto& sequence = state.sequence;
        const auto elapsed =
            offset + std::chrono::duration_cast< std::chrono::nanoseconds >(
                         std::chrono::steady_clock::now() - started)
                         .count();
        const auto directory = std::filesystem::path(dir_env);
        const auto target =
            directory / ("sizer-" + std::to_string(offset) + "-" +
                         std::to_string(sequence) + ".json");
        temp = target.string() + ".tmp";
        std::ofstream stream(temp);
        stream.exceptions(std::ios::badbit | std::ios::failbit);
        stream << "{\"sequence\":" << sequence
               << ",\"elapsed_ns\":" << elapsed;
        stream << ",\"phase\":";
        quote(stream, phase);
        stream << ",\"scope\":";
        quote(stream, scope);
        stream << ",\"subflow\":\"run sizer\",\"state_domain\":";
        quote(stream, domain);
        content(stream);
        stream << '}';
        stream.close();
        std::filesystem::rename(temp, target);
        ++sequence;
    }
    catch(const std::exception& error) {
        reportFailure(error.what());
    }
    catch(...) {
        reportFailure("unknown error");
    }
}

constexpr unsigned kMaxDecisionBatches = 16;
constexpr unsigned kMaxBatchesPerAlgorithm = 4;

unsigned decisionLimit() {
    const char* text = std::getenv("ECC_REPLAY_MAX_DECISION_BATCHES");
    if(!text)
        return kMaxDecisionBatches;
    const auto end = text + std::char_traits<char>::length(text);
    unsigned value = 0;
    const auto result = std::from_chars(text, end, value);
    return result.ec == std::errc{} && result.ptr == end
               ? std::min(value, kMaxDecisionBatches) : kMaxDecisionBatches;
}

struct DecisionBudget {
    std::mutex mutex;
    unsigned remaining = decisionLimit();
    std::map<std::string, unsigned, std::less<>> batches;
    std::uint64_t total = 0, accepted = 0, suppressed = 0;

    bool available(const char* algorithm) const {
        if(!remaining)
            return false;
        auto it = batches.find(algorithm);
        return it == batches.end() || it->second < kMaxBatchesPerAlgorithm;
    }
};

DecisionBudget& decisionBudget() {
    static DecisionBudget budget;
    return budget;
}
}  // namespace

void initialize() noexcept {
    if(!enabled())
        return;
    try {
        (void)writerState();
    }
    catch(const std::exception& error) {
        std::cerr << "Replay clock unavailable: " << error.what() << '\n';
    }
}

Decisions::Decisions(const char* algorithm, unsigned worker) noexcept
    : active_(enabled()), algorithm_(algorithm), worker_(worker) {
}
Decisions::~Decisions() {
    flush();
    if(total_) {
        auto& budget = decisionBudget();
        std::lock_guard lock(budget.mutex);
        budget.total += total_;
        budget.accepted += accepted_;
        budget.suppressed += suppressed_;
    }
}

void flushDecisionSummary() noexcept {
    if(!enabled())
        return;
    auto& budget = decisionBudget();
    std::lock_guard lock(budget.mutex);
    if(!budget.suppressed)
        return;
    write("cell_candidate_summary", "candidate", "patch", [&](std::ostream& stream) {
        stream << ",\"objects\":{},\"metrics\":{\"total_trials\":" << budget.total
               << ",\"accepted_trials\":" << budget.accepted
               << ",\"reverted_trials\":" << budget.total - budget.accepted
               << ",\"suppressed_trials\":" << budget.suppressed << '}';
    });
    budget.suppressed = 0;
}

bool Decisions::wantsDetails() noexcept {
    if(!active_ || capped_ || disabled.load(std::memory_order_relaxed))
        return false;
    if(rows_.empty()) {
        auto& budget = decisionBudget();
        std::lock_guard lock(budget.mutex);
        capped_ = !budget.available(algorithm_);
    }
    return !capped_;
}
void Decisions::record(const std::string& name, const std::string& before,
                       const std::string& proposed, bool accepted) noexcept {
    if(!active_ || disabled.load(std::memory_order_relaxed) || before == proposed)
        return;
    ++total_;
    accepted_ += accepted;
    try {
        if(!capped_ && rows_.empty()) {
            auto& budget = decisionBudget();
            std::lock_guard lock(budget.mutex);
            capped_ = !budget.available(algorithm_);
            if(!capped_) {
                ++budget.batches[algorithm_];
                --budget.remaining;
            }
        }
        if(capped_) {
            ++suppressed_;
            return;
        }
        rows_.push_back({name, before, proposed, accepted});
        if(rows_.size() >= 128)
            flush();
    }
    catch(const std::exception& error) {
        std::cerr << "Replay decision unavailable: " << error.what() << '\n';
    }
}
void Decisions::flush() noexcept {
    if(rows_.empty())
        return;
    write("cell_candidate_batch", "candidate", "patch",
          [this](std::ostream& stream) {
              const auto accepted =
                  std::count_if(rows_.begin(), rows_.end(),
                                [](const Row& row) { return row.accepted; });
              stream << ",\"objects\":{},\"metrics\":{\"algorithm\":";
              quote(stream, algorithm_);
              stream << ",\"worker\":" << worker_
                     << ",\"accepted\":" << accepted
                     << ",\"reverted\":" << rows_.size() - accepted
                     << ",\"decisions\":[";
              bool first = true;
              for(const auto& row : rows_) {
                  if(!first)
                      stream << ',';
                  first = false;
                  stream << "{\"instance\":";
                  quote(stream, row.name);
                  stream << ",\"before\":";
                  quote(stream, row.before);
                  stream << ",\"proposed\":";
                  quote(stream, row.proposed);
                  stream << ",\"accepted\":"
                         << (row.accepted ? "true" : "false") << '}';
              }
              stream << "]}";
          });
    rows_.clear();
}

class Session::Changes : public odb::dbBlockCallBackObj {
   public:
    explicit Changes(odb::dbBlock* block) : block_(block) { addOwner(block); }

    void capture(const char* phase) noexcept {
        decltype(before_) before;
        before.swap(before_);
        try {
            std::vector<std::pair<std::string, odb::dbInst*>> objects;
            std::vector<std::string> removed;
            for(const auto& [name, original] : before) {
                if(auto* inst = block_->findInst(name.c_str())) {
                    if(!original || !original->matches(inst))
                        objects.emplace_back(name, inst);
                } else if(original) {
                    removed.push_back(name);
                }
            }
            if(objects.empty() && removed.empty())
                return;
            std::sort(objects.begin(), objects.end());
            std::sort(removed.begin(), removed.end());
            write(phase, "native_committed", "patch", [&](std::ostream& stream) {
                stream << ",\"objects\":{";
                bool first = true;
                for(const auto& [name, inst] : objects) {
                    if(!first)
                        stream << ',';
                    first = false;
                    quote(stream, "inst:" + name);
                    stream << ':';
                    writeInstance(stream, inst, name);
                }
                stream << "},\"remove\":[";
                first = true;
                for(const auto& name : removed) {
                    if(!first)
                        stream << ',';
                    first = false;
                    quote(stream, "inst:" + name);
                }
                stream << ']';
            });
        } catch(const std::exception& error) {
            std::cerr << "Replay stage capture failed: " << error.what() << '\n';
        }
    }

   private:
    // Record the first state only. A missing instance can be created and then
    // removed again by the same repair call without leaving a visible change.
    void remember(const char* name, odb::dbInst* inst, bool pins_dirty) noexcept {
        if(disabled.load(std::memory_order_relaxed))
            return;
        try {
            auto [it, inserted] = before_.try_emplace(name);
            auto& original = it->second;
            if(inserted && inst)
                original.emplace(inst);
            if(original && inst && pins_dirty && !original->original_nets)
                original->original_nets =
                    std::make_unique<TerminalNets>(terminalNets(inst));
        } catch(const std::exception& error) {
            std::cerr << "Replay change tracking failed: " << error.what() << '\n';
        }
    }

    void remember(odb::dbInst* inst, bool pins_dirty = false) noexcept {
        remember(inst->getConstName(), inst, pins_dirty);
    }

    void inDbInstCreate(odb::dbInst* inst) override { remember(inst->getConstName(), nullptr, true); }
    void inDbInstDestroy(odb::dbInst* inst) override { remember(inst, true); }
    void inDbInstPlacementStatusBefore(odb::dbInst* inst, const odb::dbPlacementStatus&) override { remember(inst); }
    void inDbInstSwapMasterBefore(odb::dbInst* inst, odb::dbMaster*) override { remember(inst, true); }
    void inDbPreMoveInst(odb::dbInst* inst) override { remember(inst); }
    void inDbPostInstRename(odb::dbInst* inst, const char* old_name) override {
        remember(old_name, inst, true);
        remember(inst->getConstName(), nullptr, true);
    }
    void inDbITermPreConnect(odb::dbITerm* term, odb::dbNet*) override { remember(term->getInst(), true); }
    void inDbITermPreDisconnect(odb::dbITerm* term) override { remember(term->getInst(), true); }
    void inDbITermDestroy(odb::dbITerm* term) override { remember(term->getInst(), true); }

    odb::dbBlock* block_;
    std::unordered_map<std::string, std::optional<InstanceState>> before_;
};

Session::Session(odb::dbBlock* block) noexcept {
    if(!enabled() || !block)
        return;
    try {
        changes_ = std::make_unique<Changes>(block);
    } catch(const std::exception& error) {
        std::cerr << "Replay observer unavailable: " << error.what() << '\n';
    }
}
Session::~Session() = default;

void Session::capture(const char* phase) noexcept {
    if(changes_)
        changes_->capture(phase);
}
}  // namespace ecc::replay
