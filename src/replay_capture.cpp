#include "replay_capture.h"
#include "odb/db.h"
#include "odb/dbBlockCallBackObj.h"
#include <algorithm>
#include <atomic>
#include <chrono>
#include <unordered_map>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <mutex>
#include <optional>
#include <string>
#include <vector>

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
void failCapture(const char* message) noexcept {
    if(disabled.exchange(true))
        return;
    std::filesystem::path temp;
    try {
        const char* dir = std::getenv("ECC_REPLAY_CAPTURE_DIR");
        if(dir && *dir) {
            const auto target = std::filesystem::path(dir) / "error.json";
            temp = target.string() + ".tmp";
            std::ofstream stream(temp);
            stream.exceptions(std::ios::badbit | std::ios::failbit);
            stream << "{\"error\":\"sizer capture failed\"}";
            stream.close();
            std::filesystem::rename(temp, target);
        }
    } catch(...) {
        try {
            if(!temp.empty()) {
                std::error_code ec;
                std::filesystem::remove(temp, ec);
            }
        } catch(...) {
        }
    }
    try {
        std::cerr << "Replay capture failed: " << message << '\n';
    } catch(...) {
    }
}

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
        failCapture(message);
        try {
            if(!temp.empty()) {
                std::error_code ec;
                std::filesystem::remove(temp, ec);
            }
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

}  // namespace

void initialize() noexcept {
    if(!enabled())
        return;
    try {
        (void)writerState();
    }
    catch(const std::exception& error) {
        failCapture(error.what());
    }
    catch(...) {
        failCapture("unknown replay clock error");
    }
}

class Session::Changes : public odb::dbBlockCallBackObj {
   public:
    explicit Changes(odb::dbBlock* block) : block_(block) { addOwner(block); }

    void capture(const char* phase) noexcept {
        if(disabled.load())
            return;
        try {
            decltype(before_) before;
            before.swap(before_);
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
            failCapture(error.what());
        } catch(...) {
            failCapture("unknown replay stage capture error");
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
            failCapture(error.what());
        } catch(...) {
            failCapture("unknown replay change tracking error");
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
        failCapture(error.what());
    } catch(...) {
        failCapture("unknown replay observer error");
    }
}
Session::~Session() = default;

void Session::capture(const char* phase) noexcept {
    if(changes_)
        changes_->capture(phase);
}
}  // namespace ecc::replay
