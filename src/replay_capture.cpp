#include "replay_capture.h"
#include "odb/db.h"
#include "odb/dbBlockCallBackObj.h"
#include <algorithm>
#include <atomic>
#include <chrono>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <limits>
#include <mutex>
#include <optional>
#include <stdexcept>
#include <string>
#include <string_view>
#include <unordered_map>
#include <unistd.h>
#include <vector>

namespace ecc::replay {
namespace {
std::atomic<bool> disabled{false};

// Consume the valid prefix of a UTF-8 sequence. Leave the first byte that
// does not fit for the next iteration so valid neighboring text is preserved.
std::size_t quoteUtf8(std::ostream& stream, std::string_view text) {
    const auto first = static_cast<unsigned char>(text[0]);
    if(first < 0xc2 || first > 0xf4) {
        stream << "\\uFFFD";
        return 1;
    }

    const std::size_t width = first < 0xe0 ? 2 : (first < 0xf0 ? 3 : 4);
    // Restrict the second byte to exclude overlong encodings, surrogates,
    // and values above U+10FFFF.
    const unsigned char lower = first == 0xe0 ? 0xa0 : (first == 0xf0 ? 0x90 : 0x80);
    const unsigned char upper = first == 0xed ? 0x9f : (first == 0xf4 ? 0x8f : 0xbf);
    std::size_t length = 1;
    while(length < width && length < text.size()) {
        const auto byte = static_cast<unsigned char>(text[length]);
        if(byte < (length == 1 ? lower : 0x80) || byte > (length == 1 ? upper : 0xbf))
            break;
        ++length;
    }
    if(length == width)
        stream.write(text.data(), length);
    else
        stream << "\\uFFFD";
    return length;
}

void quote(std::ostream& stream, std::string_view text) {
    constexpr char hex[] = "0123456789abcdef";
    stream << '"';
    for(std::size_t i = 0; i < text.size();) {
        const auto c = static_cast<unsigned char>(text[i]);
        if(c >= 0x80) {
            i += quoteUtf8(stream, text.substr(i));
            continue;
        }
        if(c == '"' || c == '\\')
            stream << '\\' << c;
        else if(c < 32)
            stream << "\\u00" << hex[c >> 4] << hex[c & 0x0f];
        else
            stream << c;
        ++i;
    }
    stream << '"';
}
// Pin coordinates follow the master, orientation and bounding box. Only
// edits that can change connectivity need a baseline for the terminal nets.
using TerminalNets = std::vector<std::string>;

const char* netName(odb::dbITerm* term) {
    auto* net = term ? term->getNet() : nullptr;
    const auto* name = net ? net->getConstName() : nullptr;
    return name ? name : "";
}

TerminalNets terminalNets(odb::dbInst* inst) {
    TerminalNets nets;
    for(auto* term : inst->getITerms()) {
        nets.emplace_back(netName(term));
    }
    return nets;
}

struct InstanceState {
    explicit InstanceState(odb::dbInst* inst) {
        auto* master = inst ? inst->getMaster() : nullptr;
        auto* box = inst ? inst->getBBox() : nullptr;
        const auto* name = master ? master->getConstName() : nullptr;
        if(!name || !box)
            throw std::runtime_error("missing replay instance geometry");
        master_name = name;
        orient = inst->getOrient();
        status = inst->getPlacementStatus();
        bbox = box->getBox();
    }

    bool matches(odb::dbInst* inst) const {
        auto* master = inst ? inst->getMaster() : nullptr;
        auto* box = inst ? inst->getBBox() : nullptr;
        const auto* name = master ? master->getConstName() : nullptr;
        if(!name || !box || master_name != name ||
           orient != inst->getOrient() || status != inst->getPlacementStatus() ||
           bbox != box->getBox())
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
    auto* master = inst ? inst->getMaster() : nullptr;
    auto* box = inst ? inst->getBBox() : nullptr;
    const auto* master_name = master ? master->getConstName() : nullptr;
    const auto* orient = inst ? inst->getOrient().getString() : nullptr;
    if(!master_name || !box || !orient || !*orient)
        throw std::runtime_error("missing replay instance geometry");
    const auto bbox = box->getBox();
    stream << "{\"kind\":";
    quote(stream, master->isBlock() ? "macro" : "instance");
    stream << ",\"name\":";
    quote(stream, name);
    stream << ",\"master\":";
    quote(stream, master_name);
    stream << ",\"orient\":";
    quote(stream, orient);
    stream << ",\"placed\":" << (inst->isPlaced() ? "true" : "false");
    stream << ",\"fixed\":" << (inst->isFixed() ? "true" : "false");
    stream << ",\"bbox\":[" << bbox.xMin() << ',' << bbox.yMin() << ','
           << bbox.xMax() << ',' << bbox.yMax() << ']';
    // ECC's patch scope replaces the object. It derives a translate delta
    // only when the incoming absolute pin positions match the movement.
    stream << ",\"pins\":{";
    bool first = true;
    for(auto* term : inst->getITerms()) {
        auto* mterm = term ? term->getMTerm() : nullptr;
        const auto* pin_name = mterm ? mterm->getConstName() : nullptr;
        if(!pin_name || !term->getInst())
            throw std::runtime_error("missing replay instance terminal");
        int x = 0, y = 0;
        if(!term->getAvgXY(&x, &y))
            continue;
        if(!first)
            stream << ',';
        first = false;
        quote(stream, pin_name);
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
void failCapture(const char* message, const char* directory = nullptr) noexcept {
    if(disabled.exchange(true))
        return;
    std::filesystem::path temp;
    try {
        if(!directory)
            directory = std::getenv("ECC_REPLAY_CAPTURE_DIR");
        if(directory && *directory) {
            const auto target = std::filesystem::path(directory) / "error.json";
            temp = target.string() + "." + std::to_string(getpid()) + ".tmp";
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
        if(text[end] == '\0' && offset >= 0)
            return offset;
    } catch(...) {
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
    if(!phase || !domain || !scope)
        return;
    std::string dir;
    std::filesystem::path temp;
    std::unique_lock< std::mutex > lock;
    const auto reportFailure = [&](const char* message) noexcept {
        failCapture(message, dir.empty() ? nullptr : dir.c_str());
        try {
            if(!temp.empty()) {
                std::error_code ec;
                std::filesystem::remove(temp, ec);
            }
        } catch(...) {
        }
    };
    try {
        const auto* dir_env = std::getenv("ECC_REPLAY_CAPTURE_DIR");
        if(!dir_env || !*dir_env)
            return;
        dir = dir_env;
        auto& state = writerState();
        lock = std::unique_lock< std::mutex >(state.mutex);
        if(disabled.load())
            return;
        const auto started = state.started;
        const auto offset = state.offset;
        auto& sequence = state.sequence;
        const auto delta = std::max(
            std::chrono::nanoseconds::rep{0},
            std::chrono::duration_cast<std::chrono::nanoseconds>(
                std::chrono::steady_clock::now() - started).count());
        constexpr auto max_elapsed = std::numeric_limits<long long>::max();
        const auto elapsed = delta > max_elapsed - offset ? max_elapsed : offset + delta;
        const auto directory = std::filesystem::path(dir);
        const auto target =
            directory / ("sizer-" + std::to_string(getpid()) + "-" + std::to_string(offset) + "-" +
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
        if(!phase || disabled.load())
            return;
        try {
            decltype(before_) before;
            {
                const std::lock_guard lock(before_mutex_);
                before.swap(before_);
            }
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
            write(phase, "algorithm_state", "patch", [&](std::ostream& stream) {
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
        if(!name || disabled.load(std::memory_order_relaxed))
            return;
        try {
            const std::lock_guard lock(before_mutex_);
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
        if(inst)
            remember(inst->getConstName(), inst, pins_dirty);
    }

    void rememberTerm(odb::dbITerm* term) noexcept {
        if(!term || disabled.load(std::memory_order_relaxed))
            return;
        try {
            remember(term->getInst(), true);
        } catch(const std::exception& error) {
            failCapture(error.what());
        } catch(...) {
            failCapture("unknown replay terminal tracking error");
        }
    }

    void inDbInstCreate(odb::dbInst* inst) override {
        if(inst)
            remember(inst->getConstName(), nullptr, true);
    }
    void inDbInstDestroy(odb::dbInst* inst) override { remember(inst, true); }
    void inDbInstPlacementStatusBefore(odb::dbInst* inst, const odb::dbPlacementStatus&) override { remember(inst); }
    void inDbInstSwapMasterBefore(odb::dbInst* inst, odb::dbMaster*) override { remember(inst, true); }
    void inDbPreMoveInst(odb::dbInst* inst) override { remember(inst); }
    void inDbPostInstRename(odb::dbInst* inst, const char* old_name) override {
        if(!inst)
            return;
        remember(old_name, inst, true);
        remember(inst->getConstName(), nullptr, true);
    }
    void inDbITermPreConnect(odb::dbITerm* term, odb::dbNet*) override { rememberTerm(term); }
    void inDbITermPreDisconnect(odb::dbITerm* term) override { rememberTerm(term); }
    void inDbITermDestroy(odb::dbITerm* term) override { rememberTerm(term); }

    odb::dbBlock* block_;
    std::mutex before_mutex_;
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
