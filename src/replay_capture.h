#pragma once
#include <cstdint>
#include <memory>
#include <string>
#include <vector>
namespace odb {
class dbBlock;
}
namespace ecc::replay {
bool enabled() noexcept;
void initialize() noexcept;
void flushDecisionSummary() noexcept;
}  // namespace ecc::replay

namespace ecc::replay {
class Session {
   public:
    explicit Session(odb::dbBlock* block) noexcept;
    ~Session();
    Session(const Session&) = delete;
    Session& operator=(const Session&) = delete;
    void capture(const char* phase) noexcept;

   private:
    class Changes;
    std::unique_ptr<Changes> changes_;
};
}  // namespace ecc::replay

namespace ecc::replay {
// Bounded per-algorithm CELL decisions. These are not committed OpenDB
// geometry.
class Decisions {
   public:
    Decisions(const char* algorithm, unsigned worker = 0) noexcept;
    ~Decisions();
    Decisions(const Decisions&) = delete;
    Decisions& operator=(const Decisions&) = delete;
    bool wantsDetails() noexcept;
    void record(const std::string& name, const std::string& before,
                const std::string& proposed, bool accepted) noexcept;

   private:
    struct Row {
        std::string name, before, proposed;
        bool accepted;
    };
    void flush() noexcept;
    bool active_;
    bool capped_ = false;
    std::uint64_t total_ = 0, accepted_ = 0, suppressed_ = 0;
    const char* algorithm_;
    unsigned worker_;
    std::vector< Row > rows_;
};
}  // namespace ecc::replay
