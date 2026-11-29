#pragma once
#include <memory>
namespace odb {
class dbBlock;
}
namespace ecc::replay {
bool enabled() noexcept;
void initialize() noexcept;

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
