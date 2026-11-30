#include "replay_capture.h"
#include "odb/db.h"
#include "odb/dbBlockCallBackObj.h"
#include <cstdlib>
#include <filesystem>
#include <new>
#include <string>
#include <string_view>
#include <unistd.h>

namespace {
enum class AllocationFailure { none, standard, unknown };
thread_local AllocationFailure next_failure = AllocationFailure::none;

class FailRemember : public odb::dbBlockCallBackObj
{
  void inDbPreMoveInst(odb::dbInst*) override
  {
    next_failure = AllocationFailure::unknown;
  }
};
}  // namespace

void* operator new(std::size_t size)
{
  const auto failure = next_failure;
  next_failure = AllocationFailure::none;
  if (failure == AllocationFailure::unknown)
    throw 1;
  if (failure == AllocationFailure::standard)
    throw std::bad_alloc();
  if (void* ptr = std::malloc(size ? size : 1))
    return ptr;
  throw std::bad_alloc();
}

void operator delete(void* ptr) noexcept
{
  std::free(ptr);
}

void operator delete(void* ptr, std::size_t) noexcept
{
  std::free(ptr);
}

int main(int argc, char** argv)
{
  const std::string_view mode = argc == 2 ? argv[1] : "";
  if (mode == "null-without-initialize") {
    ecc::replay::Session empty(nullptr);
    empty.capture("null_block");
    empty.capture(nullptr);
  } else {
    ecc::replay::initialize();
  }
  if (mode == "expect-write-failure") {
    const auto* directory = std::getenv("ECC_REPLAY_CAPTURE_DIR");
    if (!directory || !std::filesystem::create_directory(
                          std::filesystem::path(directory)
                          / ("sizer-" + std::to_string(getpid()) + "-0-1.json")))
      return 1;
  }
  auto* db = odb::dbDatabase::create();
  auto* tech = odb::dbTech::create(db, "tech");
  auto* layer = odb::dbTechLayer::create(tech, "M1", odb::dbTechLayerType::ROUTING);
  auto* lib = odb::dbLib::create(db, "lib", tech, '/');
  auto* master = odb::dbMaster::create(lib, "BUF");
  master->setWidth(100);
  master->setHeight(100);
  auto* input = odb::dbMTerm::create(master, "A", odb::dbIoType::INPUT);
  auto* pin = odb::dbMPin::create(input);
  odb::dbBox::create(pin, layer, 10, 10, 20, 20);
  master->setFrozen();
  auto* larger = odb::dbMaster::create(lib, "BUF_X2");
  larger->setWidth(200);
  larger->setHeight(100);
  odb::dbMTerm::create(larger, "A", odb::dbIoType::INPUT);
  larger->setFrozen();
  auto* chip = odb::dbChip::create(db, tech);
  auto* block = odb::dbBlock::create(chip, "test");
  odb::dbInst::create(block, master, "untouched");
  auto* resized = odb::dbInst::create(block, master, "resized");
  auto* moved = odb::dbInst::create(block, master, "moved");
  auto* rewired = odb::dbInst::create(block, master, "rewired");
  auto* removed = odb::dbInst::create(block, master, "removed");
  auto* reverted = odb::dbInst::create(block, master, "reverted");
  auto* renamed = odb::dbInst::create(block, master, "old_name");
  auto* original_net = odb::dbNet::create(block, "original");
  auto* other_net = odb::dbNet::create(block, "other");
  reverted->findITerm("A")->connect(original_net);
  if (mode == "expect-capture-failure" || mode == "expect-remember-failure") {
    FailRemember fault;
    if (mode == "expect-remember-failure")
      fault.addOwner(block);
    bool disabled;
    {
      ecc::replay::Session session(block);
      // Create a valid patch first, then fail while tracking or capturing.
      rewired->findITerm("A")->connect(other_net);
      session.capture("before_failure");
      moved->setLocation(10, 20);
      fault.removeOwner();
      if (mode == "expect-capture-failure")
        next_failure = AllocationFailure::standard;
      session.capture("failed_stage");
      disabled = !ecc::replay::enabled();
      moved->setLocation(30, 40);
      session.capture("after_failure");
    }
    odb::dbDatabase::destroy(db);
    return disabled ? 0 : 1;
  }
  {
    ecc::replay::Session session(block);
    odb::dbDatabase::beginEco(block);
    reverted->setLocation(500, 600);
    reverted->findITerm("A")->connect(other_net);
    odb::dbInst::create(block, master, "temporary");
    odb::dbDatabase::undoEco(block);
    session.capture("rolled_back");

    odb::dbInst::create(block, master, "inserted");
    if (mode == "utf8") {
      odb::dbInst::create(block, master,
                         "cell\t_\"_\\_\xc2\xa2_\xe4\xb8\xad_\xf0\x9f\x98\x80"
                         "_\xff_\xed\xa0\x80_\xf4\x90\x80\x80_\xe2\x82");
    }
    resized->swapMaster(larger);
    rewired->findITerm("A")->connect(other_net);
    moved->setLocation(300, 400);
    moved->findITerm("A")->connect(other_net);
    odb::dbInst::destroy(removed);
    renamed->rename("new_name");
    if (mode == "null-without-initialize")
      session.capture(nullptr);
    session.capture("design_repair_complete");
    moved->setLocation(0, 0);
    session.capture("setup_repair_complete");
    moved->setLocation(10, 20);
    moved->setLocation(0, 0);
    moved->findITerm("A")->connect(original_net);
    moved->findITerm("A")->connect(other_net);
    session.capture("unchanged");
  }
  odb::dbDatabase::destroy(db);
  if (mode == "expect-write-failure")
    return ecc::replay::enabled() ? 1 : 0;
}
