#include "ecos_diag/CrashSignalHandler.hpp"
#include "ecos_diag/NativeToolError.hpp"
#include "ecos_diag/ToolResultWriter.hpp"

#include <sys/wait.h>
#include <unistd.h>

#include <csignal>
#include <iostream>
#include <string>

namespace {
bool crashRecord()
{
  int fds[2];
  if (::pipe(fds) != 0)
    return false;
  const auto pid = ::fork();
  if (pid == 0) {
    ::close(fds[0]);
    if (!ecos::diag::CrashSignalGuard::InstallWithPipeFd(fds[1]))
      _exit(1);
    ecos::diag::CrashSignalGuard::SetStageId(43);
    ::raise(SIGABRT);
    _exit(2);
  }
  ::close(fds[1]);
  ecos::diag::RawCrashRecord record{};
  const auto bytes = ::read(fds[0], &record, sizeof(record));
  ::close(fds[0]);
  int status = 0;
  return pid > 0 && ::waitpid(pid, &status, 0) == pid && WIFSIGNALED(status)
         && WTERMSIG(status) == SIGABRT && bytes == sizeof(record)
         && record.magic == 0x45434f53 && record.version == 1
         && record.pid == pid && record.signal_number == SIGABRT
         && record.stage_id == 43 && record.fault_addr == 0;
}

bool nativeResult()
{
  using namespace ecos::diag;
  const NativeToolError error(
      "artifact.missing", "read_def", std::string(511, 'x') + "界");
  ToolResultPayload payload;
  payload.attempt_id = "a";
  payload.invocation_id = "i";
  payload.tool_id = "sizer";
  auto& observation = payload.observations.emplace_back();
  observation.rule_id = error.rule_id();
  observation.substage = error.substage();
  observation.summary = error.what();
  std::string json, reason;
  if (observation.summary != std::string(511, 'x')
      || !ToolResultWriter::Serialize(payload, json, reason)
      || json.find(R"("rule_id":"artifact.missing")") == std::string::npos
      || json.find(R"("substage":"read_def")") == std::string::npos)
    return false;
  observation.summary.append("xx");
  return !ToolResultWriter::Serialize(payload, json, reason) && !reason.empty();
}
}  // namespace

int main()
{
  if (!crashRecord()) {
    std::cerr << "Crash record or signal termination mismatch\n";
    return 1;
  }
  if (!nativeResult()) {
    std::cerr << "Native error or result serialization mismatch\n";
    return 1;
  }
  std::cout << "2/2 SDK checks passed\n";
}
