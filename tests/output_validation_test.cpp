#include "ecos_diag/OutputValidation.hpp"

#include <ctime>
#include <filesystem>
#include <stdexcept>
#include <unistd.h>

namespace {
std::string gzip(const std::string& text) {
    z_stream state{};
    if (deflateInit2(&state, Z_DEFAULT_COMPRESSION, Z_DEFLATED, MAX_WBITS + 16, 8,
                     Z_DEFAULT_STRATEGY) != Z_OK) throw std::runtime_error("deflateInit2");
    std::string data(deflateBound(&state, text.size()), '\0');
    state.next_in = reinterpret_cast<Bytef*>(const_cast<char*>(text.data()));
    state.avail_in = text.size();
    state.next_out = reinterpret_cast<Bytef*>(data.data());
    state.avail_out = data.size();
    const int status = deflate(&state, Z_FINISH);
    data.resize(state.total_out);
    deflateEnd(&state);
    if (status != Z_STREAM_END) throw std::runtime_error("deflate");
    return data;
}
}  // namespace

int main() {
    char temporary[] = "/tmp/sizer-validation-XXXXXX";
    if (!mkdtemp(temporary)) return 1;
    const std::filesystem::path directory(temporary);
    int failures = 0;
    int checks = 0;
    for (const auto* label : {"DEF", "Verilog"}) {
        const bool def = std::string(label) == "DEF";
        const std::string start = def ? "VERSION 5.8 ;\nDESIGN top ;\n" : "module top();\n";
        const std::string end = def ? "END DESIGN\n" : "endmodule\n";
        const std::string valid = start + std::string(65536, ' ') + end;
        const std::string compressed = gzip(valid);
        const auto check = [&](const std::string& data, bool expected, const char* file = "out.gz",
                               timespec since = {}) {
            const auto path = (directory / file).string();
            std::ofstream(path, std::ios::binary) << data;
            std::string sha, raw;
            const bool ok = ecos::diag::verifyWrittenOutputFile(path, label, since, sha);
            ++checks;
            if (ok != expected || (ok && (!ecos::diag::ToolResultWriter::ComputeFileSha256Hex(path, raw)
                                          || raw != sha)) || (!ok && !sha.empty())) {
                std::cerr << "Failed check " << checks << " for " << label << '\n';
                ++failures;
            }
        };
        check(valid, true, "plain");
        check(valid, true);
        check(compressed, true);
        check(compressed, true, "no-extension");
        check(gzip(start) + gzip(end), true);
        check(start, false);
        check(gzip(start + (def ? "# " : "// ") + end), false);
        check(compressed.substr(0, compressed.size() - 1), false);
        check(compressed.substr(0, compressed.size() / 2), false);
        check(compressed + "junk", false);
        for (int offset : {8, 4}) {
            auto corrupt = compressed;
            corrupt[corrupt.size() - offset] ^= 1;
            check(corrupt, false);
        }
        check(compressed, false, "stale.gz", {time(nullptr) + 60, 0});
    }
    std::filesystem::remove_all(directory);
    std::cout << checks - failures << "/" << checks << " checks passed\n";
    return failures != 0;
}
