#include "ecos_diag/OutputValidation.hpp"

#include <fcntl.h>
#include <sys/stat.h>
#include <unistd.h>

#include <filesystem>
#include <fstream>
#include <iostream>
#include <sstream>
#include <stdexcept>
#include <string>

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
        // Independent SHA-256 fixtures for the exact plain bytes above.
        const std::string plain_sha = def ? "75d7dae700e69026e825eaad4a026883ba5171a4477344466fb075cf36e72681"
                                          : "242ee823641b48d81cb5c1d5dc4dd296bd44b954ec13f4eccd1bd5464a2d115e";
        const auto check = [&](const std::string& data, bool expected, const char* file = "out.gz",
                               timespec since = {}) {
            const auto path = (directory / file).string();
            std::ofstream output(path, std::ios::binary);
            output << data;
            output.close();
            const timespec stamp[] = {{0, UTIME_OMIT}, {1700000000, 100}};
            if (!output || ::utimensat(AT_FDCWD, path.c_str(), stamp, 0) != 0) {
                throw std::runtime_error("failed to prepare output fixture");
            }
            std::string sha = "old digest", raw;
            std::ostringstream diagnostic;
            auto* previous = std::cerr.rdbuf(diagnostic.rdbuf());
            const bool ok = ecos::diag::verifyWrittenOutputFile(path, label, since, sha);
            std::cerr.rdbuf(previous);
            ++checks;
            bool verified = sha.empty() && !diagnostic.str().empty();
            if (ok) {
                verified = ecos::diag::ToolResultWriter::ComputeFileSha256Hex(path, raw) && raw == sha;
                if (data == valid) verified = verified && sha == plain_sha;
                if (data == compressed) verified = verified && sha != plain_sha;
            }
            if (ok != expected || !verified) {
                std::cerr << "Failed check " << checks << " for " << label << '\n' << diagnostic.str();
                ++failures;
            }
        };
        check("", false, "empty");
        check(gzip(""), false);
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
        check(compressed + gzip("").substr(0, 10), false);
        check(compressed, false, "stale.gz", {1700000001, 0});
        check(valid, false, "stale", {1700000000, 101});
        check(compressed, true, "equal.gz", {1700000000, 100});
    }
    std::filesystem::remove_all(directory);
    std::cout << checks - failures << "/" << checks << " checks passed\n";
    return failures != 0;
}
