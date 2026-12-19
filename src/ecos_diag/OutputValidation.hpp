#pragma once

#include <cctype>
#include <fstream>
#include <iostream>
#include <streambuf>
#include <string>
#include <sys/stat.h>
#include <zlib.h>

#include "ToolResultWriter.hpp"

namespace ecos::diag {

inline bool validateVerilogStream(std::istream& stream) {
    // Full-file streaming Verilog lexer (P0-16): carries comment/string/escape/token state across
    // 16 KiB chunks from byte 0 to EOF so long strings (>4 KiB), multiline \-continued strings,
    // block comments, or nested unclosed modules cannot spoof structural `module ... endmodule`.
    char buf[16384];
    bool in_block = false;
    bool in_line_comment = false;
    bool in_str = false;
    bool str_escape = false;
    bool str_escape_cr = false;
    bool pending_slash = false;
    bool pending_star = false;
    bool in_escaped_ident = false;
    bool saw_module = false;
    bool saw_endmodule = false;
    bool in_module = false;
    bool structural_error = false;
    std::string cur_tok;

    auto flush_tok = [&]() {
        if (cur_tok.empty()) return;
        if (cur_tok == "module") {
            if (in_module) {
                structural_error = true;
            }
            saw_module = true;
            in_module = true;
        } else if (cur_tok == "endmodule") {
            if (!in_module) {
                structural_error = true;
            } else {
                saw_endmodule = true;
                in_module = false;
            }
        }
        cur_tok.clear();
    };

    auto emit_code = [&](char c) {
        const unsigned char uc = static_cast<unsigned char>(c);
        if (std::isalnum(uc) || c == '_' || c == '$') {
            if (cur_tok.size() < 32) {
                cur_tok.push_back(c);
            } else {
                cur_tok.assign("#LONG#");
            }
        } else {
            flush_tok();
        }
    };

    while (stream.read(buf, sizeof(buf)) || stream.gcount() > 0) {
        const std::streamsize n = stream.gcount();
        for (std::streamsize idx = 0; idx < n; ++idx) {
            const char ch = buf[idx];
            if (in_line_comment) {
                if (ch == '\n') {
                    in_line_comment = false;
                    emit_code('\n');
                }
                continue;
            }
            if (in_block) {
                if (pending_star) {
                    if (ch == '/') {
                        in_block = false;
                        pending_star = false;
                        emit_code(' ');
                        continue;
                    }
                    pending_star = (ch == '*');
                    continue;
                }
                if (ch == '*') {
                    pending_star = true;
                }
                continue;
            }
            if (in_str) {
                if (str_escape_cr) {
                    str_escape_cr = false;
                    if (ch == '\n') {
                        continue;
                    }
                }
                if (str_escape) {
                    str_escape = false;
                    if (ch == '\r') {
                        str_escape_cr = true;
                    }
                    continue;
                }
                if (ch == '\\') {
                    str_escape = true;
                    continue;
                }
                if (ch == '"') {
                    in_str = false;
                    emit_code('"');
                    continue;
                }
                if (ch == '\n') {
                    // Unescaped newline inside a Verilog string literal is malformed/unterminated.
                    structural_error = true;
                    in_str = false;
                    emit_code('\n');
                    continue;
                }
                continue;
            }
            // R6-14: Handle escaped identifiers (\a//b ) BEFORE comment/string/slash recognition!
            if (in_escaped_ident) {
                if (std::isspace(static_cast<unsigned char>(ch))) {
                    in_escaped_ident = false;
                }
                continue;
            }
            if (pending_slash) {
                pending_slash = false;
                if (ch == '/') {
                    flush_tok();
                    in_line_comment = true;
                    continue;
                }
                if (ch == '*') {
                    flush_tok();
                    in_block = true;
                    continue;
                }
                emit_code('/');
            }
            if (ch == '\\') {
                flush_tok();
                in_escaped_ident = true;
                continue;
            }
            if (ch == '"') {
                flush_tok();
                in_str = true;
                emit_code('"');
                continue;
            }
            if (ch == '/') {
                pending_slash = true;
                continue;
            }
            emit_code(ch);
        }
    }
    if (pending_slash) {
        emit_code('/');
    }
    flush_tok();
    // R6-14: Reject unterminated block comments (`/*`) or string literals (`"`) at EOF!
    return !structural_error && !in_block && !in_str && saw_module && saw_endmodule && !in_module;
}

inline bool validateDefStream(std::istream& stream) {
    // Full-file streaming DEF lexer (P0-16 / R6-14): carries # comment, "..." quoted-string,
    // backslash escape, PROPERTYDEFINITIONS scope, and DESIGN/END DESIGN state across 16 KiB chunks.
    char buf[16384];
    bool in_line_comment = false;
    bool in_str = false;
    bool str_escape = false;
    bool str_escape_cr = false;
    bool escaped_next = false;
    bool in_prop_defs = false;
    bool in_design = false;
    bool structural_error = false;
    bool saw_design = false;
    bool saw_version = false;
    bool saw_end_design = false;
    std::string cur_tok;
    std::string prev_tok;

    auto flush_tok = [&]() {
        if (cur_tok.empty()) return;
        if (cur_tok == "PROPERTYDEFINITIONS" && prev_tok != "END") {
            in_prop_defs = true;
        } else if (prev_tok == "END" && cur_tok == "PROPERTYDEFINITIONS") {
            in_prop_defs = false;
        } else if (cur_tok == "DESIGN" && prev_tok != "END" && !in_prop_defs) {
            if (in_design) {
                structural_error = true;
            }
            saw_design = true;
            in_design = true;
        } else if (prev_tok == "END" && cur_tok == "DESIGN" && !in_prop_defs) {
            if (!in_design) {
                structural_error = true;
            } else {
                saw_end_design = true;
                in_design = false;
            }
        } else if (cur_tok == "VERSION" && prev_tok != "END") {
            saw_version = true;
        }
        prev_tok = cur_tok;
        cur_tok.clear();
    };

    while (stream.read(buf, sizeof(buf)) || stream.gcount() > 0) {
        const std::streamsize n = stream.gcount();
        for (std::streamsize idx = 0; idx < n; ++idx) {
            const char ch = buf[idx];
            if (in_line_comment) {
                if (ch == '\n') {
                    in_line_comment = false;
                }
                continue;
            }
            if (in_str) {
                if (str_escape_cr) {
                    str_escape_cr = false;
                    if (ch == '\n') {
                        continue;
                    }
                }
                if (str_escape) {
                    str_escape = false;
                    if (ch == '\r') {
                        str_escape_cr = true;
                    }
                    continue;
                }
                if (ch == '\\') {
                    str_escape = true;
                    continue;
                }
                if (ch == '"') {
                    in_str = false;
                }
                continue;
            }
            if (escaped_next) {
                escaped_next = false;
                cur_tok.assign("#ESC#");
                continue;
            }
            if (ch == '\\') {
                escaped_next = true;
                cur_tok.assign("#ESC#");
                continue;
            }
            if (ch == '#') {
                flush_tok();
                in_line_comment = true;
                continue;
            }
            if (ch == '"') {
                flush_tok();
                prev_tok = "\"\"";
                in_str = true;
                continue;
            }
            const unsigned char uc = static_cast<unsigned char>(ch);
            // F13 / R6-14: Only whitespace and DEF statement punctuation (`;`, `(`, `)`) delimit tokens!
            // Hierarchical path separators (`x0/DESIGN`, `x0/PROPERTYDEFINITIONS`, `u0.END`) stay ONE token.
            if (std::isspace(uc)) {
                flush_tok();
            } else if (ch == ';' || ch == '(' || ch == ')') {
                flush_tok();
                prev_tok.assign(1, ch);
            } else if (cur_tok != "#ESC#") {
                if (cur_tok.size() < 32) {
                    cur_tok.push_back(ch);
                } else {
                    cur_tok.assign("#LONG#");
                }
            }
        }
    }
    flush_tok();
    return !structural_error && !in_str && !escaped_next && (saw_design || saw_version) && saw_end_design && !in_design;
}

// A complete-looking END DESIGN or endmodule can precede a truncated gzip
// trailer. Require zlib to verify the CRC and size of every member.
class GzipInputBuffer final : public std::streambuf {
public:
    explicit GzipInputBuffer(std::istream& input) : input_(input) {
        initialized_ = inflateInit2(&stream_, MAX_WBITS + 16) == Z_OK;
    }
    ~GzipInputBuffer() override {
        if (initialized_) inflateEnd(&stream_);
    }

    GzipInputBuffer(const GzipInputBuffer&) = delete;
    GzipInputBuffer& operator=(const GzipInputBuffer&) = delete;
    bool complete() const { return complete_; }

protected:
    int_type underflow() override {
        while (initialized_) {
            if (stream_.avail_in == 0) {
                input_.read(compressed_, sizeof(compressed_));
                if (input_.bad()) return traits_type::eof();
                if (input_.gcount() == 0) {
                    complete_ = member_end_ && input_.eof();
                    return traits_type::eof();
                }
                stream_.next_in = reinterpret_cast<Bytef*>(compressed_);
                stream_.avail_in = static_cast<uInt>(input_.gcount());
            }
            if (member_end_) {
                if (inflateReset(&stream_) != Z_OK) return traits_type::eof();
                member_end_ = false;
            }
            stream_.next_out = reinterpret_cast<Bytef*>(plain_);
            stream_.avail_out = sizeof(plain_);
            const int status = inflate(&stream_, Z_NO_FLUSH);
            member_end_ = status == Z_STREAM_END;
            if (status != Z_OK && !member_end_) return traits_type::eof();
            if (stream_.avail_out < sizeof(plain_)) {
                setg(plain_, plain_, plain_ + sizeof(plain_) - stream_.avail_out);
                return traits_type::to_int_type(*gptr());
            }
        }
        return traits_type::eof();
    }

private:
    std::istream& input_;
    z_stream stream_{};
    char compressed_[16384];
    char plain_[16384];
    bool initialized_ = false;
    bool member_end_ = false;
    bool complete_ = false;
};

inline bool validateOutputStream(std::istream& input, const std::string& label) {
    if (label != "DEF" && label != "Verilog") return false;
    const auto validate = label == "DEF" ? validateDefStream : validateVerilogStream;
    unsigned char magic[2]{};
    if (!input.read(reinterpret_cast<char*>(magic), sizeof(magic))) return false;
    input.seekg(0);
    if (!input) return false;
    if (magic[0] != 0x1f || magic[1] != 0x8b) {
        return validate(input) && input.eof() && !input.bad();
    }
    GzipInputBuffer buffer(input);
    std::istream decoded(&buffer);
    return validate(decoded) && !decoded.bad() && buffer.complete();
}

inline bool verifyWrittenOutputFile(const std::string& path, const char* label,
                                    const timespec& start, std::string& sha256_out) {
    sha256_out.clear();
    if (path.empty()) {
        std::cerr << "Error: empty output " << label << " path" << std::endl;
        return false;
    }
    struct stat st {};
    if (::stat(path.c_str(), &st) != 0 || !S_ISREG(st.st_mode) || st.st_size <= 0) {
        std::cerr << "Error: failed to verify non-empty regular " << label << " file: " << path << std::endl;
        return false;
    }
    // P0-16: Strict nanosecond invocation freshness check (rejects same-second pre-existing stale outputs!).
    if (start.tv_sec > 0) {
        const bool older = (st.st_mtim.tv_sec < start.tv_sec) ||
                           (st.st_mtim.tv_sec == start.tv_sec &&
                            st.st_mtim.tv_nsec < start.tv_nsec);
        if (older) {
            std::cerr << "Error: stale pre-existing " << label << " output predates current invocation: " << path << std::endl;
            return false;
        }
    }
    std::ifstream input(path, std::ios::binary);
    if (!validateOutputStream(input, label)) {
        std::cerr << "Error: unreadable, truncated or invalid " << label << " output: "
                  << path << std::endl;
        return false;
    }
    // ECC verifies the original bytes, including the gzip envelope.
    if (!ToolResultWriter::ComputeFileSha256Hex(path, sha256_out)) {
        std::cerr << "Error: failed to compute SHA-256 for " << label << " file: " << path << std::endl;
        return false;
    }
    return true;
}

}  // namespace ecos::diag
