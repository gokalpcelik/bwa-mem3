// test/unit/test_manifest.cpp
//
// The `mem --manifest` parser (manifest_load, src/manifest.h): the field
// syntax, relative paths, the read group each line yields, and every line it
// refuses. test/regression/mem_manifest_cli.sh covers the alignment side.

#include "doctest/doctest.h"
#include "stderr_capture.h"
#include "temp_dir.h"

#include "bwa.h"
#include "manifest.h"

#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <string>
#include <vector>

namespace {

// A manifest file in its own scratch directory, loaded once.
struct Loaded {
    bwa_tests::TempDir dir;
    std::string path;
    std::vector<manifest_entry_t> entries;
    std::string error;
    int status;

    explicit Loaded(const std::string &text) : path(dir.file("m.txt")) {
        FILE *fp = std::fopen(path.c_str(), "wb");
        REQUIRE(fp != nullptr);
        REQUIRE(std::fwrite(text.data(), 1, text.size(), fp) == text.size());
        REQUIRE(std::fclose(fp) == 0);
        bwa_tests::QuietStderr quiet;  // bwa_set_rg reports a refused @RG itself
        status = manifest_load(path.c_str(), entries, error);
    }
    std::string in_dir(const char *name) const { return dir.path() + "/" + name; }
};

// A manifest field holding "@RG\tID:<id>\tSM:s" as -R takes it.
std::string rg(const std::string &id) { return "\"@RG\\tID:" + id + "\\tSM:s\""; }

void check_refused(const std::string &text, const std::string &expected) {
    CAPTURE(text);
    Loaded m(text);
    CHECK(m.status == -1);
    CHECK(m.entries.empty());
    CAPTURE(m.error);
    CHECK(m.error.find(expected) != std::string::npos);
}

}  // namespace

TEST_CASE("manifest_load: paired and single-end lines, in file order") {
    Loaded m("a_1.fq a_2.fq " + rg("a") + "\n" + "b.fq " + rg("b") + "\n");
    REQUIRE(m.status == 0);
    CHECK(m.error.empty());
    REQUIRE(m.entries.size() == 2);

    const manifest_entry_t &a = m.entries[0];
    CHECK(a.reads1 == m.in_dir("a_1.fq"));
    CHECK(a.reads2 == m.in_dir("a_2.fq"));
    CHECK(a.rg_id == "a");
    CHECK(a.rg_record == "@RG\tID:a\tSM:s");
    CHECK(a.line == 1);

    const manifest_entry_t &b = m.entries[1];
    CHECK(b.reads1 == m.in_dir("b.fq"));
    CHECK(b.reads2.empty());
    CHECK(b.rg_id == "b");
    CHECK(b.line == 2);
}

TEST_CASE("manifest_load: appending rg_arg to the header text yields rg_record") {
    Loaded m("a.fq " + rg("a") + "\n");
    REQUIRE(m.status == 0);
    char *hdr = bwa_insert_header(m.entries[0].rg_arg.c_str(), nullptr);
    REQUIRE(hdr != nullptr);
    CHECK(m.entries[0].rg_record == hdr);
    free(hdr);
}

TEST_CASE("manifest_load: comments, blank lines, separators, CRLF and a BOM") {
    Loaded m("\xef\xbb\xbf# comment\r\n\r\n \t \n  # indented\n"
             "\ta.fq\t \ta2.fq  " + rg("a") + "  \r\n" + "b.fq " + rg("b"));  // no final newline
    REQUIRE(m.status == 0);
    REQUIRE(m.entries.size() == 2);
    CHECK(m.entries[0].reads1 == m.in_dir("a.fq"));
    CHECK(m.entries[0].reads2 == m.in_dir("a2.fq"));
    CHECK(m.entries[0].rg_record == "@RG\tID:a\tSM:s");
    CHECK(m.entries[0].line == 5);
    CHECK(m.entries[1].line == 6);
}

TEST_CASE("manifest_load: quoted fields keep spaces, '#' and real TABs") {
    Loaded m("\"dir x/#1.fq\" \"@RG\tID:a b\tDS:two words\"\n");
    REQUIRE(m.status == 0);
    CHECK(m.entries[0].reads1 == m.in_dir("dir x/#1.fq"));
    CHECK(m.entries[0].rg_id == "a b");
    CHECK(m.entries[0].rg_record == "@RG\tID:a b\tDS:two words");
}

TEST_CASE("manifest_load: an unquoted @RG field with literal \\t") {
    Loaded m("a.fq @RG\\tID:a\\tSM:s\n");
    REQUIRE(m.status == 0);
    CHECK(m.entries[0].rg_record == "@RG\tID:a\tSM:s");
}

TEST_CASE("manifest_load: absolute paths are left alone") {
    Loaded m("/data/a_1.fq /data/a_2.fq " + rg("a") + "\n");
    REQUIRE(m.status == 0);
    CHECK(m.entries[0].reads1 == "/data/a_1.fq");
    CHECK(m.entries[0].reads2 == "/data/a_2.fq");
}

TEST_CASE("manifest_load: bwa_rg_id is left as it was") {
    char saved[sizeof(bwa_rg_id)];
    memcpy(saved, bwa_rg_id, sizeof(saved));
    std::strcpy(bwa_rg_id, "before");
    {
        Loaded good("a.fq " + rg("a") + "\n");
        CHECK(good.status == 0);
        CHECK(std::string(bwa_rg_id) == "before");
        Loaded bad("a.fq \"@RG\\tSM:s\"\n");
        CHECK(bad.status == -1);
        CHECK(std::string(bwa_rg_id) == "before");
    }
    memcpy(bwa_rg_id, saved, sizeof(saved));
}

TEST_CASE("manifest_load: refused field syntax") {
    check_refused(rg("a") + "\n", "line 1: expected <reads1>");
    check_refused("a b c " + rg("a") + "\n", "got 4 field");
    // Unquoted real TABs split the @RG line into fields.
    check_refused("a.fq @RG\tID:a\tSM:s\n", "got 4 field(s) (put double quotes");
    check_refused("a.fq b.fq\n", "the last field must be an @RG line");
    check_refused(rg("a") + " a.fq " + rg("b") + "\n", "only the last field");
    check_refused("a.fq \"@RG\\tID:a\n", "unterminated double quote");
    check_refused("\"a.fq\"x " + rg("a") + "\n", "after a closing double quote");
    check_refused("a\"b.fq " + rg("a") + "\n", "inside an unquoted field");
    check_refused("\"\" " + rg("a") + "\n", "empty field");
    check_refused(std::string("a\0b.fq ", 7) + rg("a") + "\n", "NUL byte");
    // A '#' only starts a comment at the beginning of a line.
    check_refused("a.fq " + rg("a") + " # lane 1\n", "got 5 field");
}

TEST_CASE("manifest_load: refused read groups") {
    check_refused("a.fq \"@RG\\tSM:s\"\n", "invalid @RG line");
    check_refused("a.fq \"@RG\\tID:\\tSM:s\"\n", "ID is empty");
    check_refused("a.fq \"@RG\\tID:" + std::string(300, 'x') + "\"\n", "invalid @RG line");
    check_refused("a.fq \"@RGX\\tID:a\"\n", "must start with");
    check_refused("a.fq \"@RG\\tID:a\\n@RG\\tID:b\"\n", "line break");
    check_refused("a.fq \"@RG\\tID:a\\tSM:s\\r\"\n", "line break");
    // The header text is unescaped twice and RG:Z once, so these would differ.
    check_refused("a.fq \"@RG\\tID:a\\\\b\"\n", "must not contain backslashes");
    check_refused("a.fq " + rg("a") + "\nb.fq " + rg("a") + "\n",
                  "line 2: duplicate read group ID 'a' (first used on line 1)");
}

TEST_CASE("manifest_load: refused read inputs") {
    for (const char *input : {"-", "\"<cat a.fq\"", "http://host.invalid/a.fq",
                              "ftp://host.invalid/a.fq"}) {
        check_refused(std::string(input) + " " + rg("a") + "\n", "is not a file path");
        check_refused("a.fq " + std::string(input) + " " + rg("a") + "\n", "is not a file path");
    }
}

TEST_CASE("manifest_load: a manifest that lists nothing or cannot be read") {
    check_refused("", "lists no read groups");
    check_refused("# only a comment\n\n", "lists no read groups");

    bwa_tests::TempDir dir;
    std::vector<manifest_entry_t> entries(1);
    std::string error;
    CHECK(manifest_load(dir.file("absent").c_str(), entries, error) == -1);
    CHECK(entries.empty());
    CHECK(error.find("cannot open") != std::string::npos);
    CHECK(manifest_load(dir.path().c_str(), entries, error) == -1);
    CHECK(error.find("is a directory") != std::string::npos);
}
