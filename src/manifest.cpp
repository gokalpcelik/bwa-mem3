/* Parser for the `mem --manifest` file; the format is described in manifest.h. */

#include <errno.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <sys/stat.h>
#include <map>

#include "bwa.h"
#include "fastmap.h" /* kopen_is_local_path */
#include "manifest.h"

/* Split one line into its fields. Returns false with the reason in `why`. */
static bool split_fields(const char *s, std::vector<std::string> &fields, std::string &why)
{
    for (;;) {
        while (*s == ' ' || *s == '\t') ++s;
        if (*s == '\0') return true;
        std::string field;
        if (*s == '"') {
            const char *end = strchr(s + 1, '"');
            if (end == NULL) {
                why = "unterminated double quote";
                return false;
            }
            if (end[1] != '\0' && end[1] != ' ' && end[1] != '\t') {
                why = "text directly after a closing double quote";
                return false;
            }
            field.assign(s + 1, end);
            s = end + 1;
        } else {
            const char *end = s;
            for (; *end != '\0' && *end != ' ' && *end != '\t'; ++end) {
                if (*end == '"') {
                    why = "double quote inside an unquoted field";
                    return false;
                }
            }
            field.assign(s, end);
            s = end;
        }
        if (field.empty()) {
            why = "empty field";
            return false;
        }
        fields.push_back(field);
    }
}

/* Fill the read group members of `e` from the manifest's @RG field. */
static bool parse_read_group(const std::string &field, manifest_entry_t &e, std::string &why)
{
    char saved_id[sizeof(bwa_rg_id)];
    memcpy(saved_id, bwa_rg_id, sizeof(saved_id));
    char *rg_arg = bwa_set_rg(field.c_str()); /* prints its own diagnostic */
    const std::string id = rg_arg != NULL ? bwa_rg_id : "";
    memcpy(bwa_rg_id, saved_id, sizeof(saved_id));
    if (rg_arg == NULL) {
        why = "invalid @RG line";
        return false;
    }
    /* -R's header text goes through the backslash escapes twice (bwa_set_rg,
     * then bwa_insert_header) while the RG:Z value goes through them once.
     * Check the record that will really be written, so that no escape can add a
     * header line or make the header ID differ from the records' RG:Z. */
    char *record = bwa_insert_header(rg_arg, NULL);
    e.rg_arg = rg_arg;
    e.rg_record = record != NULL ? record : "";
    e.rg_id = id;
    free(rg_arg);
    free(record);

    if (e.rg_record.compare(0, 4, "@RG\t") != 0) {
        why = "the @RG field must start with \"@RG\\t\"";
        return false;
    }
    if (e.rg_record.find_first_of("\r\n") != std::string::npos) {
        why = "the @RG line must not contain a line break";
        return false;
    }
    if (id.empty()) {
        why = "the read group ID is empty";
        return false;
    }
    const size_t tag = e.rg_record.find("\tID:");
    const size_t start = tag == std::string::npos ? std::string::npos : tag + 4;
    if (start == std::string::npos ||
        e.rg_record.substr(start, e.rg_record.find('\t', start) - start) != id) {
        why = "the read group ID must not contain backslashes";
        return false;
    }
    return true;
}

/* Check that `field` names a file, and prefix `dir` to a relative path. */
static bool resolve_reads_path(const std::string &field, const std::string &dir,
                               std::string &out, std::string &why)
{
    if (!kopen_is_local_path(field.c_str())) {
        why = "read input '" + field + "' is not a file path; \"-\", \"<cmd\", "
              "http:// and ftp:// are not supported in a manifest";
        return false;
    }
    out = field[0] == '/' ? field : dir + field;
    return true;
}

static bool parse_line(const char *s, const std::string &dir, manifest_entry_t &e,
                       std::string &why)
{
    std::vector<std::string> fields;
    if (!split_fields(s, fields, why)) return false;
    if (fields.size() != 2 && fields.size() != 3) {
        why = "expected <reads1> <reads2> \"@RG...\" or <reads> \"@RG...\", got " +
              std::to_string(fields.size()) +
              " field(s) (put double quotes around a field that holds spaces or tabs)";
        return false;
    }
    if (fields.back().compare(0, 3, "@RG") != 0) {
        why = "the last field must be an @RG line";
        return false;
    }
    for (size_t i = 0; i + 1 < fields.size(); ++i) {
        if (fields[i].compare(0, 3, "@RG") == 0) {
            why = "only the last field may be an @RG line";
            return false;
        }
    }
    if (!resolve_reads_path(fields[0], dir, e.reads1, why)) return false;
    if (fields.size() == 3 && !resolve_reads_path(fields[1], dir, e.reads2, why)) return false;
    return parse_read_group(fields.back(), e, why);
}

int manifest_load(const char *path, std::vector<manifest_entry_t> &out, std::string &err)
{
    out.clear();
    err.clear();

    struct stat st;
    if (stat(path, &st) == 0 && S_ISDIR(st.st_mode)) {
        err = "is a directory";
        return -1;
    }
    FILE *fp = fopen(path, "r");
    if (fp == NULL) {
        err = std::string("cannot open: ") + strerror(errno);
        return -1;
    }

    const char *slash = strrchr(path, '/');
    const std::string dir = slash != NULL ? std::string(path, slash + 1) : std::string();

    std::map<std::string, int> line_of_id;
    char *buf = NULL;
    size_t cap = 0;
    ssize_t len;
    for (int line = 1; err.empty() && (len = getline(&buf, &cap, fp)) >= 0; ++line) {
        const std::string where = "line " + std::to_string(line) + ": ";
        if (strlen(buf) != (size_t)len) {
            err = where + "contains a NUL byte";
            break;
        }
        while (len > 0 && (buf[len - 1] == '\n' || buf[len - 1] == '\r')) buf[--len] = '\0';
        const char *s = buf;
        if (line == 1 && strncmp(s, "\xef\xbb\xbf", 3) == 0) s += 3; /* UTF-8 BOM */
        while (*s == ' ' || *s == '\t') ++s;
        if (*s == '\0' || *s == '#') continue;

        manifest_entry_t e;
        e.line = line;
        std::string why;
        if (!parse_line(s, dir, e, why)) {
            err = where + why;
            break;
        }
        const auto seen = line_of_id.insert(std::make_pair(e.rg_id, line));
        if (!seen.second) {
            err = where + "duplicate read group ID '" + e.rg_id + "' (first used on line " +
                  std::to_string(seen.first->second) + ")";
            break;
        }
        out.push_back(e);
    }
    if (err.empty() && ferror(fp)) err = std::string("read error: ") + strerror(errno);
    free(buf);
    fclose(fp);

    if (err.empty() && out.empty()) err = "lists no read groups";
    if (!err.empty()) {
        out.clear();
        return -1;
    }
    return 0;
}
