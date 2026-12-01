#ifndef BWAMEM3_MANIFEST_H
#define BWAMEM3_MANIFEST_H

#include <string>
#include <vector>

/* `mem --manifest`: a text file that lists one read group per line, as
 *
 *     <reads1> <reads2> "<@RG line>"      paired-end
 *     <reads>  "<@RG line>"               single-end
 *
 * Spaces or tabs separate the fields. A field in double quotes may hold either;
 * nothing is special inside the quotes, so the @RG line is written as it is
 * for -R (a literal "\t" between tags). Blank lines and lines starting with
 * '#' are skipped. Relative read paths are relative to the manifest's
 * directory. */
struct manifest_entry_t {
    std::string reads1;
    std::string reads2;     /* empty: single-end */
    std::string rg_arg;     /* what bwa_set_rg returns; append it to the header
                             * text with bwa_insert_header, as for -R */
    std::string rg_record;  /* the @RG header record that appending yields */
    std::string rg_id;      /* its ID: the RG:Z value of this group's records */
    int         line;       /* 1-based line number in the manifest */
};

/* Read the manifest at `path` into `out`, in file order. Returns 0, or -1 with
 * the reason in `err` (naming the line where one applies) and `out` empty.
 *
 * Checks the syntax, each @RG line, that no two lines share a read group ID,
 * and that every read input is a file path (not "-", "<cmd" or a URL). It does
 * not look at the read files themselves. Leaves bwa_rg_id as it found it; not
 * thread-safe, since it borrows that global to validate each @RG line. */
int manifest_load(const char *path, std::vector<manifest_entry_t> &out, std::string &err);

#endif /* BWAMEM3_MANIFEST_H */
