#!/usr/bin/env bash
# test/regression/mem_manifest_cli.sh
#
# End-to-end checks of `bwa-mem3 mem --manifest` on the committed synthetic
# reference (test/fixtures/mem_synth.fa).
#
# The contract under test: a manifest run writes, group after group, exactly the
# alignment records that a separate `mem -R <@RG> <reads>` run of each group
# writes with the same options, -t and -K. So every parity check compares the
# manifest run's records with the concatenation of those separate runs.
#
# The read groups differ on purpose: insert sizes near 250 with a few pairs near
# 600, inserts near 600, and single-end reads, with reads drawn from the
# reference's repeats as well, so a batch, an insert-size estimate or a read
# number carried from one group into the next changes records. A control check
# confirms it: the same pairs aligned as one input give different records.
#
# Checks:
#   parity   default options, under each SIMD tier the runner has; then, once,
#            another group order, several batches per group (-K), sliced
#            cohorts, -t 1, --fast, -I, --dedup-reads on, --legacy-reader, -C,
#            --meth, and with samtools --bam=0, --bam=6 and --meth --bam.
#   output   one header listing every @RG in manifest order, every record tagged
#            with its own group, one index load.
#   syntax   comments, blank lines, CRLF, a byte-order mark, a quoted path with a
#            space, absolute paths, paths relative to the manifest's directory
#            from another working directory.
#   errors   every rejected manifest or command line fails before the index load;
#            an -o naming an input leaves it intact; a later group that cannot be
#            read fails the run and leaves a BAM without its EOF block.
#
# Env: BWA_MEM3; MEM_MANIFEST_CLI_REQUIRE_TOOLS=1 fails (rather than skips) the
# BAM checks where samtools is missing.

set -euo pipefail

# shellcheck source=test/framework/mem_cli.sh
source "$(cd "$(dirname "${BASH_SOURCE[0]}")/../framework" && pwd)/mem_cli.sh"

mem_cli_init mem_manifest_cli
mem_cli_setup_synth

ref="$MEM_CLI_SYNTH"
work="$MEM_CLI_WORK"
data="$work/data"
mkdir -p "$data/lane 2" "$data/lane1"
tier="$(mem_cli_tiers | head -n 1)"
tab="$(printf '\t')"

# --- Reads ---------------------------------------------------------------------

# make_reads <seed> <n> <insert> <prefix> <out1> [out2]
#   n reads (or pairs, when out2 is given) of 100 bp sampled from the reference,
#   fragments of <insert> +- 15 bases; every 10th pair is an outlier 350 bases
#   longer, every 7th read carries substitutions, and every 5th name repeats the
#   previous read's sequence, so identical reads and tied hits occur.
make_reads() {
    awk -v seed="$1" -v n="$2" -v ins="$3" -v prefix="$4" -v out1="$5" -v out2="${6:-}" '
        function rnd(m) { seed = (seed * 1103 + 12345) % 1000003; return seed % m }
        function comp(b) { return b == "A" ? "T" : b == "C" ? "G" : b == "G" ? "C" : b == "T" ? "A" : "N" }
        function revcomp(s,    i, r) { r = ""; for (i = length(s); i >= 1; i--) r = r comp(substr(s, i, 1)); return r }
        function mutate(s,    k, p, b) {
            for (k = 0; k < 3; k++) {
                p = 1 + rnd(length(s))
                b = substr(s, p, 1)
                b = b == "A" ? "C" : b == "C" ? "G" : b == "G" ? "T" : "A"
                s = substr(s, 1, p - 1) b substr(s, p + 1)
            }
            return s
        }
        /^>/ { c++; next }
        { ref[c] = ref[c] toupper($0) }
        END {
            qual = sprintf("%100s", ""); gsub(/ /, "I", qual)
            for (i = 1; i <= n; i++) {
                if (i % 5 != 0 || i == 1) {
                    tlen = ins - 15 + rnd(31)
                    if (i % 10 == 0 || i % 10 == 1) tlen += 350
                    do { k = 1 + rnd(c) } while (length(ref[k]) <= tlen + 1)
                    p = 1 + rnd(length(ref[k]) - tlen)
                    s1 = substr(ref[k], p, 100)
                    s2 = revcomp(substr(ref[k], p + tlen - 100, 100))
                    if (i % 7 == 0) { s1 = mutate(s1); s2 = mutate(s2) }
                    if (out2 == "" && i % 2 == 0) s1 = revcomp(s1)
                }
                name = prefix "_" i
                printf "@%s BC:Z:%s\n%s\n+\n%s\n", name, prefix, s1, qual > out1
                if (out2 != "") printf "@%s BC:Z:%s\n%s\n+\n%s\n", name, prefix, s2, qual > out2
            }
        }' "$ref"
}

make_reads 11 120 250 a "$data/lane1/a_1.fq" "$data/lane1/a_2.fq"
make_reads 29 90 400 b "$data/b.fq"
make_reads 47 400 600 c "$data/lane 2/c_1.fq" "$data/lane 2/c_2.fq"
: > "$data/empty_1.fq"
: > "$data/empty_2.fq"
make_reads 71 61 300 e "$data/e.fq"
gzip -c "$data/e.fq" > "$data/e.fq.gz"
# f: read 1 inside block R (three exact copies in the reference), read 2 on
# unique sequence 600 bp downstream of the ctg2 copy. Which copy of read 1 a
# chain cap keeps depends on how far apart mates may be and count as concordant.
: > "$data/f_1.fq"
: > "$data/f_2.fq"
for i in 0 1 2 3 4 5 6 7 8 9; do
    s1="$(mem_cli_seq "$ref" ctg2 $((1101 + 7 * i)) 100)"
    s2="$(dna_revcomp "$(mem_cli_seq "$ref" ctg2 $((1601 + 7 * i)) 100)")"
    mem_cli_fq "f_$i" "$s1" >> "$data/f_1.fq"
    mem_cli_fq "f_$i" "$s2" >> "$data/f_2.fq"
done

# rg <name>: the @RG argument of group <name>, as written for -R.
rg() {
    printf '@RG\\tID:%s\\tSM:sample1\\tPL:ILLUMINA\\tLB:lib1\\tPU:%s' "$1" "$1"
}

# group_reads <name>: its read files, one per line.
group_reads() {
    case "$1" in
        a) printf '%s\n' "$data/lane1/a_1.fq" "$data/lane1/a_2.fq" ;;
        b) printf '%s\n' "$data/b.fq" ;;
        c) printf '%s\n' "$data/lane 2/c_1.fq" "$data/lane 2/c_2.fq" ;;
        d) printf '%s\n' "$data/empty_1.fq" "$data/empty_2.fq" ;;
        e) printf '%s\n' "$data/e.fq.gz" ;;
        f) printf '%s\n' "$data/f_1.fq" "$data/f_2.fq" ;;
    esac
}

# manifest_line <name>: the group's manifest line, paths relative to $data.
manifest_line() {
    local f
    while IFS= read -r f; do
        printf '"%s" ' "${f#"$data/"}"
    done < <(group_reads "$1")
    printf '"%s"\n' "$(rg "$1")"
}

# write_manifest <file> <name>...
write_manifest() {
    local out="$1" g
    shift
    for g in "$@"; do manifest_line "$g"; done > "$out"
}

main_manifest="$data/main.txt"
write_manifest "$main_manifest" a b c d e

records() { # <sam> <out>
    mem_cli_records "$1" > "$2"
}

# parity <label> <tier> "<names>" [mem options...]
#   One check: the manifest run of the groups <names> writes the records of the
#   separate -R runs, concatenated.
n_parity=0
parity() {
    local label="$1" t="$2" names="$3" g f
    shift 3
    n_parity=$((n_parity + 1))
    local dir="$work/parity$n_parity"
    mkdir -p "$dir"
    : > "$dir/separate.records"
    for g in $names; do
        local files=()
        while IFS= read -r f; do files+=("$f"); done < <(group_reads "$g")
        mem_cli_mem "$t" "$dir/$g.sam" "$@" -R "$(rg "$g")" "$ref" "${files[@]}"
        mem_cli_records "$dir/$g.sam" >> "$dir/separate.records"
    done
    # shellcheck disable=SC2086
    write_manifest "$data/parity$n_parity.txt" $names
    mem_cli_mem "$t" "$dir/manifest.sam" "$@" --manifest "$data/parity$n_parity.txt" "$ref"
    records "$dir/manifest.sam" "$dir/manifest.records"
    mem_cli_same_file "$label" "$dir/separate.records" "$dir/manifest.records"
}

# --- Parity ----------------------------------------------------------------------
while IFS= read -r t; do
    parity "default options, PE SE PE empty SE ($t)" "$t" "a b c d e" -t 4
done < <(mem_cli_tiers)
parity "single-end group first" "$tier" "b c a e" -t 4
parity "an empty group first" "$tier" "d a" -t 4
parity "an empty group last" "$tier" "b d" -t 4
parity "several batches per group (-K 3000)" "$tier" "a b c e" -t 4 -K 3000
BWA_MEM3_COHORT_SLICE_ALL=1 parity "sliced cohorts" "$tier" "a b c e" -t 4 -K 6000 \
    --cohort-ramp-first 500
parity "-t 1" "$tier" "a b c e" -t 1
parity "--fast" "$tier" "c a b e" -t 4 --fast -K 3000
parity "-I applies to every group" "$tier" "a b c" -t 4 -I 300,30
parity "--dedup-reads on" "$tier" "a b c" -t 4 --dedup-reads on -K 3000
# One batch per group, so f's only batch follows a's last: were a's insert-size
# estimate (inserts near 250) still in force, f's mates would not be concordant.
parity "a group's insert estimate does not cap the next group's chains" "$tier" "a f" \
    -t 4 --max-extend-chains 1 --extend-mate-concordant
parity "--legacy-reader" "$tier" "a b c d e" -t 4 --legacy-reader
parity "-C appends each read's comment" "$tier" "a b e" -t 4 -C

# Control: the checks above would see a group carried into the next.
cat "$data/lane1/a_1.fq" "$data/lane 2/c_1.fq" > "$work/joined_1.fq"
cat "$data/lane1/a_2.fq" "$data/lane 2/c_2.fq" > "$work/joined_2.fq"
mem_cli_mem "$tier" "$work/joined.sam" -t 4 "$ref" "$work/joined_1.fq" "$work/joined_2.fq"
write_manifest "$data/ac.txt" a c
mem_cli_mem "$tier" "$work/ac.sam" -t 4 --manifest "$data/ac.txt" "$ref"
same=same
cmp -s <(mem_cli_records "$work/joined.sam" | cut -f 1-11) \
    <(mem_cli_records "$work/ac.sam" | cut -f 1-11) || same=different
mem_cli_expect "control: the same pairs in one input align differently" different "$same"

# --- Output ------------------------------------------------------------------------
mem_cli_mem "$tier" "$work/main.sam" -t 4 -H '@CO\tkept' --manifest "$main_manifest" "$ref"
mem_cli_expect "the header lists every @RG once, in manifest order" "a b c d e " \
    "$(awk -F '\t' '$1 == "@RG" { sub("ID:", "", $2); printf "%s ", $2 }' "$work/main.sam")"
mem_cli_expect "the -H line is kept" 1 "$(grep -c "^@CO${tab}kept$" "$work/main.sam")"
# The awk condition's $0 and $1 are awk's, not the shell's.
# shellcheck disable=SC2016
mem_cli_expect "every record carries its own group's RG:Z" 0 \
    "$(mem_cli_count "$work/main.sam" 'index($0, "\tRG:Z:" substr($1, 1, 1)) == 0')"
mem_cli_expect "each group has records" "a b c e " \
    "$(mem_cli_records "$work/main.sam" | cut -c 1 | uniq | tr '\n' ' ')"
mem_cli_expect "the index is loaded once" 1 "$(grep -c '^\* Ref file:' "$work/main.sam.err")"
mem_cli_expect "each group is reported" 5 "$(grep -c 'read group [1-5]/5 ' "$work/main.sam.err")"
mem_cli_mem "$tier" "$work/o.stdout" -t 4 -o "$work/o.sam" --manifest "$main_manifest" "$ref"
mem_cli_mem "$tier" "$work/o2.sam" -t 4 --manifest "$main_manifest" "$ref"
mem_cli_same_file "-o writes the same output" "$work/o2.sam" "$work/o.sam"

# --- Syntax ------------------------------------------------------------------------
{
    printf '\xef\xbb\xbf# a comment after a byte-order mark\r\n\r\n   \t\n'
    printf '  lane1/a_1.fq\tlane1/a_2.fq "%s"  \r\n' "$(rg a)"
    printf '   # an indented comment\n'
    printf '%s\t"%s"' "$data/b.fq" "$(rg b)" # absolute, no final newline
} > "$data/syntax.txt"
(cd / && mem_cli_mem "$tier" "$work/syntax.sam" -t 4 --manifest "$data/syntax.txt" "$ref")
write_manifest "$data/ab.txt" a b
mem_cli_mem "$tier" "$work/ab.sam" -t 4 --manifest "$data/ab.txt" "$ref"
mem_cli_same_file "comments, CRLF, BOM, absolute and relative paths" "$work/ab.sam" "$work/syntax.sam"
(cd "$data" && mem_cli_mem "$tier" "$work/bare.sam" -t 4 --manifest ab.txt "$ref")
mem_cli_same_file "a manifest named without a directory" "$work/ab.sam" "$work/bare.sam"

# --- --meth ------------------------------------------------------------------------
# A copy of the reference with its own name: --meth needs its own index.
mkdir -p "$work/meth"
meth_ref="$work/meth/$(mem_cli_ref_name meth)"
cp "$ref" "$meth_ref"
mem_cli_index "$meth_ref" --meth
plain_ref="$ref"
ref="$meth_ref"
parity "--meth" "$tier" "a b c d e" -t 4 --meth -K 3000
ref="$plain_ref"

# --- BAM ---------------------------------------------------------------------------
# bam_parity <label> [mem options...]: the decoded BAM holds the SAM run's records.
bam_parity() {
    local label="$1"
    shift
    mem_cli_mem "$tier" "$work/bp.sam" -t 4 -K 3000 "$@" --manifest "$main_manifest" "$ref"
    mem_cli_mem "$tier" "$work/bp.bam" -t 4 -K 3000 "$@" "${bam_flag[@]}" \
        --manifest "$main_manifest" "$ref"
    if ! samtools quickcheck "$work/bp.bam" 2> "$work/bp.err" \
        || ! samtools view "$work/bp.bam" > "$work/bp.decoded" 2>> "$work/bp.err"; then
        : > "$work/bp.decoded" # mem_cli_same_file fails on an empty file
    fi
    records "$work/bp.sam" "$work/bp.records"
    mem_cli_same_file "$label" "$work/bp.records" "$work/bp.decoded"
}
if command -v samtools > /dev/null 2>&1; then
    bam_flag=(--bam=0)
    bam_parity "--bam=0 holds the SAM records"
    bam_flag=(--bam=6)
    bam_parity "--bam=6 holds the SAM records"
    ref="$meth_ref"
    bam_parity "--meth --bam=6 holds the --meth SAM records" --meth
    ref="$plain_ref"
elif [[ ${MEM_MANIFEST_CLI_REQUIRE_TOOLS:-0} == 1 ]]; then
    mem_cli_expect "BAM output" "samtools installed" \
        "samtools not found (MEM_MANIFEST_CLI_REQUIRE_TOOLS=1)"
else
    mem_cli_skip "BAM output" "samtools not installed"
fi

# --- Rejected before the index load ------------------------------------------------
# reject <label> <stderr-ERE> [mem args...]
reject() {
    local label="$1" pattern="$2"
    shift 2
    mem_cli_expect_fail "$label" "$pattern" "$tier" "$work/reject.sam" "$@"
    local loads=0
    loads="$(grep -c '^\* Ref file:' "$work/reject.sam.err")" || true
    mem_cli_expect "$label: before the index load" 0 "$loads"
}
# bad <label> <stderr-ERE> <manifest text, with printf escapes>
bad() {
    local label="$1" pattern="$2"
    printf '%b' "$3" > "$data/bad.txt"
    reject "$label" "$pattern" --manifest "$data/bad.txt" "$ref"
}
a1=lane1/a_1.fq
a2=lane1/a_2.fq
r='"@RG\\tID:x"'
bad "duplicate ID" 'line 2: duplicate read group ID .x. \(first used on line 1\)' \
    "$a1 $a2 $r\nb.fq $r\n"
bad "no @RG field" 'line 1: the last field must be an @RG line' "$a1 $a2\n"
bad "one field" 'line 1: expected <reads1>' "$r\n"
bad "four fields" 'got 4 field' "$a1 $a2 b.fq $r\n"
bad "@RG before the reads" 'only the last field may be an @RG' "$r $a1 $r\n"
bad "unterminated quote" 'unterminated double quote' "$a1 $a2 \"@RG\\\\tID:x\n"
bad "text after a quote" 'text directly after a closing' "\"$a1\"x $r\n"
bad "empty field" 'empty field' "\"\" $r\n"
bad "@RG without ID" 'invalid @RG line' "$a1 \"@RG\\\\tSM:s\"\n"
bad "empty ID" 'read group ID is empty' "$a1 \"@RG\\\\tID:\\\\tSM:s\"\n"
bad "line break escape" 'must not contain a line break' \
    "$a1 \"@RG\\\\tID:x\\\\n@RG\\\\tID:y\"\n"
bad "backslash in the ID" 'must not contain backslashes' \
    "$a1 \"@RG\\\\tID:x\\\\\\\\y\"\n"
bad "@RG not followed by a tab" 'must start with' "$a1 \"@RGx\\\\tID:x\"\n"
bad "stdin input" 'is not a file path' "- $r\n"
bad "command input" 'is not a file path' "\"<cat $a1\" $r\n"
bad "URL input" 'is not a file path' "http://host.invalid/a.fq $r\n"
bad "empty manifest" 'lists no read groups' "# nothing\n\n"
bad "missing read file" 'line 2: fail to open file .*missing\.fq' \
    "$a1 $r\nmissing.fq \"@RG\\\\tID:y\"\n"
bad "missing second file" 'line 1: fail to open file .*missing\.fq' "$a1 missing.fq $r\n"
bad "directory as input" 'fail to open file .*lane1' "lane1 $r\n"
printf 'a\0b\n' > "$data/nul.txt"
reject "NUL byte" 'contains a NUL byte' --manifest "$data/nul.txt" "$ref"
reject "missing manifest" 'cannot open' --manifest "$data/no_such.txt" "$ref"
reject "directory as manifest" 'is a directory' --manifest "$data" "$ref"
reject "-R with --manifest" '-R cannot be combined' -R "$(rg z)" --manifest "$main_manifest" "$ref"
reject "-p with --manifest" '-p cannot be combined' -p --manifest "$main_manifest" "$ref"
reject "reads on the command line" 'takes only <idxbase>' --manifest "$main_manifest" "$ref" "$data/b.fq"
reject "--manifest twice" 'only once' --manifest "$main_manifest" --manifest "$main_manifest" "$ref"
reject "--manifest from stdin" 'only once' --manifest - "$ref"
reject "an -H @RG with a manifest ID" 'line 3: read group ID .c. is also declared by an -H' \
    -H "$(rg c)" --manifest "$main_manifest" "$ref"
reject "no <idxbase>" 'Usage: bwa-mem3 mem' --manifest "$main_manifest"
cp "$data/lane1/a_2.fq" "$work/a_2.copy"
write_manifest "$data/ba.txt" b a
reject "-o naming a later group's reads" 'it is also the -o output' \
    -o "$data/lane1/a_2.fq" --manifest "$data/ba.txt" "$ref"
intact=changed
cmp -s "$data/lane1/a_2.fq" "$work/a_2.copy" && intact=intact
mem_cli_expect "that input is left intact" intact "$intact"
cp "$data/ba.txt" "$work/ba.copy"
reject "-o naming the manifest" 'is the manifest itself' -o "$data/ba.txt" --manifest "$data/ba.txt" "$ref"
intact=changed
cmp -s "$data/ba.txt" "$work/ba.copy" && intact=intact
mem_cli_expect "the manifest is left intact" intact "$intact"

# --- A later group that cannot be read ---------------------------------------------
printf 'BZh91AY&SY not a supported format\n' > "$data/bz.fq.bz2"
printf '@r1\nACGT\n+\nII\n' > "$data/malformed.fq"
printf '"%s" "%s" "%s"\nbz.fq.bz2 "%s"\n' "$a1" "$a2" "$(rg a)" "$(rg z)" > "$data/late.txt"
mem_cli_expect_fail "a later group in an unsupported format fails the run" \
    "line 2: cannot read the files of read group 'z'" \
    "$tier" "$work/late.sam" --manifest "$data/late.txt" "$ref"
if command -v samtools > /dev/null 2>&1; then
    mem_cli_mem_status "$tier" "$work/late.bam" --bam=6 --manifest "$data/late.txt" "$ref"
    complete=complete
    samtools quickcheck "$work/late.bam" 2> /dev/null || complete=incomplete
    mem_cli_expect "the BAM it leaves does not pass quickcheck" incomplete "$complete"
fi
printf '"%s" "%s" "%s"\nmalformed.fq "%s"\n' "$a1" "$a2" "$(rg a)" "$(rg z)" > "$data/late2.txt"
mem_cli_expect_fail "a malformed record in a later group fails the run" 'malformed FASTQ' \
    "$tier" "$work/late2.sam" --manifest "$data/late2.txt" "$ref"

if mem_cli_verdict; then echo "PASS: $MEM_CLI_VERDICT"; else
    echo "FAIL: $MEM_CLI_VERDICT"
    exit 1
fi
