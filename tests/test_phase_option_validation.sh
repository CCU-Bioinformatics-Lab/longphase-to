#!/usr/bin/env bash
# Check that MethylXGB tuning options are range-checked only when --methyl-xgb
# is given, and the PURPLE default and its options. Uses a header-only VCF, a one-contig reference and an empty BAM, so
# no data is needed. An invocation counts as "accepted" when phase gets past
# option parsing and prints its parameter summary, and as "rejected" when it
# stops at option parsing with a nonzero exit status. The later exit status of
# an accepted run is not checked: these inputs contain no reads.
# Usage: tests/test_phase_option_validation.sh   (after `make`; LONGPHASE overrides the binary)
set -uo pipefail

root="$(cd "$(dirname "$0")/.." && pwd)"
bin="${LONGPHASE:-$root/longphase-to}"
work="$(mktemp -d)"
trap 'rm -rf "$work"' EXIT

printf '##fileformat=VCFv4.2\n##contig=<ID=chr1,length=10>\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n' > "$work/in.vcf"
printf '>chr1\nACGTACGTAC\n' > "$work/ref.fa"
: > "$work/in.bam"

accepted_marker="--- File Parameter ---"
ignored="ignored because --methyl-xgb is not set"
fail=0

# check <accepted|rejected> <pattern> <present|absent> [phase options...]
check() {
    local want="$1" pattern="$2" presence="$3"
    shift 3
    local err status
    err="$(cd "$work" && timeout 60 "$bin" phase -s in.vcf -r ref.fa -b in.bam \
        -c clairs_to_ss -o out "$@" 2>&1 >/dev/null)"
    status=$?
    if [ "$want" = accepted ]; then
        if ! grep -qF -- "$accepted_marker" <<<"$err"; then
            echo "FAIL: expected options accepted for: phase $*"
            fail=1
        fi
    else
        if [ "$status" -eq 0 ] || grep -qF -- "$accepted_marker" <<<"$err"; then
            echo "FAIL: expected options rejected (status $status) for: phase $*"
            fail=1
        fi
    fi
    if grep -qF -- "$pattern" <<<"$err"; then
        [ "$presence" = present ] && return 0
    else
        [ "$presence" = absent ] && return 0
    fi
    echo "FAIL: expected '$pattern' $presence for: phase $*"
    fail=1
}

# MethylXGB off: out-of-range tuning values are accepted and reported as ignored.
check accepted "$ignored" present --methyl-window=0
check accepted "$ignored" present --methyl-xgb-snv-threshold=2
check accepted "$ignored" present --methyl-xgb-indel-threshold=-1
check accepted "$ignored" present --meth-low=0.9 --meth-high=0.1
check accepted "$ignored" present --disable-methyl-xgb --methyl-window=0

# MethylXGB off, no tuning option given: no warning.
check accepted "$ignored" absent

# Malformed values are still input errors, without the ignored warning.
check rejected "invalid methyl-window" present --methyl-window=abc
check rejected "$ignored" absent --methyl-window=abc

# MethylXGB on: out-of-range values are errors.
check rejected "invalid methyl-window" present --methyl-xgb --methyl-window=0
check rejected "invalid methyl-xgb-snv-threshold" present --methyl-xgb --methyl-xgb-snv-threshold=2
check rejected "invalid methyl-xgb-indel-threshold" present --methyl-xgb --methyl-xgb-indel-threshold=-1
check rejected "invalid methyl thresholds" present --methyl-xgb --meth-low=0.9 --meth-high=0.1
check rejected "$ignored" absent --methyl-xgb --methyl-window=0

# PURPLE runs by default from the bundled resource files and needs no extra option. PURPLE options
# with --disable-purple are accepted with a warning; a --hmf-resource-dir without the files and a
# half-given AMBER pair are errors.
purple_ignored="the PURPLE options are ignored"
check accepted "$purple_ignored" absent
check accepted "$purple_ignored" absent --purple-output-dir=op
check accepted "$purple_ignored" present --disable-purple --purple-output-dir=op
check accepted "$purple_ignored" present --disable-purple --purple-sample=S
check accepted "HMF resource file" absent --disable-purple --hmf-resource-dir="$work"
check rejected "HMF resource file" present --hmf-resource-dir="$work"
check rejected "--amber-loci and --amber-excluded-bed must be given together" present --amber-loci=in.vcf

# --purity skips PURPLE unless --purple-output-dir asks for its output files.
check accepted "AMBER prescan" present
check accepted "AMBER prescan" absent --purity=0.5
check accepted "AMBER prescan" present --purity=0.5 --purple-output-dir=op
# The same holds when the AMBER/COBALT files are given explicitly instead of from resources/.
res="$root/resources"
explicit=(--amber-loci="$res/AmberGermlineSites.38.tsv.gz" --amber-excluded-bed="$res/tumorOnlyExcludedSnp.38.bed"
    --cobalt-gc-profile="$res/GC_profile.1000bp.38.cnp.gz" --cobalt-excluded-regions="$res/excluded_regions.38.tsv")
check accepted "$purple_ignored" absent "${explicit[@]}" --purple-sample=S
check accepted "$purple_ignored" present "${explicit[@]}" --purple-sample=S --purity=0.5
check accepted "$purple_ignored" absent "${explicit[@]}" --purple-sample=S --purity=0.5 --purple-output-dir=op

# A malformed AMBER loci file (a row with too few fields) makes the AMBER prescan fail with a warning,
# and phase continues with the built-in estimate instead of crashing.
zcat "$res/AmberGermlineSites.38.tsv.gz" | head -1 > "$work/loci.tsv"
printf 'chr1\n' >> "$work/loci.tsv"
check accepted "AMBER prescan failed: amber sites file has a row with 1 fields" present \
    --amber-loci=loci.tsv --amber-excluded-bed="$res/tumorOnlyExcludedSnp.38.bed" \
    --cobalt-gc-profile="$res/GC_profile.1000bp.38.cnp.gz" --cobalt-excluded-regions="$res/excluded_regions.38.tsv"

# Several BAM files are pooled for AMBER/COBALT only when their chromosome dictionaries match;
# otherwise PURPLE falls back to the built-in estimate before the AMBER prescan.
printf '@HD\tVN:1.6\n@SQ\tSN:chr1\tLN:248956422\n@SQ\tSN:chr2\tLN:242193529\n' > "$work/a.sam"
printf '@HD\tVN:1.6\n@SQ\tSN:chr1\tLN:248956422\n' > "$work/b.sam"
cp "$work/a.sam" "$work/c.sam"
for pair in "b.sam differ" "c.sam same"; do
    set -- $pair
    err="$(cd "$work" && timeout 120 "$bin" phase -s in.vcf -r ref.fa -b a.sam -b "$1" -c clairs_to_ss -o out 2>&1 >/dev/null)"
    if [ "$2" = differ ]; then
        grep -qF "differ from those of a.sam" <<<"$err" && ! grep -qF "AMBER prescan" <<<"$err" \
            || { echo "FAIL: expected the BAM dictionary fallback for -b a.sam -b $1"; fail=1; }
    else
        ! grep -qF "differ from those of" <<<"$err" && grep -qF "AMBER prescan" <<<"$err" \
            || { echo "FAIL: expected AMBER to run for -b a.sam -b $1"; fail=1; }
    fi
done

if [ "$fail" -ne 0 ]; then
    exit 1
fi
echo "PASS: phase option validation"
