#!/bin/bash
# Date: 2026-12-31
# Issue: realmarcin/MAK #40 (the scale of the null tables is half the interquartile range).
# Purpose: Run the tests of this issue against one Miner.R and one MAK jar. It makes the fixture files,
#          compiles the test classes and runs one stage, issue40_tests.py, which starts MakeNull,
#          InterPolateNulls, the smoothing in R, the miners, the scoring tools and MAKflow as child
#          processes. The helpers and the fixtures of the issue 11, 24 and 56 tests and
#          Issue54FastRun, which starts MinerFast, are read in place.
# Inputs:  $1 MAK_JAR   jar under test
#          $2 REFERENCE_JAR  a build of master before this change
#          $3 JRI_DIR   directory holding JRI.jar and the JRI native library (rJava/jri)
#          $4 WORK_DIR  new or empty directory outside any git checkout
#          $5 MINER_R   DataMining_R/Miner.R under test
#          $6 REFERENCE_MINER_R  DataMining_R/Miner.R of that master
#          $7 R_LIBS    R library holding the packages MAK loads (irr, fields, amap)
#          Environment: JAVA_HOME (optional; default: java on PATH), MAK_R_HOME overrides R_HOME.
#          Otherwise the macOS R framework or R RHOME is used. python3 on PATH.
# Outputs: under WORK_DIR: fixtures/ (generated fixture files), test-classes/, logs/ (full output of
#          the stage), half-iqr/ (one directory per run), SHA256SUMS over the logs and the runs.
#          A summary on standard output: one PASS or FAIL line per check, and OBSERVED lines
#          that say what the reference jar does in some of the cases.
#          Exit status: 0 all checks pass, 1 a check failed, 2 incomplete or inconsistent run;
#          64 or more for a usage or setup error in this script.
# Usage:   issue40_run_tests.sh MAK_JAR REFERENCE_JAR JRI_DIR WORK_DIR MINER_R REFERENCE_MINER_R R_LIBS > tests.log 2>&1
set -euo pipefail
trap 'echo "script error at line $LINENO" >&2; exit 70' ERR

if [ "$#" -ne 7 ]; then
    echo "usage: $0 MAK_JAR REFERENCE_JAR JRI_DIR WORK_DIR MINER_R REFERENCE_MINER_R R_LIBS" >&2
    exit 64
fi
HERE="$(cd "$(dirname "$0")" && pwd)"
FIXTURE11="$(cd "$HERE/../issue11_score_validation/fixture" && pwd)"
FIXTURE56="$(cd "$HERE/../issue56_scoring_tools/fixture" && pwd)"
FASTRUN="$(cd "$HERE/../issue54_outputs_report" && pwd)/Issue54FastRun.java"
MAK_JAR="$(cd "$(dirname "$1")" && pwd)/$(basename "$1")"
REFERENCE_JAR="$(cd "$(dirname "$2")" && pwd)/$(basename "$2")"
JRI_DIR="$(cd "$3" && pwd)"
mkdir -p "$4"
WORK_DIR="$(cd "$4" && pwd)"
[ -f "$5" ] || { echo "no Miner.R: $5" >&2; exit 65; }
[ -f "$6" ] || { echo "no Miner.R: $6" >&2; exit 65; }
MINER_R="$(cd "$(dirname "$5")" && pwd)/$(basename "$5")"
REFERENCE_MINER_R="$(cd "$(dirname "$6")" && pwd)/$(basename "$6")"
JAVA="$(command -v "${JAVA_HOME:+$JAVA_HOME/bin/}java")" || { echo "no java; set JAVA_HOME" >&2; exit 65; }
JAVAC="$(command -v "${JAVA_HOME:+$JAVA_HOME/bin/}javac")" || { echo "no javac; set JAVA_HOME" >&2; exit 65; }
command -v python3 >/dev/null || { echo "no python3 on PATH" >&2; exit 65; }

[ -f "$MAK_JAR" ] || { echo "no jar: $MAK_JAR" >&2; exit 65; }
[ -f "$REFERENCE_JAR" ] || { echo "no jar: $REFERENCE_JAR" >&2; exit 65; }
[ -f "$JRI_DIR/JRI.jar" ] || { echo "no JRI.jar in $JRI_DIR" >&2; exit 65; }
if git -C "$WORK_DIR" rev-parse --is-inside-work-tree >/dev/null 2>&1; then
    echo "WORK_DIR is inside a git checkout; build outputs must stay outside: $WORK_DIR" >&2
    exit 66
fi
if [ -n "$(ls -A "$WORK_DIR")" ]; then
    echo "WORK_DIR is not empty: $WORK_DIR" >&2
    exit 66
fi

unset CLASSPATH
R_HOME="${MAK_R_HOME:-${R_HOME:-}}"
if [ -z "$R_HOME" ]; then
    if [ -d /Library/Frameworks/R.framework/Resources ]; then
        R_HOME=/Library/Frameworks/R.framework/Resources
    else
        R_HOME="$(R RHOME)"
    fi
fi
[ -x "$R_HOME/bin/Rscript" ] || { echo "no Rscript under R_HOME: $R_HOME" >&2; exit 65; }
export R_HOME
export LD_LIBRARY_PATH="$R_HOME/lib${LD_LIBRARY_PATH:+:$LD_LIBRARY_PATH}"
[ -d "$7" ] || { echo "no R library: $7" >&2; exit 65; }
R_LIBS="$(cd "$7" && pwd)"
export R_LIBS

FIXTURES="$WORK_DIR/fixtures"
LOGS="$WORK_DIR/logs"
CLASSES="$WORK_DIR/test-classes"
NOSRC="$WORK_DIR/empty-sourcepath"
mkdir -p "$FIXTURES" "$LOGS" "$CLASSES" "$NOSRC" "$WORK_DIR/half-iqr"
HELPERS="$(cd "$HERE/../issue24_missing_calibration" && pwd)"
SOURCES=("$HERE/issue40_tests.py" "$HERE/Issue40Probe.java" "$HERE/issue40_scores.R" "$HERE/issue40_interactions.R" "$HELPERS/issue24_calibration_tests.py" "$HELPERS/Issue24Labels.java" "$HELPERS/Issue24Probe.java" "$HERE/../issue184_tf_label/Issue184Ends.java" "$HERE/../issue24_smoothing/check_smoothed_tables.py")
SHARED=("$FASTRUN" "$FIXTURE11/expr_main.txt" "$FIXTURE11/feat_main.txt" "$FIXTURE11/tf_map.txt" "$FIXTURE11/params_main.template.txt" "$FIXTURE11/make_fixture_rdata.R"
    "$FIXTURE56/blocks_pairs.txt" "$FIXTURE56/overlap_pairs.txt" "$FIXTURE56/blocks_trajectory.txt" "$FIXTURE56/blocks_two.txt" "$FIXTURE56/blocks_groups.txt" "$FIXTURE56/tree_levels.txt")

echo "== issue40_run_tests.sh =="
echo "date: $(date -u '+%Y-%m-%dT%H:%M:%SZ')"
echo "sha256 jar under test: $(shasum -a 256 "$MAK_JAR" | cut -d' ' -f1)  $(basename "$MAK_JAR")"
echo "sha256 reference jar: $(shasum -a 256 "$REFERENCE_JAR" | cut -d' ' -f1)  $(basename "$REFERENCE_JAR")"
echo "sha256 JRI.jar: $(shasum -a 256 "$JRI_DIR/JRI.jar" | cut -d' ' -f1)"
echo "sha256 Miner.R under test: $(shasum -a 256 "$MINER_R" | cut -d' ' -f1)"
echo "sha256 Miner.R of master: $(shasum -a 256 "$REFERENCE_MINER_R" | cut -d' ' -f1)"
for f in "${SOURCES[@]}"; do
    echo "sha256 test file: $(shasum -a 256 "$f" | cut -d' ' -f1)  ${f#"$(dirname "$HERE")"/}"
done
for f in "${SHARED[@]}"; do
    [ -f "$f" ] || { echo "no shared fixture file: $f" >&2; exit 65; }
    echo "sha256 shared fixture file: $(shasum -a 256 "$f" | cut -d' ' -f1)  $(basename "$f")"
done
"$JAVA" -version 2>&1
python3 --version
"$R_HOME/bin/Rscript" --version 2>&1

# Fixture files: the committed text matrix becomes the Rdata file at test time.
"$R_HOME/bin/Rscript" --vanilla "$FIXTURE11/make_fixture_rdata.R" "$FIXTURE11/expr_main.txt" "$FIXTURES" 2>&1

# The class path holds only the jar under test and JRI.jar, and the source path is an empty
# directory, so javac cannot compile shadow copies of MAK classes next to the tests.
"$JAVAC" -nowarn -implicit:none -sourcepath "$NOSRC" -cp "$MAK_JAR:$JRI_DIR/JRI.jar" -d "$CLASSES" \
    "$HERE/Issue40Probe.java" "$HERE/../issue184_tf_label/Issue184Ends.java" "$HELPERS/Issue24Labels.java" "$HELPERS/Issue24Probe.java" "$FASTRUN"
STRAY="$(cd "$CLASSES" && find . -type f ! -name 'Issue*.class')"
[ -z "$STRAY" ] || { echo "unexpected classes next to the tests: $STRAY" >&2; exit 67; }

# From here on the stage may fail its checks; the script decides the exit status itself.
trap - ERR
set +e
cd "$WORK_DIR"
incomplete=0
echo "== stage: half-iqr =="
ISSUE24_WORK="$WORK_DIR/half-iqr" ISSUE24_MINER="$MINER_R" ISSUE24_REF_MINER="$REFERENCE_MINER_R" \
    ISSUE24_JAR="$MAK_JAR" ISSUE24_REF_JAR="$REFERENCE_JAR" ISSUE24_JRI="$JRI_DIR" ISSUE24_JAVA="$JAVA" ISSUE24_CLASSES="$CLASSES" \
    ISSUE24_FIXTURES="$FIXTURES" ISSUE24_FIXTURE11="$FIXTURE11" ISSUE24_FIXTURE56="$FIXTURE56" PYTHONDONTWRITEBYTECODE=1 \
    python3 "$HERE/issue40_tests.py" > "$LOGS/half-iqr.log" 2> "$LOGS/half-iqr.stderr" < /dev/null
stage_rc=$?
grep -E '^(PASS |FAIL |OBSERVED |== )' "$LOGS/half-iqr.log"
p="$(grep -c '^PASS ' "$LOGS/half-iqr.log")"
f="$(grep -c '^FAIL ' "$LOGS/half-iqr.log")"
s="$(grep -c "^ISSUE40 HALF IQR TOTAL pass=$p fail=$f\$" "$LOGS/half-iqr.log")"
expect=0
[ "$f" -gt 0 ] && expect=1
echo "stage half-iqr: pass=$p fail=$f exit=$stage_rc"
if [ "$s" -ne 1 ] || [ "$stage_rc" -ne "$expect" ] || [ "$((p + f))" -eq 0 ]; then
    echo "stage half-iqr is incomplete or inconsistent (exit $stage_rc); see logs/half-iqr.log and logs/half-iqr.stderr"
    incomplete=1
fi
echo "ISSUE40 HALF IQR TOTAL pass=$p fail=$f"

# The manifest. The files to list are found first; then every hash must succeed, the manifest
# must name exactly those files in that order, and every entry must verify.
manifest_ok=1
{ find logs -type f && find half-iqr -type f; } > manifest-files.unsorted 2> /dev/null || manifest_ok=0
LC_ALL=C sort manifest-files.unsorted > manifest-files.txt || manifest_ok=0
rm -f manifest-files.unsorted
: > SHA256SUMS || manifest_ok=0
while IFS= read -r file; do
    shasum -a 256 "$file" >> SHA256SUMS || manifest_ok=0
done < manifest-files.txt
expected_files="$(wc -l < manifest-files.txt | tr -d ' ')"
listed="$(wc -l < SHA256SUMS | tr -d ' ')"
# shasum writes 64 hex digits, two spaces, then the name
cut -c67- SHA256SUMS | cmp -s - manifest-files.txt || manifest_ok=0
shasum -a 256 -c SHA256SUMS > /dev/null 2>&1 || manifest_ok=0
[ "$expected_files" -ge 3 ] && [ "$listed" -eq "$expected_files" ] || manifest_ok=0
echo "wrote SHA256SUMS ($listed of $expected_files files)"
rc=0
[ "$f" -gt 0 ] && rc=1
[ "$incomplete" -ne 0 ] && rc=2
# a run whose manifest is incomplete, or does not verify, is not complete
if [ "$manifest_ok" -ne 1 ]; then
    echo "the manifest SHA256SUMS is missing, incomplete or does not verify"
    rc=2
fi
echo "tests exit status: $rc"
exit "$rc"
