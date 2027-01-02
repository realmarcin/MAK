#!/bin/bash
# Date: 2026-12-30
# Issue: realmarcin/MAK #24 (first part: every null table is smoothed by itself, and the smoothing
#        stops at one that it cannot smooth) and #163 (level 5 of MAKflow leaves the smoothed tables
#        of an earlier run beside the new ones).
# Purpose: Run the tests of these issues against one Miner.R and one MAK jar, so the same tests can
#          be run against a baseline build and a candidate build. It makes the fixture files and
#          runs one stage: issue24_tests.py, which starts R, MakeNull, MAKflow and
#          check_smoothed_tables.py as child processes. The null tasks are made by the reference
#          jar, a build of master. Of the smoothed tables that master's Miner.R makes from clean tables
#          only the vectors must not change: issues 219 and 221 changed the fit over both sizes. Only the synthetic fixture of the issue 11 tests is used,
#          read in place.
# Inputs:  $1 MAK_JAR   jar under test
#          $2 REFERENCE_JAR  a build of master
#          $3 JRI_DIR   directory holding JRI.jar and the JRI native library (rJava/jri)
#          $4 WORK_DIR  new or empty directory outside any git checkout
#          $5 MINER_R   DataMining_R/Miner.R under test
#          $6 REFERENCE_MINER_R  DataMining_R/Miner.R of master
#          $7 R_LIBS    R library holding the packages MAK loads (irr, fields, amap)
#          Environment: JAVA_HOME (optional; default: java on PATH), MAK_R_HOME overrides R_HOME.
#          Otherwise the macOS R framework or R RHOME is used. python3 on PATH.
# Outputs: under WORK_DIR: fixtures/ (generated fixture files), logs/ (full output of the stage),
#          smoothing/ (one directory per case), SHA256SUMS over the logs and the runs.
#          A summary on standard output: one PASS or FAIL line per check, and OBSERVED lines
#          that say what this jar and this Miner.R do in each case.
#          Exit status: 0 all checks pass, 1 a check failed, 2 incomplete or inconsistent run;
#          64 or more for a usage or setup error in this script.
# Usage:   issue24_run_tests.sh MAK_JAR REFERENCE_JAR JRI_DIR WORK_DIR MINER_R REFERENCE_MINER_R R_LIBS > tests.log 2>&1
set -euo pipefail
trap 'echo "script error at line $LINENO" >&2; exit 70' ERR

if [ "$#" -ne 7 ]; then
    echo "usage: $0 MAK_JAR REFERENCE_JAR JRI_DIR WORK_DIR MINER_R REFERENCE_MINER_R R_LIBS" >&2
    exit 64
fi
HERE="$(cd "$(dirname "$0")" && pwd)"
FIXTURE11="$(cd "$HERE/../issue11_score_validation/fixture" && pwd)"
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
mkdir -p "$FIXTURES" "$LOGS"
SOURCES=("$HERE/issue24_tests.py" "$HERE/check_smoothed_tables.py")
SHARED=("$FIXTURE11/expr_main.txt" "$FIXTURE11/feat_main.txt" "$FIXTURE11/make_fixture_rdata.R")

echo "== issue24_run_tests.sh =="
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
"$R_HOME/bin/Rscript" --vanilla -e 'cat("fields", as.character(packageVersion("fields")), "\n")' 2>&1

# Fixture files: the committed text matrix becomes the Rdata file at test time.
"$R_HOME/bin/Rscript" --vanilla "$FIXTURE11/make_fixture_rdata.R" "$FIXTURE11/expr_main.txt" "$FIXTURES" 2>&1

# From here on the stage may fail its checks; the script decides the exit status itself.
trap - ERR
set +e
cd "$WORK_DIR"
incomplete=0
echo "== stage: smoothing =="
ISSUE24_WORK="$WORK_DIR/smoothing" ISSUE24_MINER="$MINER_R" ISSUE24_REF_MINER="$REFERENCE_MINER_R" \
    ISSUE24_JAR="$MAK_JAR" ISSUE24_REF_JAR="$REFERENCE_JAR" ISSUE24_JRI="$JRI_DIR" ISSUE24_JAVA_BIN="$(dirname "$JAVA")" \
    ISSUE24_R="$R_HOME/bin/R" ISSUE24_FIXTURES="$FIXTURES" ISSUE24_FIXTURE11="$FIXTURE11" PYTHONDONTWRITEBYTECODE=1 \
    python3 "$HERE/issue24_tests.py" > "$LOGS/smoothing.log" 2> "$LOGS/smoothing.stderr" < /dev/null
stage_rc=$?
grep -E '^(PASS |FAIL |OBSERVED |== )' "$LOGS/smoothing.log"
p="$(grep -c '^PASS ' "$LOGS/smoothing.log")"
f="$(grep -c '^FAIL ' "$LOGS/smoothing.log")"
s="$(grep -c "^ISSUE24 TOTAL pass=$p fail=$f\$" "$LOGS/smoothing.log")"
expect=0
[ "$f" -gt 0 ] && expect=1
echo "stage smoothing: pass=$p fail=$f exit=$stage_rc"
if [ "$s" -ne 1 ] || [ "$stage_rc" -ne "$expect" ] || [ "$((p + f))" -eq 0 ]; then
    echo "stage smoothing is incomplete or inconsistent (exit $stage_rc); see logs/smoothing.log and logs/smoothing.stderr"
    incomplete=1
fi
echo "ISSUE24 TOTAL pass=$p fail=$f"

# The manifest. The files to list are found first; then every hash must succeed, the manifest
# must name exactly those files in that order, and every entry must verify.
manifest_ok=1
{ find logs -type f && find smoothing -type f; } > manifest-files.unsorted 2> /dev/null || manifest_ok=0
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
