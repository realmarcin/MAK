#!/bin/bash
# Date: 2026-12-31
# Issue: realmarcin/MAK #9, #30, #66, #67, #69 and #72 (the directions, the mask, the limits and the end of
#        a search).
# Purpose: Run the search tests against one Miner.R and one MAK jar, so that the same tests can be run
#          against a build of master and against every step of the change. It compiles Issue9Run and runs
#          issue9_search_tests.py, which starts Miner and MinerFast as child processes on small tables of
#          scores.
# Inputs:  $1 MAK_JAR   jar under test
#          $2 JRI_DIR   directory holding JRI.jar and the JRI native library (rJava/jri)
#          $3 WORK_DIR  new or empty directory outside any git checkout
#          $4 MINER_R   DataMining_R/Miner.R under test
#          $5 R_LIBS    R library holding the packages MAK loads (irr, fields, amap)
#          Environment: JAVA_HOME (optional; default: java on PATH), MAK_R_HOME overrides R_HOME.
#          Otherwise the macOS R framework or R RHOME is used. python3 on PATH. ISSUE9_JOBS (default 6) runs
#          at a time.
# Outputs: under WORK_DIR: test-classes/, logs/ (full output of the tests), search/ (one directory per run),
#          SHA256SUMS over the logs and the runs. A summary on standard output: one PASS or FAIL line per
#          check, with the step of the change and the issue it belongs to.
#          Exit status: 0 all checks pass, 1 a check failed, 2 incomplete or inconsistent run;
#          64 or more for a usage or setup error in this script.
# Usage:   issue9_run_tests.sh MAK_JAR JRI_DIR WORK_DIR MINER_R R_LIBS > tests.log 2>&1
set -euo pipefail
trap 'echo "script error at line $LINENO" >&2; exit 70' ERR

if [ "$#" -ne 5 ]; then
    echo "usage: $0 MAK_JAR JRI_DIR WORK_DIR MINER_R R_LIBS" >&2
    exit 64
fi
HERE="$(cd "$(dirname "$0")" && pwd)"
FIXTURE11="$(cd "$HERE/../issue11_score_validation/fixture" && pwd)"
MAK_JAR="$(cd "$(dirname "$1")" && pwd)/$(basename "$1")"
JRI_DIR="$(cd "$2" && pwd)"
mkdir -p "$3"
WORK_DIR="$(cd "$3" && pwd)"
[ -f "$4" ] || { echo "no Miner.R: $4" >&2; exit 65; }
MINER_R="$(cd "$(dirname "$4")" && pwd)/$(basename "$4")"
JAVA="$(command -v "${JAVA_HOME:+$JAVA_HOME/bin/}java")" || { echo "no java; set JAVA_HOME" >&2; exit 65; }
JAVAC="$(command -v "${JAVA_HOME:+$JAVA_HOME/bin/}javac")" || { echo "no javac; set JAVA_HOME" >&2; exit 65; }
command -v python3 >/dev/null || { echo "no python3 on PATH" >&2; exit 65; }

[ -f "$MAK_JAR" ] || { echo "no jar: $MAK_JAR" >&2; exit 65; }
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
[ -d "$5" ] || { echo "no R library: $5" >&2; exit 65; }
R_LIBS="$(cd "$5" && pwd)"
export R_LIBS

LOGS="$WORK_DIR/logs"
CLASSES="$WORK_DIR/test-classes"
NOSRC="$WORK_DIR/empty-sourcepath"
mkdir -p "$LOGS" "$CLASSES" "$NOSRC" "$WORK_DIR/search"
SOURCES=("$HERE/issue9_search_tests.py" "$HERE/issue9_harness.py" "$HERE/issue9_scores.R" "$HERE/Issue9Run.java" "$FIXTURE11/make_fixture_rdata.R")

echo "== issue9_run_tests.sh =="
echo "date: $(date -u '+%Y-%m-%dT%H:%M:%SZ')"
echo "sha256 jar under test: $(shasum -a 256 "$MAK_JAR" | cut -d' ' -f1)  $(basename "$MAK_JAR")"
echo "sha256 JRI.jar: $(shasum -a 256 "$JRI_DIR/JRI.jar" | cut -d' ' -f1)"
echo "sha256 Miner.R under test: $(shasum -a 256 "$MINER_R" | cut -d' ' -f1)"
for f in "${SOURCES[@]}"; do
    echo "sha256 test file: $(shasum -a 256 "$f" | cut -d' ' -f1)  ${f#"$(dirname "$HERE")"/}"
done
"$JAVA" -version 2>&1
python3 --version
"$R_HOME/bin/Rscript" --version 2>&1


# The class path holds only the jar under test and JRI.jar, and the source path is an empty
# directory, so javac cannot compile shadow copies of MAK classes next to the tests.
"$JAVAC" -nowarn -implicit:none -sourcepath "$NOSRC" -cp "$MAK_JAR:$JRI_DIR/JRI.jar" -d "$CLASSES" \
    "$HERE/Issue9Run.java"
STRAY="$(cd "$CLASSES" && find . -type f ! -name 'Issue*.class')"
[ -z "$STRAY" ] || { echo "unexpected classes next to the tests: $STRAY" >&2; exit 67; }

# From here on the stage may fail its checks; the script decides the exit status itself.
trap - ERR
set +e
cd "$WORK_DIR"
incomplete=0
echo "== stage: search =="
ISSUE9_WORK="$WORK_DIR/search" ISSUE9_MINER="$MINER_R" ISSUE9_JAR="$MAK_JAR" ISSUE9_JRI="$JRI_DIR" ISSUE9_JAVA="$JAVA" \
    ISSUE9_CLASSES="$CLASSES" ISSUE9_RSCRIPT="$R_HOME/bin/Rscript" ISSUE9_RDATA="$FIXTURE11/make_fixture_rdata.R" PYTHONDONTWRITEBYTECODE=1 \
    python3 "$HERE/issue9_search_tests.py" > "$LOGS/search.log" 2> "$LOGS/search.stderr" < /dev/null
stage_rc=$?
grep -E '^(PASS |FAIL |OBSERVED |== )' "$LOGS/search.log"
p="$(grep -c '^PASS ' "$LOGS/search.log")"
f="$(grep -c '^FAIL ' "$LOGS/search.log")"
s="$(grep -c "^ISSUE9 SEARCH TOTAL pass=$p fail=$f\$" "$LOGS/search.log")"
expect=0
[ "$f" -gt 0 ] && expect=1
echo "stage search: pass=$p fail=$f exit=$stage_rc"
if [ "$s" -ne 1 ] || [ "$stage_rc" -ne "$expect" ] || [ "$((p + f))" -eq 0 ]; then
    echo "stage search is incomplete or inconsistent (exit $stage_rc); see logs/search.log and logs/search.stderr"
    incomplete=1
fi
echo "ISSUE9 SEARCH TOTAL pass=$p fail=$f"

# The manifest. The files to list are found first; then every hash must succeed, the manifest
# must name exactly those files in that order, and every entry must verify.
manifest_ok=1
{ find logs -type f && find search -type f; } > manifest-files.unsorted 2> /dev/null || manifest_ok=0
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
