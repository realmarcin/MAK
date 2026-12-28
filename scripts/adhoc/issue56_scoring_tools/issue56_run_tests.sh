#!/bin/bash
# Date: 2026-12-26, extended 2026-12-27
# Issue: realmarcin/MAK #56 (the scoring and merge tools must end when a score fails), and
#        the review findings #90 and #91.
# Purpose: Run the issue 56 tests against one MAK jar with real JRI, so the same tests can be
#          run against the shipped jar, a baseline build and a candidate build. It makes the
#          fixture files, compiles the test sources against the jar, and runs one stage: the
#          child-process runs of the seven tools that call ComputeCrit.compute outside the
#          miners, each once valid and once with a failing score, and the direct calls of
#          the method that ends a tool (Issue56ToolRuns, with its three helper classes). Only the
#          synthetic fixture is used. The expression matrix, the parameter template and the R
#          methods file that injects the failure are those of the issue 11 tests.
#          To show that a valid run is unchanged between two jars, run this script on both and
#          compare the two tool-runs/valid-outputs directories byte for byte (diff -r).
# Inputs:  $1 MAK_JAR   jar under test
#          $2 JRI_DIR   directory holding JRI.jar and the JRI native library (rJava/jri)
#          $3 WORK_DIR  new or empty directory outside any git checkout
#          $4 MINER_R   path of the real DataMining_R/Miner.R
#          $5 R_LIBS    optional R library holding the packages MAK loads (irr, fields, amap)
#          Environment: JAVA_HOME (optional; default: java and javac on PATH),
#          MAK_R_HOME overrides R_HOME. Otherwise the macOS R framework or R RHOME is used.
# Outputs: under WORK_DIR: fixtures/ (generated fixture files), test-classes/ (compiled tests
#          only), logs/ (full output of the stage), tool-runs/ (one directory per run, and
#          valid-outputs/ with the result files of each valid run), SHA256SUMS over the logs
#          and results. A summary on standard output, one PASS or FAIL line per check.
#          Exit status: 0 all checks pass, 1 a check failed, 2 incomplete or inconsistent run;
#          64 or more for a usage, setup or compile error in this script.
# Usage:   issue56_run_tests.sh MAK_JAR JRI_DIR WORK_DIR MINER_R [R_LIBS] > tests.log 2>&1
set -euo pipefail
trap 'echo "script error at line $LINENO" >&2; exit 70' ERR

if [ "$#" -lt 4 ] || [ "$#" -gt 5 ]; then
    echo "usage: $0 MAK_JAR JRI_DIR WORK_DIR MINER_R [R_LIBS]" >&2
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
JAVA_BIN="${JAVA_HOME:+$JAVA_HOME/bin/}"
command -v "${JAVA_BIN}javac" >/dev/null || { echo "no javac at ${JAVA_BIN}javac; set JAVA_HOME to a JDK" >&2; exit 65; }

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
if [ "$#" -eq 5 ]; then
    [ -d "$5" ] || { echo "no R library: $5" >&2; exit 65; }
    R_LIBS="$(cd "$5" && pwd)"
    export R_LIBS
fi

FIXTURES="$WORK_DIR/fixtures"
CLASSES="$WORK_DIR/test-classes"
NOSRC="$WORK_DIR/empty-sourcepath"
LOGS="$WORK_DIR/logs"
mkdir -p "$FIXTURES" "$CLASSES" "$NOSRC" "$LOGS"
SOURCES=("$HERE/Issue56Launch.java" "$HERE/Issue56EvaluateProbe.java" "$HERE/Issue56HelperProbe.java" "$HERE/Issue56ToolRuns.java")
SHARED=("$FIXTURE11/expr_main.txt" "$FIXTURE11/make_fixture_rdata.R" "$FIXTURE11/params_main.template.txt" "$FIXTURE11/inject_miner.R")

echo "== issue56_run_tests.sh =="
echo "date: $(date -u '+%Y-%m-%dT%H:%M:%SZ')"
echo "sha256 jar under test: $(shasum -a 256 "$MAK_JAR" | cut -d' ' -f1)  $(basename "$MAK_JAR")"
echo "sha256 JRI.jar: $(shasum -a 256 "$JRI_DIR/JRI.jar" | cut -d' ' -f1)"
echo "sha256 Miner.R: $(shasum -a 256 "$MINER_R" | cut -d' ' -f1)"
for f in "${SOURCES[@]}" "$HERE"/fixture/*; do
    echo "sha256 test file: $(shasum -a 256 "$f" | cut -d' ' -f1)  ${f#"$HERE"/}"
done
for f in "${SHARED[@]}"; do
    [ -f "$f" ] || { echo "no issue 11 fixture file: $f" >&2; exit 65; }
    echo "sha256 issue 11 fixture file: $(shasum -a 256 "$f" | cut -d' ' -f1)  $(basename "$f")"
done
"${JAVA_BIN}javac" -version 2>&1
"$R_HOME/bin/Rscript" --version 2>&1

# Fixture files: the committed text matrix becomes Rdata and label files at test time.
"$R_HOME/bin/Rscript" --vanilla "$FIXTURE11/make_fixture_rdata.R" "$FIXTURE11/expr_main.txt" "$FIXTURES" 2>&1

# The class path holds only the jar under test and JRI.jar, and the source path is an empty
# directory, so javac cannot pick up MAK sources and compile shadow copies next to the tests.
"${JAVA_BIN}javac" -nowarn -implicit:none -sourcepath "$NOSRC" \
    -cp "$MAK_JAR:$JRI_DIR/JRI.jar" -d "$CLASSES" "${SOURCES[@]}"
STRAY="$(cd "$CLASSES" && find . -type f ! -name 'Issue56*.class')"
if [ -n "$STRAY" ]; then
    echo "unexpected classes next to the tests (class shadowing risk):" >&2
    echo "$STRAY" >&2
    exit 67
fi
echo "test classes: $(cd "$CLASSES" && find . -type f | LC_ALL=C sort | tr '\n' ' ')"

# From here on the stage may fail its checks; the script decides the exit status itself.
trap - ERR
set +e
cd "$WORK_DIR"
incomplete=0
echo "== stage: tool-runs =="
"${JAVA_BIN}java" \
    -Dissue56.jar="$MAK_JAR" -Dissue56.jriDir="$JRI_DIR" -Dissue56.work="$WORK_DIR/tool-runs" \
    -Dissue56.fixtures="$FIXTURES" -Dissue56.testDir="$HERE" -Dissue56.fixture11="$FIXTURE11" \
    -Dissue56.minerR="$MINER_R" -Dissue56.classes="$CLASSES" \
    -cp "$CLASSES" Issue56ToolRuns > "$LOGS/tool-runs.log" 2> "$LOGS/tool-runs.stderr" < /dev/null
stage_rc=$?
grep -E '^(PASS |FAIL |INFO |RUN |== |ISSUE56 .* (SUMMARY|ERROR))' "$LOGS/tool-runs.log"
p="$(grep -c '^PASS ' "$LOGS/tool-runs.log")"
f="$(grep -c '^FAIL ' "$LOGS/tool-runs.log")"
s="$(grep -c "^ISSUE56 TOOL RUNS SUMMARY pass=$p fail=$f\$" "$LOGS/tool-runs.log")"
expect=0
[ "$f" -gt 0 ] && expect=1
echo "stage tool-runs: pass=$p fail=$f exit=$stage_rc"
if [ "$s" -ne 1 ] || [ "$stage_rc" -ne "$expect" ] || [ "$((p + f))" -eq 0 ] || grep -q '^ISSUE56 TOOL RUNS ERROR' "$LOGS/tool-runs.log"; then
    echo "stage tool-runs is incomplete or inconsistent (exit $stage_rc); see logs/tool-runs.log and logs/tool-runs.stderr"
    incomplete=1
fi
echo "ISSUE56 TOTAL pass=$p fail=$f"

# The manifest. The files to list are found first; then every hash must succeed, the manifest
# must name exactly those files in that order, and every entry must verify.
manifest_ok=1
{ find logs -type f && find tool-runs -type f \( -name 'stdout.log' -o -name 'stderr.log' -o -name 'params.txt' -o -path 'tool-runs/valid-outputs/*' \); } > manifest-files.unsorted 2> /dev/null || manifest_ok=0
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
