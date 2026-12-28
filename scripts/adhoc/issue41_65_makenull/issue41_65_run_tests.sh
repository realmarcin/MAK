#!/bin/bash
# Date: 2026-12-27, extended 2026-12-28
# Issue: realmarcin/MAK #41 and #65 (MakeNull never writes zeros for a failed or undefined score),
#        and the review findings #94, #95, #104, #105, #106 and #110.
# Purpose: Run the MakeNull tests against one MAK jar with real JRI, so the same tests can be
#          run against the shipped jar, a baseline build and a candidate build. It makes the
#          fixture files, compiles the test sources against the jar, and runs one stage: the
#          child-process runs of DataMining.MakeNull (Issue4165MakeNullRuns; each run goes
#          through Issue4165Launch, which reports whether R was ended), each with the R
#          methods file fixture/inject_makenull.R, clean or with a failure at a chosen
#          evaluation. Only the synthetic fixture is used. The expression matrix, the feature
#          matrix, the TF map and the script that makes the Rdata file and the gene labels
#          are those of the issue 11 tests.
#          To compare the clean tables of two jars, run this script on both and compare the
#          two makenull-runs/valid-outputs directories byte for byte (diff -r).
# Inputs:  $1 MAK_JAR   jar under test
#          $2 JRI_DIR   directory holding JRI.jar and the JRI native library (rJava/jri)
#          $3 WORK_DIR  new or empty directory outside any git checkout
#          $4 MINER_R   path of the real DataMining_R/Miner.R
#          $5 R_LIBS    optional R library holding the packages MAK loads (irr, fields, amap)
#          Environment: JAVA_HOME (optional; default: java and javac on PATH),
#          MAK_R_HOME overrides R_HOME. Otherwise the macOS R framework or R RHOME is used.
# Outputs: under WORK_DIR: fixtures/ (generated fixture files), test-classes/ (compiled tests
#          only), logs/ (full output of the stage), makenull-runs/ (one directory per run,
#          and valid-outputs/ with the result files of each clean run), SHA256SUMS over the
#          logs and the runs. A summary on standard output: one RUN line per run, one PASS or
#          FAIL line per check, and OBSERVED lines that say what this jar does.
#          Exit status: 0 all checks pass, 1 a check failed, 2 incomplete or inconsistent run;
#          64 or more for a usage, setup or compile error in this script.
# Usage:   issue41_65_run_tests.sh MAK_JAR JRI_DIR WORK_DIR MINER_R [R_LIBS] > tests.log 2>&1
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
SOURCES=("$HERE/Issue4165Launch.java" "$HERE/Issue4165MakeNullRuns.java")
SHARED=("$FIXTURE11/expr_main.txt" "$FIXTURE11/feat_main.txt" "$FIXTURE11/tf_map.txt" "$FIXTURE11/make_fixture_rdata.R")

echo "== issue41_65_run_tests.sh =="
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

# Fixture files: the committed text matrix becomes the Rdata file at test time.
"$R_HOME/bin/Rscript" --vanilla "$FIXTURE11/make_fixture_rdata.R" "$FIXTURE11/expr_main.txt" "$FIXTURES" 2>&1

# The class path holds only the jar under test and JRI.jar, and the source path is an empty
# directory, so javac cannot pick up MAK sources and compile shadow copies next to the tests.
"${JAVA_BIN}javac" -nowarn -implicit:none -sourcepath "$NOSRC" \
    -cp "$MAK_JAR:$JRI_DIR/JRI.jar" -d "$CLASSES" "${SOURCES[@]}"
STRAY="$(cd "$CLASSES" && find . -type f ! -name 'Issue4165*.class')"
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
echo "== stage: makenull-runs =="
# The test classes come first on the class path. The jar under test and JRI.jar are on it
# because some checks use the jar's own classes: one draws blocks with its sampler, to compare
# them with the blocks MakeNull drew again, and others ask MakeNull for its seed rule and for
# its rule for the name of the report.
"${JAVA_BIN}java" \
    -Dmn.jar="$MAK_JAR" -Dmn.jriDir="$JRI_DIR" -Dmn.work="$WORK_DIR/makenull-runs" \
    -Dmn.fixtures="$FIXTURES" -Dmn.testDir="$HERE" -Dmn.fixture11="$FIXTURE11" \
    -Dmn.minerR="$MINER_R" -Dmn.rscript="$R_HOME/bin/Rscript" -Dmn.classes="$CLASSES" \
    -cp "$CLASSES:$MAK_JAR:$JRI_DIR/JRI.jar" Issue4165MakeNullRuns > "$LOGS/makenull-runs.log" 2> "$LOGS/makenull-runs.stderr" < /dev/null
stage_rc=$?
grep -E '^(PASS |FAIL |OBSERVED |RUN |== |ISSUE41_65 .* (SUMMARY|ERROR))' "$LOGS/makenull-runs.log"
p="$(grep -c '^PASS ' "$LOGS/makenull-runs.log")"
f="$(grep -c '^FAIL ' "$LOGS/makenull-runs.log")"
s="$(grep -c "^ISSUE41_65 MAKENULL RUNS SUMMARY pass=$p fail=$f\$" "$LOGS/makenull-runs.log")"
expect=0
[ "$f" -gt 0 ] && expect=1
echo "stage makenull-runs: pass=$p fail=$f exit=$stage_rc"
if [ "$s" -ne 1 ] || [ "$stage_rc" -ne "$expect" ] || [ "$((p + f))" -eq 0 ] || grep -q '^ISSUE41_65 MAKENULL RUNS ERROR' "$LOGS/makenull-runs.log"; then
    echo "stage makenull-runs is incomplete or inconsistent (exit $stage_rc); see logs/makenull-runs.log and logs/makenull-runs.stderr"
    incomplete=1
fi
echo "ISSUE41_65 TOTAL pass=$p fail=$f"

# The manifest. The files to list are found first; then every hash must succeed, the manifest
# must name exactly those files in that order, and every entry must verify.
manifest_ok=1
{ find logs -type f && find makenull-runs -type f; } > manifest-files.unsorted 2> /dev/null || manifest_ok=0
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
