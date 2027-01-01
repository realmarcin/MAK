#!/bin/bash
# Date: 2026-12-29
# Issue: realmarcin/MAK #145 (the TF score is 1 minus the mean of the two smallest mean ranks,
#        ties included, and undefined when a map of two or more TFs has a mean for one).
# Purpose: Run the tests of this issue against one MAK jar with real JRI, so the same tests can
#          be run against the shipped jar, a baseline build and a candidate build. It makes
#          the fixture files, compiles the test sources against the jar, and runs one stage:
#          Issue145TFPlaces, which starts Issue145HelperProbe for the cases of the helper, and
#          MakeNull, RunMiner, MinerFast and AnnotateSet with TF maps, as child processes.
#          The helpers (Issue98TFRuns), the class that builds MinerFast (Issue98FastRun) and
#          the made-up inputs of AnnotateSet are those of the issue 98 tests in
#          ../issue98_tf_helper, which are run by their own script. Only the synthetic
#          fixture is used: the expression matrix, the parameter template, the TF map with a
#          value in every cell and the TF null table are those of the issue 11 tests, read in
#          place; the TF maps of this issue are in fixture/.
# Inputs:  $1 MAK_JAR   jar under test
#          $2 JRI_DIR   directory holding JRI.jar and the JRI native library (rJava/jri)
#          $3 WORK_DIR  new or empty directory outside any git checkout
#          $4 MINER_R   path of the real DataMining_R/Miner.R
#          $5 R_LIBS    optional R library holding the packages MAK loads (irr, fields, amap)
#          Environment: JAVA_HOME (optional; default: java and javac on PATH),
#          MAK_R_HOME overrides R_HOME. Otherwise the macOS R framework or R RHOME is used.
# Outputs: under WORK_DIR: fixtures/ (generated fixture files), test-classes/ (compiled tests
#          only), logs/ (full output of the stage), tf-places/ (one directory per run, and
#          keep/ with the files two jars can be compared in), SHA256SUMS over the logs and
#          the runs.
#          A summary on standard output: one RUN line per run, one PASS or FAIL line per
#          check, and OBSERVED lines that say what this jar does in each run.
#          Exit status: 0 all checks pass, 1 a check failed, 2 incomplete or inconsistent run;
#          64 or more for a usage, setup or compile error in this script.
# Usage:   issue145_run_tests.sh MAK_JAR JRI_DIR WORK_DIR MINER_R [R_LIBS] > tests.log 2>&1
set -euo pipefail
trap 'echo "script error at line $LINENO" >&2; exit 70' ERR

if [ "$#" -lt 4 ] || [ "$#" -gt 5 ]; then
    echo "usage: $0 MAK_JAR JRI_DIR WORK_DIR MINER_R [R_LIBS]" >&2
    exit 64
fi
HERE="$(cd "$(dirname "$0")" && pwd)"
FIXTURE11="$(cd "$HERE/../issue11_score_validation/fixture" && pwd)"
TESTS98="$(cd "$HERE/../issue98_tf_helper" && pwd)"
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
SOURCES=("$TESTS98/Issue98TFRuns.java" "$TESTS98/Issue98FastRun.java" "$HERE/Issue145TFPlaces.java" "$HERE/Issue145HelperProbe.java")
SHARED=("$FIXTURE11/expr_main.txt" "$FIXTURE11/params_main.template.txt" "$FIXTURE11/tf_map.txt" "$FIXTURE11/null_table_mean.txt" "$FIXTURE11/null_table_halfIQR.txt" "$FIXTURE11/make_fixture_rdata.R")

echo "== issue145_run_tests.sh =="
echo "date: $(date -u '+%Y-%m-%dT%H:%M:%SZ')"
echo "sha256 jar under test: $(shasum -a 256 "$MAK_JAR" | cut -d' ' -f1)  $(basename "$MAK_JAR")"
echo "sha256 JRI.jar: $(shasum -a 256 "$JRI_DIR/JRI.jar" | cut -d' ' -f1)"
echo "sha256 Miner.R: $(shasum -a 256 "$MINER_R" | cut -d' ' -f1)"
for f in "${SOURCES[@]}" "$HERE"/fixture/*.txt "$TESTS98"/fixture/tf_map_part.txt "$TESTS98"/fixture/annotate/*.txt; do
    echo "sha256 test file: $(shasum -a 256 "$f" | cut -d' ' -f1)  ${f#"$(dirname "$HERE")"/}"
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
STRAY="$(cd "$CLASSES" && find . -type f ! -name 'Issue98*.class' ! -name 'Issue145*.class')"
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
echo "== stage: tf-places =="
# The harness uses no class of the jar under test: every run is a child process. The probe of
# the helper is compiled against the jar and started with it.
"${JAVA_BIN}java" \
    -Dissue98.jar="$MAK_JAR" -Dissue98.jriDir="$JRI_DIR" -Dissue98.work="$WORK_DIR/tf-places" \
    -Dissue98.fixtures="$FIXTURES" -Dissue98.testDir="$TESTS98" -Dissue98.fixture11="$FIXTURE11" \
    -Dissue98.minerR="$MINER_R" -Dissue98.classes="$CLASSES" -Dissue145.testDir="$HERE" \
    -cp "$CLASSES" Issue145TFPlaces > "$LOGS/tf-places.log" 2> "$LOGS/tf-places.stderr" < /dev/null
stage_rc=$?
grep -E '^(PASS |FAIL |OBSERVED |RUN |== |ISSUE145 .* (SUMMARY|ERROR))' "$LOGS/tf-places.log"
p="$(grep -c '^PASS ' "$LOGS/tf-places.log")"
f="$(grep -c '^FAIL ' "$LOGS/tf-places.log")"
s="$(grep -c "^ISSUE145 TF PLACES SUMMARY pass=$p fail=$f\$" "$LOGS/tf-places.log")"
expect=0
[ "$f" -gt 0 ] && expect=1
echo "stage tf-places: pass=$p fail=$f exit=$stage_rc"
if [ "$s" -ne 1 ] || [ "$stage_rc" -ne "$expect" ] || [ "$((p + f))" -eq 0 ] || grep -q '^ISSUE145 TF PLACES ERROR' "$LOGS/tf-places.log"; then
    echo "stage tf-places is incomplete or inconsistent (exit $stage_rc); see logs/tf-places.log and logs/tf-places.stderr"
    incomplete=1
fi
echo "ISSUE145 TOTAL pass=$p fail=$f"

# The manifest. The files to list are found first; then every hash must succeed, the manifest
# must name exactly those files in that order, and every entry must verify.
manifest_ok=1
{ find logs -type f && find tf-places -type f; } > manifest-files.unsorted 2> /dev/null || manifest_ok=0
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
