#!/bin/bash
# Date: 2026-12-29
# Issue: realmarcin/MAK #153 (the limit of redraws of MakeNull grows with the samples), #148 (one
#        rule for the value of a sample) and #149 (null tasks record their settings, and
#        InterPolateNulls averages only tasks made alike).
# Purpose: Run the tests of these issues against one MAK jar with real JRI, so the same tests can
#          be run against the shipped jar, a baseline build and a candidate build. It makes
#          the fixture files, compiles the test sources against the jar, and runs one stage:
#          Issue149NullSettings, which starts MakeNull and InterPolateNulls as child
#          processes. A second jar, the reference, makes the files that must not change.
#          Only synthetic fixtures are used: the matrices and the TF map of the issue 11
#          tests and the TF maps of the issue 98 and 145 tests, read in place.
# Inputs:  $1 MAK_JAR   jar under test
#          $2 REFERENCE_JAR  jar whose files must not change (a build of master)
#          $3 JRI_DIR   directory holding JRI.jar and the JRI native library (rJava/jri)
#          $4 WORK_DIR  new or empty directory outside any git checkout
#          $5 MINER_R   path of the real DataMining_R/Miner.R
#          $6 R_LIBS    optional R library holding the packages MAK loads (irr, fields, amap)
#          Environment: JAVA_HOME (optional; default: java and javac on PATH),
#          MAK_R_HOME overrides R_HOME. Otherwise the macOS R framework or R RHOME is used.
# Outputs: under WORK_DIR: fixtures/ (generated fixture files), test-classes/ (compiled tests
#          only), logs/ (full output of the stage), null-settings/ (one directory per run),
#          SHA256SUMS over the logs and the runs.
#          A summary on standard output: one RUN line per run, one PASS or FAIL line per
#          check, and OBSERVED lines that say what this jar does in each run.
#          Exit status: 0 all checks pass, 1 a check failed, 2 incomplete or inconsistent run;
#          64 or more for a usage, setup or compile error in this script.
# Usage:   issue149_run_tests.sh MAK_JAR REFERENCE_JAR JRI_DIR WORK_DIR MINER_R [R_LIBS] > tests.log 2>&1
set -euo pipefail
trap 'echo "script error at line $LINENO" >&2; exit 70' ERR

if [ "$#" -lt 5 ] || [ "$#" -gt 6 ]; then
    echo "usage: $0 MAK_JAR REFERENCE_JAR JRI_DIR WORK_DIR MINER_R [R_LIBS]" >&2
    exit 64
fi
HERE="$(cd "$(dirname "$0")" && pwd)"
FIXTURE11="$(cd "$HERE/../issue11_score_validation/fixture" && pwd)"
SCRIPTS="$(cd "$HERE/.." && pwd)"
MAK_JAR="$(cd "$(dirname "$1")" && pwd)/$(basename "$1")"
REFERENCE_JAR="$(cd "$(dirname "$2")" && pwd)/$(basename "$2")"
JRI_DIR="$(cd "$3" && pwd)"
mkdir -p "$4"
WORK_DIR="$(cd "$4" && pwd)"
[ -f "$5" ] || { echo "no Miner.R: $5" >&2; exit 65; }
MINER_R="$(cd "$(dirname "$5")" && pwd)/$(basename "$5")"
JAVA_BIN="${JAVA_HOME:+$JAVA_HOME/bin/}"
command -v "${JAVA_BIN}javac" >/dev/null || { echo "no javac at ${JAVA_BIN}javac; set JAVA_HOME to a JDK" >&2; exit 65; }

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
if [ "$#" -eq 6 ]; then
    [ -d "$6" ] || { echo "no R library: $6" >&2; exit 65; }
    R_LIBS="$(cd "$6" && pwd)"
    export R_LIBS
fi

FIXTURES="$WORK_DIR/fixtures"
CLASSES="$WORK_DIR/test-classes"
NOSRC="$WORK_DIR/empty-sourcepath"
LOGS="$WORK_DIR/logs"
mkdir -p "$FIXTURES" "$CLASSES" "$NOSRC" "$LOGS"
SOURCES=("$HERE"/Issue149*.java)
SHARED=("$FIXTURE11/expr_main.txt" "$FIXTURE11/feat_main.txt" "$FIXTURE11/tf_map.txt" "$FIXTURE11/make_fixture_rdata.R"
    "$SCRIPTS/issue98_tf_helper/fixture/tf_map_part.txt" "$SCRIPTS/issue145_tf_places/fixture/tf_map_one_tf_of_three.txt" "$SCRIPTS/issue145_tf_places/fixture/tf_map_second_tf_for_one_gene.txt")

echo "== issue149_run_tests.sh =="
echo "date: $(date -u '+%Y-%m-%dT%H:%M:%SZ')"
echo "sha256 jar under test: $(shasum -a 256 "$MAK_JAR" | cut -d' ' -f1)  $(basename "$MAK_JAR")"
echo "sha256 reference jar: $(shasum -a 256 "$REFERENCE_JAR" | cut -d' ' -f1)  $(basename "$REFERENCE_JAR")"
echo "sha256 JRI.jar: $(shasum -a 256 "$JRI_DIR/JRI.jar" | cut -d' ' -f1)"
echo "sha256 Miner.R: $(shasum -a 256 "$MINER_R" | cut -d' ' -f1)"
for f in "${SOURCES[@]}" "$HERE"/fixture/*; do
    echo "sha256 test file: $(shasum -a 256 "$f" | cut -d' ' -f1)  ${f#"$(dirname "$HERE")"/}"
done
for f in "${SHARED[@]}"; do
    [ -f "$f" ] || { echo "no shared fixture file: $f" >&2; exit 65; }
    echo "sha256 shared fixture file: $(shasum -a 256 "$f" | cut -d' ' -f1)  $(basename "$f")"
done
"${JAVA_BIN}javac" -version 2>&1
"$R_HOME/bin/Rscript" --version 2>&1

# Fixture files: the committed text matrix becomes the Rdata file at test time.
"$R_HOME/bin/Rscript" --vanilla "$FIXTURE11/make_fixture_rdata.R" "$FIXTURE11/expr_main.txt" "$FIXTURES" 2>&1

# The class path holds only the jar under test and JRI.jar, and the source path is an empty
# directory, so javac cannot pick up MAK sources and compile shadow copies next to the tests.
"${JAVA_BIN}javac" -nowarn -implicit:none -sourcepath "$NOSRC" \
    -cp "$MAK_JAR:$JRI_DIR/JRI.jar" -d "$CLASSES" "${SOURCES[@]}"
STRAY="$(cd "$CLASSES" && find . -type f ! -name 'Issue149*.class')"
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
echo "== stage: null-settings =="
# The harness uses no class of the jar under test: every run is a child process.
"${JAVA_BIN}java" \
    -Dissue149.jar="$MAK_JAR" -Dissue149.referenceJar="$REFERENCE_JAR" -Dissue149.jriDir="$JRI_DIR" \
    -Dissue149.work="$WORK_DIR/null-settings" -Dissue149.fixtures="$FIXTURES" -Dissue149.scripts="$SCRIPTS" \
    -Dissue149.minerR="$MINER_R" -Dissue149.classes="$CLASSES" \
    -cp "$CLASSES" Issue149NullSettings > "$LOGS/null-settings.log" 2> "$LOGS/null-settings.stderr" < /dev/null
stage_rc=$?
grep -E '^(PASS |FAIL |OBSERVED |RUN |== |ISSUE149 .* (SUMMARY|ERROR))' "$LOGS/null-settings.log"
p="$(grep -c '^PASS ' "$LOGS/null-settings.log")"
f="$(grep -c '^FAIL ' "$LOGS/null-settings.log")"
s="$(grep -c "^ISSUE149 NULL SETTINGS SUMMARY pass=$p fail=$f\$" "$LOGS/null-settings.log")"
expect=0
[ "$f" -gt 0 ] && expect=1
echo "stage null-settings: pass=$p fail=$f exit=$stage_rc"
if [ "$s" -ne 1 ] || [ "$stage_rc" -ne "$expect" ] || [ "$((p + f))" -eq 0 ] || grep -q '^ISSUE149 NULL SETTINGS ERROR' "$LOGS/null-settings.log"; then
    echo "stage null-settings is incomplete or inconsistent (exit $stage_rc); see logs/null-settings.log and logs/null-settings.stderr"
    incomplete=1
fi
echo "ISSUE149 TOTAL pass=$p fail=$f"

# The manifest. The files to list are found first; then every hash must succeed, the manifest
# must name exactly those files in that order, and every entry must verify.
manifest_ok=1
{ find logs -type f && find null-settings -type f; } > manifest-files.unsorted 2> /dev/null || manifest_ok=0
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
