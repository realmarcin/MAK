#!/bin/bash
# Date: 2026-12-30
# Issue: realmarcin/MAK #136 (InterPolateNulls sees every cell of a null table), #140 (it ends
#        with status 3 when an averaged table cannot be written) and #141 (level 5 of MAKflow
#        smooths the averaged tables of its run and no others).
# Purpose: Run the tests of these issues against one MAK jar, so the same tests can be run
#          against the shipped jar, a baseline build and a candidate build. It makes the
#          fixture files, compiles the test source against the jar, and runs one stage:
#          Issue140AveragedTables, which starts MakeNull, InterPolateNulls and MAKflow as
#          child processes. The null tasks are made by the reference jar, a build of master,
#          and in one part by the shipped jar and the jar under test too; the averages the
#          reference jar makes are those that must not change. Only the synthetic fixture of
#          the issue 11 tests is used, read in place. Two parts run the real smoothing in R.
# Inputs:  $1 MAK_JAR   jar under test
#          $2 REFERENCE_JAR  jar whose files must not change (a build of master)
#          $3 SHIPPED_JAR  the jar of 2022, whose complete tables must still be taken
#          $4 JRI_DIR   directory holding JRI.jar and the JRI native library (rJava/jri)
#          $5 WORK_DIR  new or empty directory outside any git checkout
#          $6 MINER_R   path of the real DataMining_R/Miner.R
#          $7 R_LIBS    R library holding the packages MAK loads (irr, fields, amap)
#          Environment: JAVA_HOME (optional; default: java and javac on PATH),
#          MAK_R_HOME overrides R_HOME. Otherwise the macOS R framework or R RHOME is used.
# Outputs: under WORK_DIR: fixtures/ (generated fixture files), test-classes/ (compiled tests
#          only), logs/ (full output of the stage), averaged-tables/ (one directory per case),
#          SHA256SUMS over the logs and the runs.
#          A summary on standard output: one PASS or FAIL line per check, and OBSERVED lines
#          that say what this jar does in each case.
#          Exit status: 0 all checks pass, 1 a check failed, 2 incomplete or inconsistent run;
#          64 or more for a usage, setup or compile error in this script.
# Usage:   issue140_run_tests.sh MAK_JAR REFERENCE_JAR SHIPPED_JAR JRI_DIR WORK_DIR MINER_R R_LIBS > tests.log 2>&1
set -euo pipefail
trap 'echo "script error at line $LINENO" >&2; exit 70' ERR

if [ "$#" -ne 7 ]; then
    echo "usage: $0 MAK_JAR REFERENCE_JAR SHIPPED_JAR JRI_DIR WORK_DIR MINER_R R_LIBS" >&2
    exit 64
fi
HERE="$(cd "$(dirname "$0")" && pwd)"
FIXTURE11="$(cd "$HERE/../issue11_score_validation/fixture" && pwd)"
MAK_JAR="$(cd "$(dirname "$1")" && pwd)/$(basename "$1")"
REFERENCE_JAR="$(cd "$(dirname "$2")" && pwd)/$(basename "$2")"
SHIPPED_JAR="$(cd "$(dirname "$3")" && pwd)/$(basename "$3")"
JRI_DIR="$(cd "$4" && pwd)"
mkdir -p "$5"
WORK_DIR="$(cd "$5" && pwd)"
[ -f "$6" ] || { echo "no Miner.R: $6" >&2; exit 65; }
MINER_R="$(cd "$(dirname "$6")" && pwd)/$(basename "$6")"
JAVA_BIN="${JAVA_HOME:+$JAVA_HOME/bin/}"
command -v "${JAVA_BIN}javac" >/dev/null || { echo "no javac at ${JAVA_BIN}javac; set JAVA_HOME to a JDK" >&2; exit 65; }

[ -f "$MAK_JAR" ] || { echo "no jar: $MAK_JAR" >&2; exit 65; }
[ -f "$REFERENCE_JAR" ] || { echo "no jar: $REFERENCE_JAR" >&2; exit 65; }
[ -f "$SHIPPED_JAR" ] || { echo "no jar: $SHIPPED_JAR" >&2; exit 65; }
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
CLASSES="$WORK_DIR/test-classes"
NOSRC="$WORK_DIR/empty-sourcepath"
LOGS="$WORK_DIR/logs"
mkdir -p "$FIXTURES" "$CLASSES" "$NOSRC" "$LOGS"
SOURCES=("$HERE"/Issue140*.java)
SHARED=("$FIXTURE11/expr_main.txt" "$FIXTURE11/feat_main.txt" "$FIXTURE11/tf_map.txt" "$FIXTURE11/make_fixture_rdata.R")

echo "== issue140_run_tests.sh =="
echo "date: $(date -u '+%Y-%m-%dT%H:%M:%SZ')"
echo "sha256 jar under test: $(shasum -a 256 "$MAK_JAR" | cut -d' ' -f1)  $(basename "$MAK_JAR")"
echo "sha256 reference jar: $(shasum -a 256 "$REFERENCE_JAR" | cut -d' ' -f1)  $(basename "$REFERENCE_JAR")"
echo "sha256 shipped jar: $(shasum -a 256 "$SHIPPED_JAR" | cut -d' ' -f1)  $(basename "$SHIPPED_JAR")"
echo "sha256 JRI.jar: $(shasum -a 256 "$JRI_DIR/JRI.jar" | cut -d' ' -f1)"
echo "sha256 Miner.R: $(shasum -a 256 "$MINER_R" | cut -d' ' -f1)"
for f in "${SOURCES[@]}"; do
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
STRAY="$(cd "$CLASSES" && find . -type f ! -name 'Issue140*.class')"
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
echo "== stage: averaged-tables =="
# The harness uses no class of the jar under test: every run is a child process.
"${JAVA_BIN}java" \
    -Dissue140.jar="$MAK_JAR" -Dissue140.referenceJar="$REFERENCE_JAR" -Dissue140.jriDir="$JRI_DIR" \
    -Dissue140.work="$WORK_DIR/averaged-tables" -Dissue140.fixtures="$FIXTURES" -Dissue140.fixture11="$FIXTURE11" \
    -Dissue140.shippedJar="$SHIPPED_JAR" -Dissue140.minerR="$MINER_R" -Dissue140.classes="$CLASSES" -Dissue140.rHome="$R_HOME" \
    -cp "$CLASSES" Issue140AveragedTables > "$LOGS/averaged-tables.log" 2> "$LOGS/averaged-tables.stderr" < /dev/null
stage_rc=$?
grep -E '^(PASS |FAIL |OBSERVED |RUN |== |ISSUE140 .* (SUMMARY|ERROR))' "$LOGS/averaged-tables.log"
p="$(grep -c '^PASS ' "$LOGS/averaged-tables.log")"
f="$(grep -c '^FAIL ' "$LOGS/averaged-tables.log")"
s="$(grep -c "^ISSUE140 AVERAGED TABLES SUMMARY pass=$p fail=$f\$" "$LOGS/averaged-tables.log")"
expect=0
[ "$f" -gt 0 ] && expect=1
echo "stage averaged-tables: pass=$p fail=$f exit=$stage_rc"
if [ "$s" -ne 1 ] || [ "$stage_rc" -ne "$expect" ] || [ "$((p + f))" -eq 0 ] || grep -q '^ISSUE140 AVERAGED TABLES ERROR' "$LOGS/averaged-tables.log"; then
    echo "stage averaged-tables is incomplete or inconsistent (exit $stage_rc); see logs/averaged-tables.log and logs/averaged-tables.stderr"
    incomplete=1
fi
echo "ISSUE140 TOTAL pass=$p fail=$f"

# The manifest. The files to list are found first; then every hash must succeed, the manifest
# must name exactly those files in that order, and every entry must verify.
manifest_ok=1
{ find logs -type f && find averaged-tables -type f; } > manifest-files.unsorted 2> /dev/null || manifest_ok=0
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