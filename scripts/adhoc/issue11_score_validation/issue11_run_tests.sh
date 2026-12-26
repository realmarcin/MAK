#!/bin/bash
# Date: 2026-12-25, extended 2026-12-26
# Issue: realmarcin/MAK #11 (score validation and failure propagation), with part of #4, and
#        the review findings #47 to #50 and #58 to #64.
# Purpose: Run the issue 11 regression tests against one MAK jar with real JRI, so the same
#          tests can be run against the shipped jar, a baseline build and a candidate build.
#          It makes the fixture files, compiles the test sources against the jar, and runs
#          three stages: the site-level score probe (which also runs the fixture search once
#          in its own JVM), the forced assign-failure probe (own JVM), and the child-process
#          runs of RunMiner and RunMinerSeries. Only the synthetic fixture is used.
# Inputs:  $1 MAK_JAR   jar under test
#          $2 JRI_DIR   directory holding JRI.jar and the JRI native library (rJava/jri)
#          $3 WORK_DIR  new or empty directory outside any git checkout
#          $4 MINER_R   path of the real DataMining_R/Miner.R
#          $5 R_LIBS    optional R library holding the packages MAK loads (irr, fields, amap)
#          Environment: JAVA_HOME (optional; default: java and javac on PATH),
#          MAK_R_HOME overrides R_HOME. Otherwise the macOS R framework or R RHOME is used.
# Outputs: under WORK_DIR: fixtures/ (generated fixture files), probe-classes/ (compiled tests
#          only), logs/ (full output of each stage), site/out (what the probe's own run
#          wrote), child/ (one directory per child run, valid-outputs/ and
#          featnonull-outputs/), SHA256SUMS over the logs and results. A summary of every stage on
#          standard output, one PASS or FAIL line per check.
#          Exit status: 0 all checks pass, 1 a check failed, 2 incomplete or inconsistent run;
#          64 or more for a usage, setup or compile error in this script.
# Usage:   issue11_run_tests.sh MAK_JAR JRI_DIR WORK_DIR MINER_R [R_LIBS] > tests.log 2>&1
set -euo pipefail
trap 'echo "script error at line $LINENO" >&2; exit 70' ERR

if [ "$#" -lt 4 ] || [ "$#" -gt 5 ]; then
    echo "usage: $0 MAK_JAR JRI_DIR WORK_DIR MINER_R [R_LIBS]" >&2
    exit 64
fi
HERE="$(cd "$(dirname "$0")" && pwd)"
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

# JNI loading is restricted starting in JDK 24. Older runtimes may reject the option.
JAVA_CMD=("${JAVA_BIN}java")
major="$("${JAVA_CMD[@]}" -XshowSettings:properties -version 2>&1 |
    awk '$1 == "java.specification.version" { sub(/^1\./, "", $3); print $3 }')"
[[ "$major" =~ ^[0-9]+$ ]] || { echo "cannot determine Java version" >&2; exit 65; }
if [ "$major" -ge 24 ]; then
    JAVA_CMD+=(--enable-native-access=ALL-UNNAMED)
fi

FIXTURES="$WORK_DIR/fixtures"
CLASSES="$WORK_DIR/probe-classes"
NOSRC="$WORK_DIR/empty-sourcepath"
LOGS="$WORK_DIR/logs"
SITE="$WORK_DIR/site"
mkdir -p "$FIXTURES" "$CLASSES" "$NOSRC" "$LOGS" "$SITE/out"
SOURCES=("$HERE/Issue11Checks.java" "$HERE/Issue11ScoreProbe.java" "$HERE/Issue11AssignProbe.java" "$HERE/Issue11ChildRuns.java")

echo "== issue11_run_tests.sh =="
echo "date: $(date -u '+%Y-%m-%dT%H:%M:%SZ')"
echo "sha256 jar under test: $(shasum -a 256 "$MAK_JAR" | cut -d' ' -f1)  $(basename "$MAK_JAR")"
echo "sha256 JRI.jar: $(shasum -a 256 "$JRI_DIR/JRI.jar" | cut -d' ' -f1)"
echo "sha256 Miner.R: $(shasum -a 256 "$MINER_R" | cut -d' ' -f1)"
for f in "${SOURCES[@]}" "$HERE"/fixture/*; do
    echo "sha256 test file: $(shasum -a 256 "$f" | cut -d' ' -f1)  ${f#"$HERE"/}"
done
"${JAVA_BIN}javac" -version 2>&1
"$R_HOME/bin/Rscript" --version 2>&1

# Fixture files: the committed text matrices become Rdata and label files at test time.
for f in expr_main expr_sparse; do
    "$R_HOME/bin/Rscript" --vanilla "$HERE/fixture/make_fixture_rdata.R" "$HERE/fixture/$f.txt" "$FIXTURES" 2>&1
done
params="$(cat "$HERE/fixture/params_main.template.txt")"
params="${params//__OUTDIR__/$SITE/out}"
params="${params//__FIXDIR__/$FIXTURES}"
params="${params//__RMETHODS__/$MINER_R}"
printf '%s\n' "$params" > "$SITE/params.txt"

# The class path holds only the jar under test and JRI.jar, and the source path is an empty
# directory, so javac cannot pick up MAK sources and compile shadow copies next to the tests.
"${JAVA_BIN}javac" -nowarn -implicit:none -sourcepath "$NOSRC" \
    -cp "$MAK_JAR:$JRI_DIR/JRI.jar" -d "$CLASSES" "${SOURCES[@]}"
STRAY="$(cd "$CLASSES" && find . -type f ! -name 'Issue11*.class')"
if [ -n "$STRAY" ]; then
    echo "unexpected classes next to the tests (class shadowing risk):" >&2
    echo "$STRAY" >&2
    exit 67
fi
echo "test classes: $(cd "$CLASSES" && find . -type f | sort | tr '\n' ' ')"

# From here on a stage may fail its checks; the script decides the exit status itself.
trap - ERR
set +e
cd "$WORK_DIR"
total_pass=0
total_fail=0
incomplete=0

# Runs one stage, keeps its full output, prints the lines that matter, and checks that the
# stage completed: exactly one summary line that agrees with its PASS and FAIL lines.
stage() {
    local name="$1" label="$2"
    shift 2
    echo "== stage: $name =="
    "$@" > "$LOGS/$name.log" 2> "$LOGS/$name.stderr" < /dev/null
    local rc=$?
    grep -E '^(PASS |FAIL |OBSERVED |ORIGIN |INFO |RUN |== |ISSUE11 .* (SUMMARY|ERROR))' "$LOGS/$name.log"
    local p f s
    p="$(grep -c '^PASS ' "$LOGS/$name.log")"
    f="$(grep -c '^FAIL ' "$LOGS/$name.log")"
    s="$(grep -c "^ISSUE11 $label SUMMARY pass=$p fail=$f\$" "$LOGS/$name.log")"
    local expect=0
    [ "$f" -gt 0 ] && expect=1
    echo "stage $name: pass=$p fail=$f exit=$rc"
    if [ "$s" -ne 1 ] || [ "$rc" -ne "$expect" ] || [ "$((p + f))" -eq 0 ] || grep -q "^ISSUE11 $label ERROR" "$LOGS/$name.log"; then
        echo "stage $name is incomplete or inconsistent (exit $rc); see logs/$name.log and logs/$name.stderr"
        incomplete=1
    fi
    total_pass=$((total_pass + p))
    total_fail=$((total_fail + f))
}

stage score-probe "SCORE PROBE" "${JAVA_CMD[@]}" -Djava.library.path="$JRI_DIR" \
    -Dissue11.params="$SITE/params.txt" -Dissue11.sparseRdata="$FIXTURES/expr_sparse.Rdata" \
    -Dissue11.fixtureDir="$HERE/fixture" -Dissue11.expected.jar="$MAK_JAR" \
    -cp "$CLASSES:$MAK_JAR:$JRI_DIR/JRI.jar" DataMining.Issue11ScoreProbe

stage assign-probe "ASSIGN PROBE" "${JAVA_CMD[@]}" -Djava.library.path="$JRI_DIR" \
    -Dissue11.params="$SITE/params.txt" -Dissue11.expected.jar="$MAK_JAR" \
    -cp "$CLASSES:$MAK_JAR:$JRI_DIR/JRI.jar" DataMining.Issue11AssignProbe

stage child-runs "CHILD RUNS" "${JAVA_BIN}java" \
    -Dissue11.jar="$MAK_JAR" -Dissue11.jriDir="$JRI_DIR" -Dissue11.work="$WORK_DIR/child" \
    -Dissue11.fixtures="$FIXTURES" -Dissue11.testDir="$HERE" -Dissue11.minerR="$MINER_R" \
    -cp "$CLASSES" Issue11ChildRuns

echo "ISSUE11 TOTAL pass=$total_pass fail=$total_fail"
# The manifest. The files to list are found first; then every hash must succeed, the manifest
# must name exactly those files in that order, and every entry must verify.
manifest_ok=1
{ find logs -type f && find child -type f \( -name 'stdout.log' -o -name 'stderr.log' -o -name 'params.txt' -o -name '*_run_failed.txt' -o -path 'child/valid-outputs/*' -o -path 'child/featnonull-outputs/*' \); } > manifest-files.unsorted 2> /dev/null || manifest_ok=0
LC_ALL=C sort manifest-files.unsorted > manifest-files.txt || manifest_ok=0
rm -f manifest-files.unsorted
: > SHA256SUMS || manifest_ok=0
while IFS= read -r f; do
    shasum -a 256 "$f" >> SHA256SUMS || manifest_ok=0
done < manifest-files.txt
expected_files="$(wc -l < manifest-files.txt | tr -d ' ')"
listed="$(wc -l < SHA256SUMS | tr -d ' ')"
# shasum writes 64 hex digits, two spaces, then the name
cut -c67- SHA256SUMS | cmp -s - manifest-files.txt || manifest_ok=0
shasum -a 256 -c SHA256SUMS > /dev/null 2>&1 || manifest_ok=0
[ "$expected_files" -ge 3 ] && [ "$listed" -eq "$expected_files" ] || manifest_ok=0
echo "wrote SHA256SUMS ($listed of $expected_files files)"
rc=0
[ "$total_fail" -gt 0 ] && rc=1
[ "$incomplete" -ne 0 ] && rc=2
# a run whose manifest is incomplete, or does not verify, is not complete
if [ "$manifest_ok" -ne 1 ]; then
    echo "the manifest SHA256SUMS is missing, incomplete or does not verify"
    rc=2
fi
echo "tests exit status: $rc"
exit "$rc"
