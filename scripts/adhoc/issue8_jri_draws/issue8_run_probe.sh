#!/bin/bash
# Date: 2026-12-23
# Issue: realmarcin/MAK #8 (integer binomial draws read through JRI).
# Purpose: Compile Issue8DrawProbe.java against one MAK jar and run it with real JRI, so the
#          same probe source can be run against the shipped jar, a baseline build and a
#          candidate build. An optional fourth argument also runs the move tests.
# Inputs:  $1 MAK_JAR   jar under test
#          $2 JRI_DIR   directory holding JRI.jar and the JRI native library (rJava/jri)
#          $3 WORK_DIR  new or empty directory outside any git checkout
#          $4 MINER_R   optional path to DataMining_R/Miner.R for Issue8DrawProbeMoves
#          Environment: JAVA_HOME (optional; default: java and javac on PATH),
#          MAK_R_HOME overrides R_HOME. Otherwise use the macOS R framework or R RHOME.
#          R_HOME/lib is prepended to the caller's LD_LIBRARY_PATH.
# Outputs: WORK_DIR/probe-classes (compiled probe only) and the probe log on standard output.
#          Exit status: 0 all checks pass, 1 a check failed, 2 incomplete or inconsistent run;
#          64 or more for a usage, setup or compile error in this script.
# Usage:   issue8_run_probe.sh MAK_JAR JRI_DIR WORK_DIR [MINER_R] > probe.log 2>&1
set -euo pipefail
trap 'echo "script error at line $LINENO" >&2; exit 70' ERR

if [ "$#" -lt 3 ] || [ "$#" -gt 4 ]; then
    echo "usage: $0 MAK_JAR JRI_DIR WORK_DIR [MINER_R]" >&2
    exit 64
fi
HERE="$(cd "$(dirname "$0")" && pwd)"
MAK_JAR="$(cd "$(dirname "$1")" && pwd)/$(basename "$1")"
JRI_DIR="$(cd "$2" && pwd)"
mkdir -p "$3"
WORK_DIR="$(cd "$3" && pwd)"
PROBE_SRC="$HERE/Issue8DrawProbe.java"
MOVES_SRC="$HERE/Issue8DrawProbeMoves.java"
if [ "$#" -eq 4 ]; then
    [ -f "$4" ] || { echo "no Miner.R: $4" >&2; exit 65; }
    MINER_R="$(cd "$(dirname "$4")" && pwd)/$(basename "$4")"
fi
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
[ -d "$R_HOME" ] || { echo "invalid R_HOME: $R_HOME" >&2; exit 65; }
export R_HOME
export LD_LIBRARY_PATH="$R_HOME/lib${LD_LIBRARY_PATH:+:$LD_LIBRARY_PATH}"

# JNI loading is restricted starting in JDK 24. Older runtimes may reject the option.
JAVA_CMD=("${JAVA_BIN}java")
major="$("${JAVA_CMD[@]}" -XshowSettings:properties -version 2>&1 |
    awk '$1 == "java.specification.version" { sub(/^1\./, "", $3); print $3 }')"
[[ "$major" =~ ^[0-9]+$ ]] || { echo "cannot determine Java version" >&2; exit 65; }
if [ "$major" -ge 24 ]; then
    JAVA_CMD+=(--enable-native-access=ALL-UNNAMED)
fi
if [ "$#" -eq 4 ]; then
    JAVA_CMD+=("-Dissue8.minerR=$MINER_R")
fi

CLASSES="$WORK_DIR/probe-classes"
NOSRC="$WORK_DIR/empty-sourcepath"
mkdir -p "$CLASSES" "$NOSRC"

echo "== issue8_run_probe.sh =="
echo "date: $(date -u '+%Y-%m-%dT%H:%M:%SZ')"
echo "sha256 jar under test: $(shasum -a 256 "$MAK_JAR" | cut -d' ' -f1)  $(basename "$MAK_JAR")"
echo "sha256 JRI.jar: $(shasum -a 256 "$JRI_DIR/JRI.jar" | cut -d' ' -f1)"
echo "sha256 probe source: $(shasum -a 256 "$PROBE_SRC" | cut -d' ' -f1)"
echo "sha256 moves source: $(shasum -a 256 "$MOVES_SRC" | cut -d' ' -f1)"
if [ "$#" -eq 4 ]; then
    echo "sha256 Miner.R: $(shasum -a 256 "$MINER_R" | cut -d' ' -f1)"
fi
"${JAVA_BIN}javac" -version 2>&1

# The class path holds only the jar under test and JRI.jar, and the source path is an empty
# directory, so javac cannot pick up MAK sources and compile shadow copies next to the probe.
"${JAVA_BIN}javac" -nowarn -implicit:none -sourcepath "$NOSRC" \
    -cp "$MAK_JAR:$JRI_DIR/JRI.jar" -d "$CLASSES" "$PROBE_SRC" "$MOVES_SRC"

STRAY="$(cd "$CLASSES" && find . -type f ! -name 'Issue8DrawProbe*.class')"
if [ -n "$STRAY" ]; then
    echo "unexpected classes next to the probe (class shadowing risk):" >&2
    echo "$STRAY" >&2
    exit 67
fi
echo "probe classes: $(cd "$CLASSES" && find . -type f | sort | tr '\n' ' ')"

cd "$WORK_DIR"
rc=0
output="$("${JAVA_CMD[@]}" -Djava.library.path="$JRI_DIR" \
    -Dissue8.expected.jar="$MAK_JAR" \
    -cp "$CLASSES:$MAK_JAR:$JRI_DIR/JRI.jar" DataMining.Issue8DrawProbe)" || rc=$?
printf '%s\n' "$output"

# JVM and native startup errors can also exit 1. Only a completed run may report checks.
if ! printf '%s\n' "$output" | awk -v rc="$rc" -v argc="$#" '
    /^PASS / { passed++ }
    /^FAIL / { failed++ }
    /^ISSUE8 PROBE ERROR/ { error = 1 }
    /^ISSUE8 PROBE SUMMARY/ { summaries++; summary = $0 }
    END {
        expected = sprintf("ISSUE8 PROBE SUMMARY pass=%d fail=%d", passed, failed)
        total = passed + failed
        complete = (argc == 4 ? total == 168 : total == 104)
        exit !(summaries == 1 && summary == expected && !error && complete &&
               rc == (failed > 0 ? 1 : 0))
    }
'; then
    echo "incomplete or inconsistent probe output (Java exit $rc)" >&2
    rc=2
fi
echo "probe exit status: $rc"
exit "$rc"
