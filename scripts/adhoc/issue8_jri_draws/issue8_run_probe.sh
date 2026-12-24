#!/bin/bash
# Date: 2026-12-23
# Issue: realmarcin/MAK #8 (integer binomial draws read through JRI).
# Purpose: Compile Issue8DrawProbe.java against one MAK jar and run it with real JRI, so the
#          same probe source can be run against the shipped jar, a baseline build and a
#          candidate build. Nothing is mined and no data are read.
# Inputs:  $1 MAK_JAR   jar under test
#          $2 JRI_DIR   directory holding JRI.jar and the JRI native library (rJava/jri)
#          $3 WORK_DIR  new or empty directory outside any git checkout
#          Environment: JAVA_HOME (optional; default: java and javac on PATH),
#          MAK_R_HOME (optional; default /Library/Frameworks/R.framework/Resources).
# Outputs: WORK_DIR/probe-classes (compiled probe only) and the probe log on standard output.
#          Exit status is the probe's: 0 all checks pass, 1 a check failed, 2 probe error;
#          64 or more for a usage, setup or compile error in this script.
# Usage:   issue8_run_probe.sh MAK_JAR JRI_DIR WORK_DIR > probe.log 2>&1
set -euo pipefail
trap 'echo "script error at line $LINENO" >&2; exit 70' ERR

if [ "$#" -ne 3 ]; then
    echo "usage: $0 MAK_JAR JRI_DIR WORK_DIR" >&2
    exit 64
fi
HERE="$(cd "$(dirname "$0")" && pwd)"
MAK_JAR="$(cd "$(dirname "$1")" && pwd)/$(basename "$1")"
JRI_DIR="$(cd "$2" && pwd)"
mkdir -p "$3"
WORK_DIR="$(cd "$3" && pwd)"
PROBE_SRC="$HERE/Issue8DrawProbe.java"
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

unset CLASSPATH LD_LIBRARY_PATH R_LIBS R_LIBS_USER
export R_HOME="${MAK_R_HOME:-/Library/Frameworks/R.framework/Resources}"

CLASSES="$WORK_DIR/probe-classes"
NOSRC="$WORK_DIR/empty-sourcepath"
mkdir -p "$CLASSES" "$NOSRC"

echo "== issue8_run_probe.sh =="
echo "date: $(date -u '+%Y-%m-%dT%H:%M:%SZ')"
echo "sha256 jar under test: $(shasum -a 256 "$MAK_JAR" | cut -d' ' -f1)  $(basename "$MAK_JAR")"
echo "sha256 JRI.jar: $(shasum -a 256 "$JRI_DIR/JRI.jar" | cut -d' ' -f1)"
echo "sha256 probe source: $(shasum -a 256 "$PROBE_SRC" | cut -d' ' -f1)"
"${JAVA_BIN}javac" -version 2>&1

# The class path holds only the jar under test and JRI.jar, and the source path is an empty
# directory, so javac cannot pick up MAK sources and compile shadow copies next to the probe.
"${JAVA_BIN}javac" -nowarn -implicit:none -sourcepath "$NOSRC" \
    -cp "$MAK_JAR:$JRI_DIR/JRI.jar" -d "$CLASSES" "$PROBE_SRC"

STRAY="$(cd "$CLASSES" && find . -type f ! -name 'Issue8DrawProbe*.class')"
if [ -n "$STRAY" ]; then
    echo "unexpected classes next to the probe (class shadowing risk):" >&2
    echo "$STRAY" >&2
    exit 67
fi
echo "probe classes: $(cd "$CLASSES" && find . -type f | sort | tr '\n' ' ')"

cd "$WORK_DIR"
trap - ERR
set +e
"${JAVA_BIN}java" --enable-native-access=ALL-UNNAMED -Djava.library.path="$JRI_DIR" \
    -Dissue8.expected.jar="$MAK_JAR" \
    -cp "$CLASSES:$MAK_JAR:$JRI_DIR/JRI.jar" DataMining.Issue8DrawProbe
rc=$?
set -e
echo "probe exit status: $rc"
exit "$rc"
