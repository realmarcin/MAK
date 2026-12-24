#!/bin/bash
# Date: 2026-12-23
# Issue: realmarcin/MAK #8 (integer binomial draws read through JRI).
# Purpose: Scoped overlay build for testing one source revision without the full ant build.
#          It compiles only DataMining/MoveParams.java, Miner.java and MinerFast.java from an
#          exported source tree against the classes in an existing MAK jar plus JRI.jar, and
#          writes a copy of that jar with those classes replaced. This is NOT a clean rebuild:
#          every other class comes unchanged from the existing jar. Run it identically on an
#          export of the base revision and of the candidate revision to compare them.
# Inputs:  $1 SRC_DIR   exported source tree (for example from git archive), not modified
#          $2 BASE_JAR  existing MAK jar that supplies all other classes, not modified
#          $3 JRI_JAR   JRI.jar
#          $4 WORK_DIR  new or empty directory outside any git checkout
#          $5 OUT_NAME  file name for the jar written into WORK_DIR
#          Environment: JAVA_HOME (optional; default: javac and jar on PATH).
# Outputs: WORK_DIR/classes (the recompiled classes), WORK_DIR/OUT_NAME (overlay jar), and a
#          build log with sha256 sums on standard output.
# Usage:   issue8_overlay_build.sh SRC_DIR BASE_JAR JRI_JAR WORK_DIR OUT_NAME > build.log 2>&1
set -euo pipefail
trap 'echo "script error at line $LINENO" >&2; exit 70' ERR

if [ "$#" -ne 5 ]; then
    echo "usage: $0 SRC_DIR BASE_JAR JRI_JAR WORK_DIR OUT_NAME" >&2
    exit 64
fi
SRC_DIR="$(cd "$1" && pwd)"
BASE_JAR="$(cd "$(dirname "$2")" && pwd)/$(basename "$2")"
JRI_JAR="$(cd "$(dirname "$3")" && pwd)/$(basename "$3")"
mkdir -p "$4"
WORK_DIR="$(cd "$4" && pwd)"
OUT_JAR="$WORK_DIR/$5"
JAVA_BIN="${JAVA_HOME:+$JAVA_HOME/bin/}"
command -v "${JAVA_BIN}javac" >/dev/null || { echo "no javac at ${JAVA_BIN}javac; set JAVA_HOME to a JDK" >&2; exit 65; }

[ -f "$BASE_JAR" ] || { echo "no jar: $BASE_JAR" >&2; exit 65; }
[ -f "$JRI_JAR" ] || { echo "no jar: $JRI_JAR" >&2; exit 65; }
if git -C "$WORK_DIR" rev-parse --is-inside-work-tree >/dev/null 2>&1; then
    echo "WORK_DIR is inside a git checkout; build outputs must stay outside: $WORK_DIR" >&2
    exit 66
fi
if [ -n "$(ls -A "$WORK_DIR")" ]; then
    echo "WORK_DIR is not empty: $WORK_DIR" >&2
    exit 66
fi

unset CLASSPATH
CLASSES="$WORK_DIR/classes"
NOSRC="$WORK_DIR/empty-sourcepath"
mkdir -p "$CLASSES" "$NOSRC"
SOURCES=("$SRC_DIR/DataMining/MoveParams.java" "$SRC_DIR/DataMining/Miner.java" "$SRC_DIR/DataMining/MinerFast.java")

echo "== issue8_overlay_build.sh (scoped overlay build, not a clean rebuild) =="
echo "date: $(date -u '+%Y-%m-%dT%H:%M:%SZ')"
echo "sha256 base jar: $(shasum -a 256 "$BASE_JAR" | cut -d' ' -f1)"
echo "sha256 JRI.jar: $(shasum -a 256 "$JRI_JAR" | cut -d' ' -f1)"
for f in "${SOURCES[@]}"; do
    echo "sha256 source: $(shasum -a 256 "$f" | cut -d' ' -f1)  DataMining/$(basename "$f")"
done
"${JAVA_BIN}javac" -version 2>&1

# Empty source path and -implicit:none: only the three named sources are compiled; every other
# type is resolved from the classes in the base jar.
"${JAVA_BIN}javac" -nowarn -implicit:none -sourcepath "$NOSRC" \
    -cp "$BASE_JAR:$JRI_JAR" -d "$CLASSES" "${SOURCES[@]}"

STRAY="$(cd "$CLASSES" && find . -type f | grep -Ev '^\./DataMining/(MoveParams|Miner|MinerFast)(\$[^/]*)?\.class$' || true)"
if [ -n "$STRAY" ]; then
    echo "unexpected compiled classes:" >&2
    echo "$STRAY" >&2
    exit 67
fi
echo "recompiled classes:"
(cd "$CLASSES" && find . -type f | sort | while read -r c; do echo "  $(shasum -a 256 "$c" | cut -d' ' -f1)  $c"; done)

cp "$BASE_JAR" "$OUT_JAR"
"${JAVA_BIN}jar" uf "$OUT_JAR" -C "$CLASSES" DataMining
(cd "$CLASSES" && find . -type f | sed 's|^\./||' | sort) | while read -r c; do
    n="$(unzip -l "$OUT_JAR" | awk '{print $4}' | grep -Fxc "$c" || true)"
    if [ "$n" != 1 ] || [ "$(unzip -p "$OUT_JAR" "$c" | shasum -a 256 | cut -d' ' -f1)" != "$(shasum -a 256 "$CLASSES/$c" | cut -d' ' -f1)" ]; then
        echo "overlay jar does not hold exactly the recompiled $c" >&2
        exit 68
    fi
done
echo "overlay jar holds exactly one copy of each recompiled class, byte-identical to WORK_DIR/classes"
echo "sha256 overlay jar: $(shasum -a 256 "$OUT_JAR" | cut -d' ' -f1)  $(basename "$OUT_JAR")"
echo "sha256 base jar after build: $(shasum -a 256 "$BASE_JAR" | cut -d' ' -f1)"
