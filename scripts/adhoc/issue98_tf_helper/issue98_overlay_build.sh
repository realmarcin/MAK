#!/bin/bash
# Date: 2026-12-28
# Issue: realmarcin/MAK #98 (the TF helper never ends the process with status 0 and never
#        returns a made-up score).
# Purpose: Scoped overlay build for testing one source revision without the full ant build.
#          It compiles a fixed set of classes from an exported source tree against the classes
#          in an existing MAK jar plus JRI.jar, and writes a copy of that jar with those classes
#          replaced. This is NOT a clean rebuild: every other class comes unchanged from the
#          existing jar. Run it identically on an export of the base revision and of the
#          candidate revision to compare them.
#          Class set: that of the issue 77 build (MoveParams, Miner, MinerFast, ComputeCrit,
#          RunMiner, RunMinerFast, RunMinerSeries, MinerFailure, BootBlocks, EvaluateAllStarts,
#          ListMergeMembers, ListMergeMembersPreComputed, TreeMergeMembers, util/ScoreBlocks,
#          util/ScoreMergedPairs and MakeNull under DataMining/, and util/StrictFile), the
#          three classes the issue 54 build added (Parameters, RunMinerBack and
#          RunMinerBackFast under DataMining/), the two the issue 99 build added
#          (InterPolateNulls and MAKflow under DataMining/), the two this issue adds:
#          TFCrit and func/AnnotateSet under DataMining/, and the three issue 24 added:
#          ObtainNullValues, Criterion and InitRandVar under DataMining/. It needs a source tree that has
#          util/StrictFile.java (master ebad6db9 or later). Any class file outside this set
#          stops the build; the two miners and TFCrit, which has the class of its result,
#          compile to two class files each, every other class to one.
# Inputs:  $1 SRC_DIR   exported source tree (for example from git archive), not modified
#          $2 BASE_JAR  existing MAK jar that supplies all other classes, not modified
#          $3 JRI_JAR   JRI.jar
#          $4 WORK_DIR  new or empty directory outside any git checkout
#          $5 OUT_NAME  file name for the jar written into WORK_DIR
#          Environment: JAVA_HOME (optional; default: javac and jar on PATH).
# Outputs: WORK_DIR/classes (the recompiled classes), WORK_DIR/OUT_NAME (overlay jar), and a
#          build log with sha256 sums on standard output. Exit status 0 on success, 64 or more
#          for a usage, setup, compile or verification error.
# Usage:   issue98_overlay_build.sh SRC_DIR BASE_JAR JRI_JAR WORK_DIR OUT_NAME > build.log 2>&1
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
# names are relative to DataMining/
NAMES="MoveParams Miner MinerFast ComputeCrit RunMiner RunMinerFast RunMinerSeries MinerFailure"
NAMES="$NAMES BootBlocks EvaluateAllStarts ListMergeMembers ListMergeMembersPreComputed TreeMergeMembers util/ScoreBlocks util/ScoreMergedPairs"
NAMES="$NAMES MakeNull Parameters RunMinerBack RunMinerBackFast InterPolateNulls MAKflow TFCrit func/AnnotateSet"
# the lookup of the null tables and the criterion labels (issue 24)
NAMES="$NAMES ObtainNullValues Criterion InitRandVar"
# the one class outside DataMining/, relative to the source root
EXTRA="util/StrictFile"
SOURCES=()
for n in $NAMES; do
    [ -f "$SRC_DIR/DataMining/$n.java" ] || { echo "no source: DataMining/$n.java" >&2; exit 65; }
    SOURCES+=("$SRC_DIR/DataMining/$n.java")
done
[ -f "$SRC_DIR/$EXTRA.java" ] || { echo "no source: $EXTRA.java" >&2; exit 65; }
SOURCES+=("$SRC_DIR/$EXTRA.java")
if unzip -l "$BASE_JAR" | awk '{print $4}' | grep -Fxq "$EXTRA.class"; then
    echo "the base jar already holds $EXTRA.class; this build expects to add it" >&2
    exit 65
fi

echo "== issue98_overlay_build.sh (scoped overlay build, not a clean rebuild) =="
echo "date: $(date -u '+%Y-%m-%dT%H:%M:%SZ')"
echo "class set: $NAMES $EXTRA"
echo "sha256 base jar: $(shasum -a 256 "$BASE_JAR" | cut -d' ' -f1)"
echo "sha256 JRI.jar: $(shasum -a 256 "$JRI_JAR" | cut -d' ' -f1)"
for n in $NAMES; do
    echo "sha256 source: $(shasum -a 256 "$SRC_DIR/DataMining/$n.java" | cut -d' ' -f1)  DataMining/$n.java"
done
echo "sha256 source: $(shasum -a 256 "$SRC_DIR/$EXTRA.java" | cut -d' ' -f1)  $EXTRA.java"
"${JAVA_BIN}javac" -version 2>&1

# Empty source path and -implicit:none: only the named sources are compiled; every other type
# is resolved from the classes in the base jar.
"${JAVA_BIN}javac" -nowarn -implicit:none -sourcepath "$NOSRC" \
    -cp "$BASE_JAR:$JRI_JAR" -d "$CLASSES" "${SOURCES[@]}"

PATTERN="^\\./(DataMining/($(echo "$NAMES" | tr ' ' '|'))(\\\$[^/]*)?|$EXTRA)\\.class\$"
STRAY="$(cd "$CLASSES" && find . -type f | grep -Ev "$PATTERN" || true)"
if [ -n "$STRAY" ]; then
    echo "unexpected compiled classes:" >&2
    echo "$STRAY" >&2
    exit 67
fi
for n in $NAMES; do
    [ -f "$CLASSES/DataMining/$n.class" ] || { echo "not compiled: DataMining/$n.class" >&2; exit 67; }
done
[ -f "$CLASSES/$EXTRA.class" ] || { echo "not compiled: $EXTRA.class" >&2; exit 67; }
if [ -n "$(cd "$CLASSES" && find . -type f -name 'MakeNull$*')" ]; then
    echo "MakeNull compiled to more than one class file" >&2
    exit 67
fi
echo "recompiled classes:"
(cd "$CLASSES" && find . -type f | LC_ALL=C sort | while read -r c; do echo "  $(shasum -a 256 "$c" | cut -d' ' -f1)  $c"; done)

cp "$BASE_JAR" "$OUT_JAR"
"${JAVA_BIN}jar" uf "$OUT_JAR" -C "$CLASSES" DataMining -C "$CLASSES" util
(cd "$CLASSES" && find . -type f | sed 's|^\./||' | LC_ALL=C sort) | while read -r c; do
    n="$(unzip -l "$OUT_JAR" | awk '{print $4}' | grep -Fxc "$c" || true)"
    if [ "$n" != 1 ] || [ "$(unzip -p "$OUT_JAR" "$c" | shasum -a 256 | cut -d' ' -f1)" != "$(shasum -a 256 "$CLASSES/$c" | cut -d' ' -f1)" ]; then
        echo "overlay jar does not hold exactly the recompiled $c" >&2
        exit 68
    fi
done
echo "overlay jar holds exactly one copy of each recompiled class, byte-identical to WORK_DIR/classes"
echo "sha256 overlay jar: $(shasum -a 256 "$OUT_JAR" | cut -d' ' -f1)  $(basename "$OUT_JAR")"
echo "sha256 base jar after build: $(shasum -a 256 "$BASE_JAR" | cut -d' ' -f1)"
