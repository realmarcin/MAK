#!/bin/bash
# Builds MAK.jar from the Java sources of this checkout.
#
# Usage:   bash MAK_build/build.sh JRI_JAR OUTPUT_DIR
#          JRI_JAR     JRI.jar of the R package rJava; R prints its directory with
#                      system.file("jri", package="rJava")
#          OUTPUT_DIR  a new or empty directory outside this checkout
# Needs:   a JDK, version 9 or later: that of JAVA_HOME if it is set, or else javac on the PATH.
# Writes:  OUTPUT_DIR/MAK.jar and OUTPUT_DIR/classes, and nothing anywhere else.
#          The classes are made for Java 8. The manifest names the commit and the JDK. A commit is
#          marked "-modified" when a Java source or this script is not as in the commit, and is
#          "unknown" when this directory is not a git checkout, or when git does not answer for it,
#          and then its message is printed. The same commit gives the same bytes with the same JDK:
#          the files have a fixed order, carry the date of the commit, and are stored without
#          compression, which depends on the zlib of the machine.
# Status:  0 when the jar is there; 64 wrong use, 65 no JDK or no JRI.jar, 66 unsuitable output
#          directory, 67 a source does not compile, 70 anything else. No jar is left after an error.
set -euo pipefail
export GIT_OPTIONAL_LOCKS=0
unset CDPATH CLASSPATH JAVA_TOOL_OPTIONS JDK_JAVAC_OPTIONS _JAVA_OPTIONS

OUT=
# OUT was empty when it was set, so everything of these names in it was made here
clean() { [ -z "$OUT" ] || rm -rf "$OUT/classes" "$OUT/none" "$OUT/sources" "$OUT/entries" "$OUT/MAK.jar.part"; }
fail() { trap - ERR; clean; echo "build.sh: $2" >&2; exit "$1"; }
trap 'fail 70 "error at line $LINENO, no jar was made"' ERR

[ "$#" -eq 2 ] || fail 64 "usage: bash MAK_build/build.sh JRI_JAR OUTPUT_DIR"
ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd -P)"
PACKAGES="DataMining bioobj dialog dtype mathy util"

# the JDK; macOS has a /usr/bin/javac that only says that there is none, so javac has to answer
BIN="${JAVA_HOME:+$JAVA_HOME/bin/}"
FROM="${JAVA_HOME:+JAVA_HOME is $JAVA_HOME}"
JDK="$("${BIN}javac" -J-XshowSettings:properties -version 2>&1)" && "${BIN}jar" --version > /dev/null 2>&1 ||
    fail 65 "no JDK 9 or later: ${BIN}javac or ${BIN}jar does not run (${FROM:-JAVA_HOME is not set}). Install a JDK, or set JAVA_HOME to one"
property() { printf '%s\n' "$JDK" | sed -n "s/^ *$1 = //p" | head -1 | cut -c1-40; }
JDK_NAME="$(property java.runtime.version) ($(property java.vendor))"

[ -f "$1" ] || fail 65 "no JRI.jar at $1. The R package rJava has it, in the directory system.file(\"jri\", package=\"rJava\")"
JRI_JAR="$(cd "$(dirname "$1")" && pwd -P)/$(basename "$1")"
"${BIN}jar" tf "$JRI_JAR" 2> /dev/null | grep -x 'org/rosuda/JRI/Rengine.class' > /dev/null || fail 65 "$1 is not JRI.jar: it has no class org.rosuda.JRI.Rengine"

# the output directory; look where it would be before making it
near="$2"
while [ ! -d "$near" ]; do near="$(dirname "$near")"; done
REAL="$(cd "$near" && pwd -P)" || fail 66 "cannot enter the directory $near, so the output directory $2 cannot be used"
case "$REAL/" in "$ROOT"/*) fail 66 "the output directory $2 is inside the checkout $ROOT" ;; esac
mkdir -p "$2" || fail 66 "cannot make the output directory $2"
HELD="$(ls -A "$2")" || fail 66 "the output directory $2 cannot be listed, so it may hold files"
[ -z "$HELD" ] || fail 66 "the output directory $2 is not empty"
OUT="$(cd "$2" && pwd -P)"

# the commit; a checkout of something else around this directory does not count
cd "$ROOT"
find $PACKAGES -name '*.java' | LC_ALL=C sort > "$OUT/sources"
COMMIT=unknown
STAMP=202001010000.00
if [ "$(git rev-parse --verify --quiet HEAD > /dev/null 2>&1 && git rev-parse --show-toplevel 2> /dev/null || true)" = "$ROOT" ]; then
    COMMIT="$(git rev-parse HEAD)"
    STAMP="$(TZ=UTC0 git show -s --date=format-local:%Y%m%d%H%M.%S --format=%cd HEAD)"
    # against the commit and not the index: the files that differ, and the sources that only one of the two has
    DIFFER="$(git -c core.quotePath=off diff --name-only --no-renames HEAD -- $PACKAGES MAK_build/build.sh | sed -n -E '/\.(java|sh)"?$/p')"
    ONE_SIDE="$(git -c core.quotePath=off ls-tree -r --name-only HEAD -- $PACKAGES | sed -n '/\.java"*$/p' | LC_ALL=C sort | LC_ALL=C comm -3 - "$OUT/sources" | tr -d '\t')"
    CHANGED="$(printf '%s\n' "$DIFFER" "$ONE_SIDE" | sed '/^$/d' | LC_ALL=C sort -u)"
    if [ -n "$CHANGED" ]; then
        COMMIT="$COMMIT-modified"
        printf 'build.sh: not as in the commit, so the jar is marked "-modified":\n%s\n' "$CHANGED" >&2
    fi
elif [ -e .git ]; then
    printf 'build.sh: git does not answer for this checkout, so the commit in the jar will be "unknown":\n%s\n' "$(git rev-parse --show-toplevel HEAD 2>&1 || true)" >&2
fi

mkdir -p "$OUT/classes/META-INF" "$OUT/none"
echo "commit $COMMIT"
echo "JDK $JDK_NAME"
echo "JRI.jar $JRI_JAR$(sed -n 's/^Version: /, rJava /p' "$(dirname "$JRI_JAR")/../DESCRIPTION" 2> /dev/null || true)"
echo "$(wc -l < "$OUT/sources" | tr -d ' ') sources"
"${BIN}javac" --release 8 -g -nowarn -Xlint:-options -proc:none -encoding UTF-8 -implicit:none -sourcepath "$OUT/none" \
    -cp "$JRI_JAR" -d "$OUT/classes" "@$OUT/sources" ||
    fail 67 "javac did not compile the sources; its messages are above. No jar was made"

cd "$OUT/classes"
printf 'Manifest-Version: 1.0\nCreated-By: %s\nSource-Commit: %s\n' "$JDK_NAME" "$COMMIT" > META-INF/MANIFEST.MF
{ echo META-INF/MANIFEST.MF; find $PACKAGES -name '*.class' | LC_ALL=C sort; } > "$OUT/entries"
find . -type f -exec env TZ=UTC0 touch -t "$STAMP" {} +
"${BIN}jar" -J-Duser.timezone=UTC -c -M -0 -f "$OUT/MAK.jar.part" "@$OUT/entries"
rm -r "$OUT/none" "$OUT/sources" "$OUT/entries"
mv "$OUT/MAK.jar.part" "$OUT/MAK.jar"
echo "made $OUT/MAK.jar with $(find . -name '*.class' | wc -l | tr -d ' ') classes"
