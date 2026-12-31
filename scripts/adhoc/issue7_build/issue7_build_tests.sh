#!/bin/bash
# Date: 2026-12-30
# Issue: realmarcin/MAK #7 (a build that works on any machine)
# Purpose: Tests MAK_build/build.sh of one commit in clones of its own: the same bytes from every
#          build, nothing written outside the output directory, what the manifest says, and the
#          message and the status of every failure.
# Inputs:  $1 REPO      a git clone or URL that has the commit, only read
#          $2 COMMIT    the commit to build
#          $3 JRI_JAR   JRI.jar
#          $4 WORK_DIR  new or empty directory outside any git checkout
#          Environment: JAVA_HOME, a JDK
# Outputs: one PASS or FAIL line per check and a total on standard output; under WORK_DIR the
#          clones, the builds and a log per build. Exit status: 0 all checks pass, 1 a check
#          failed, 64 or more for a usage or setup error in this script.
# Usage:   issue7_build_tests.sh REPO COMMIT JRI_JAR WORK_DIR > tests.log 2>&1
set -uo pipefail
unset CDPATH
[ "$#" -eq 4 ] && [ -x "${JAVA_HOME:-}/bin/javac" ] || { echo "usage: JAVA_HOME=JDK $0 REPO COMMIT JRI_JAR WORK_DIR" >&2; exit 64; }
mkdir -p "$4" && WORK="$(cd "$4" && pwd -P)" && [ -z "$(ls -A "$WORK")" ] || { echo "WORK_DIR is not empty" >&2; exit 66; }
if command -v shasum > /dev/null; then HASH="shasum -a 256"; elif command -v sha256sum > /dev/null; then HASH=sha256sum
else echo "neither shasum nor sha256sum is here, and the tests compare bytes with one of them" >&2; exit 69; fi
JRI="$3"; COMMIT="$2"; pass=0; bad=0
check() { if eval "$2"; then pass=$((pass+1)); echo "PASS $1"; else bad=$((bad+1)); echo "FAIL $1 [$(tail -2 "$WORK/last.log" 2> /dev/null | tr '\n' ' ' | cut -c1-300)]"; fi; }
sha() { $HASH "$1" | cut -d' ' -f1; }
# the last build ended well and its jar has the bytes of the first
same() { [ $rc -eq 0 ] && [[ "$A" =~ ^[0-9a-f]{64}$ ]] && [ "$(sha "$1/MAK.jar")" = "$A" ]; }
manifest() { unzip -p "$1/MAK.jar" META-INF/MANIFEST.MF | sed -n "s/^$2: //p"; }
clone() { git clone -q "$REPO" "$WORK/$1" && git -C "$WORK/$1" checkout -q "$COMMIT" || { echo "no clone of $COMMIT" >&2; exit 65; }; }
# build CHECKOUT OUTPUT [JRI_JAR]: status in rc, messages in last.log
build() { bash "$WORK/$1/MAK_build/build.sh" "${3:-$JRI}" "$2" > "$WORK/last.log" 2>&1; rc=$?; }
said() { grep -qF -- "$1" "$WORK/last.log"; }
state() { (cd "$WORK/$1" && git rev-parse HEAD && git status --porcelain --ignored && find . -type f -print0 | LC_ALL=C sort -z | xargs -0 $HASH && find . | LC_ALL=C sort); }
REPO="$1"; [ -d "$1" ] && REPO="$(cd "$1" && pwd -P)"

echo "== 1. The same bytes from every build =="
clone one; clone "two of them"; COMMIT="$(git -C "$WORK/one" rev-parse HEAD)"
state one > "$WORK/before" && grep -qE '^[0-9a-f]{64} ' "$WORK/before" || { echo "the files of the clone have no hashes" >&2; exit 70; }
build one "$WORK/out"; A="$(sha "$WORK/out/MAK.jar")"
check "a build in a fresh clone ends with status 0" 'same "$WORK/out" && [ -s "$WORK/out/MAK.jar" ]'
state one > "$WORK/after"; rc=$?
check "the clone is as before: commit, status, every file, also in .git" '[ $rc -eq 0 ] && cmp -s "$WORK/before" "$WORK/after"'
echo "sha256 $A  MAK.jar of $COMMIT"; sed 's/^/  /' "$WORK/last.log"
(umask 077; export TZ=Asia/Tokyo LANG=de_DE.UTF-8 CLASSPATH="$WORK/out/MAK.jar" JAVA_TOOL_OPTIONS=-Dfile.encoding=ISO-8859-1; cd /; build "two of them" "$WORK/out é 2"; exit $rc); rc=$?
check "another clone and output directory with a space, an accent, another time zone, language, umask and CLASSPATH: the same bytes" 'same "$WORK/out é 2"'
chmod -R a-w "$WORK/one"; build one "$WORK/out3"; chmod -R u+w "$WORK/one"
check "a checkout that cannot be written to: the same bytes" 'same "$WORK/out3"'
touch "$WORK/one/README.md"; echo more >> "$WORK/one/README.md"; mkdir "$WORK/one/MAK_example"; echo x > "$WORK/one/MAK_example/run.sh"; build one "$WORK/out4"
check "a changed README and the unpacked example: the same bytes" 'same "$WORK/out4"'
(cd "$WORK"; export CDPATH="$WORK"; bash one/MAK_build/build.sh "$JRI" "$WORK/out5" > last.log 2>&1); rc=$?
check "CDPATH is set and the path to the script is relative: the same bytes" 'same "$WORK/out5"'

echo "== 2. What is in the jar =="
check "the manifest names the commit" '[ "$(manifest "$WORK/out" Source-Commit)" = "$COMMIT" ]'
J="$("$JAVA_HOME/bin/java" -XshowSettings:properties -version 2>&1 | sed -n 's/^ *java.runtime.version = //p')"
check "the manifest names the JDK" 'manifest "$WORK/out" Created-By | grep -qF "$J ("'
(cd "$WORK/out/classes" && find . -name '*.class' | while read -r c; do echo "$(od -An -j6 -N2 -t u1 "$c" | tr -s ' ')"; done) | sort | uniq -c > "$WORK/versions"
check "every class is for Java 8" '[ "$(wc -l < "$WORK/versions" | tr -d " ")" = 1 ] && grep -q " 0 52 *$" "$WORK/versions"'
(cd "$WORK/one" && git ls-files 'DataMining/*.java' 'bioobj/*.java' 'dialog/*.java' 'dtype/*.java' 'mathy/*.java' 'util/*.java' | sed 's/java$/class/' | LC_ALL=C sort) > "$WORK/wanted"
unzip -Z1 "$WORK/out/MAK.jar" | LC_ALL=C sort > "$WORK/entries"
check "every source has its class in the jar" '[ -s "$WORK/wanted" ] && [ -z "$(LC_ALL=C comm -23 "$WORK/wanted" "$WORK/entries")" ]'
check "nothing else is in the jar but inner classes, the second class of FactorialPoorMans.java and the manifest" '[ "$(LC_ALL=C comm -13 "$WORK/wanted" "$WORK/entries" | grep -v "\$.*\.class$" | tr "\n" " ")" = "META-INF/MANIFEST.MF mathy/DecInteger.class " ]'

echo "== 3. A tree that is not the commit =="
marked() { [ $rc -eq 0 ] && [ "$(manifest "$1" Source-Commit)" = "$COMMIT-modified" ] && said "$2"; }
S="$WORK/two of them"
echo "// changed" >> "$S/util/TextFile.java"; build "two of them" "$WORK/m1"; check "a changed source: marked, and the file is named" 'marked "$WORK/m1" util/TextFile.java'
git -C "$S" checkout -q -- util; echo "class Extra {}" > "$S/util/Extra.java"; build "two of them" "$WORK/m2"; check "a source that is not in git: marked" 'marked "$WORK/m2" util/Extra.java'
echo "util/Extra.java" >> "$S/.git/info/exclude"; build "two of them" "$WORK/m3"; check "a source that git ignores: marked" 'marked "$WORK/m3" util/Extra.java'
rm "$S/util/Extra.java"; echo "# changed" >> "$S/MAK_build/build.sh"; build "two of them" "$WORK/m4"; check "a changed build script: marked" 'marked "$WORK/m4" MAK_build/build.sh'
git -C "$S" checkout -q -- MAK_build; git -C "$S" mv util/ListstoPairs.java util/ListstoPairs.off; build "two of them" "$WORK/m7"
check "a source renamed to another ending, and the rename staged: marked" 'marked "$WORK/m7" util/ListstoPairs.java'
git -C "$S" mv util/ListstoPairs.off util/ListstoPairs.java
(export GIT_TEST_ASSUME_DIFFERENT_OWNER=1 GIT_CONFIG_GLOBAL=/dev/null; build "two of them" "$WORK/m8"; exit $rc); rc=$?
check "git refuses the checkout, which belongs to another user: the commit is unknown, and the message of git says why" '[ $rc -eq 0 ] && [ "$(manifest "$WORK/m8" Source-Commit)" = unknown ] && said "will be \"unknown\"" && said "dubious ownership"'
mkdir "$WORK/export"; git -C "$S" archive HEAD | tar xf - -C "$WORK/export"
build export "$WORK/m5"; check "a copy without git: the commit is unknown" '[ $rc -eq 0 ] && [ "$(manifest "$WORK/m5" Source-Commit)" = unknown ]'
mkdir "$S/inner"; cp -R "$WORK/export/." "$S/inner"; build "two of them/inner" "$WORK/m6"; check "a copy inside another checkout: the commit is unknown" '[ $rc -eq 0 ] && [ "$(manifest "$WORK/m6" Source-Commit)" = unknown ]'
rm -rf "$S/inner"

echo "== 4. Failures =="
none() { [ ! -e "$1/MAK.jar" ]; }
bash "$S/MAK_build/build.sh" > "$WORK/last.log" 2>&1; rc=$?; check "no arguments: status 64 and the usage" '[ $rc -eq 64 ] && said "usage: bash MAK_build/build.sh JRI_JAR OUTPUT_DIR"'
mkdir "$WORK/nojdk"; (JAVA_HOME="$WORK/nojdk"; build "two of them" "$WORK/f1"; exit $rc); rc=$?
check "JAVA_HOME without a JDK: status 65 and a message that names it" '[ $rc -eq 65 ] && said "no JDK 9 or later" && said "JAVA_HOME is $WORK/nojdk" && [ ! -e "$WORK/f1" ]'
mkdir "$WORK/path"; for t in bash dirname git sed grep ls; do ln -s "$(command -v $t)" "$WORK/path/$t"; done
(unset JAVA_HOME; PATH="$WORK/path"; build "two of them" "$WORK/f2"; exit $rc); rc=$?
check "no JDK at all: status 65 and a message" '[ $rc -eq 65 ] && said "no JDK 9 or later" && said "JAVA_HOME is not set" && [ ! -e "$WORK/f2" ]'
build "two of them" "$WORK/f3" "$WORK/JRI.jar"; check "no JRI.jar: status 65, the path, and where to find it" '[ $rc -eq 65 ] && said "no JRI.jar at $WORK/JRI.jar" && said "system.file" && [ ! -e "$WORK/f3" ]'
build "two of them" "$WORK/f4" "$WORK/out/MAK.jar"; check "a jar that is not JRI.jar: status 65" '[ $rc -eq 65 ] && said "is not JRI.jar" && [ ! -e "$WORK/f4" ]'
echo "broken" >> "$S/dtype/DDouble.java"; build "two of them" "$WORK/f5"
check "a source with an error: status 67, the file and line, no jar" '[ $rc -eq 67 ] && said "dtype/DDouble.java:" && said "javac did not compile the sources" && none "$WORK/f5" && [ -z "$(ls -A "$WORK/f5")" ]'
git -C "$S" checkout -q -- dtype; build "two of them" "$WORK/f5"; check "the same output directory after the error is corrected: the same bytes" 'same "$WORK/f5"'
build "two of them" "$WORK/f5"; check "an output directory that is not empty: status 66, and the jar in it stays" '[ $rc -eq 66 ] && said "is not empty" && [ "$(sha "$WORK/f5/MAK.jar")" = "$A" ]'
mkdir -p "$WORK/hidden/classes"; echo mine > "$WORK/hidden/MAK.jar"; echo mine > "$WORK/hidden/classes/a"; chmod 300 "$WORK/hidden"; build "two of them" "$WORK/hidden"; chmod 700 "$WORK/hidden"
check "an output directory that cannot be listed: status 66, and the files in it stay" '[ $rc -eq 66 ] && said "cannot be listed" && [ "$(cat "$WORK/hidden/MAK.jar" "$WORK/hidden/classes/a" | tr "\n" " ")" = "mine mine " ] && [ "$(find "$WORK/hidden" -type f | wc -l | tr -d " ")" = 2 ]'
build "two of them" "$S/new/out"; check "an output directory inside the checkout: status 66, and it is not made" '[ $rc -eq 66 ] && said "is inside the checkout" && [ ! -e "$S/new" ]'
mkdir "$WORK/closed"; chmod a-w "$WORK/closed"; build "two of them" "$WORK/closed/out"; check "an output directory that cannot be made: status 66" '[ $rc -eq 66 ] && said "cannot make the output directory"'
chmod u+w "$WORK/closed"
check "the clone is as in the commit after all this" '[ -z "$(git -C "$S" status --porcelain --ignored)" ]'
echo "ISSUE7 BUILD TOTAL pass=$pass fail=$bad"
[ "$bad" -eq 0 ]
