#!/bin/sh
set -e

scriptdir=$(dirname "$0")

# Heap. The largest database in ft-db-exp2 is nocardia, whose fill needs about 37.4 GiB live:
# 18.0 GiB of long[] buckets (RadixKMerStore:294) + ~4.5 GiB of values + 14.9 GiB for the fill
# Bloom filter at fillBloomFilterFpp=1e-11, all three live at once because FillDBGoal:118
# passes the filter as a constructor argument. 56g matches ft-db-exp2's gs.xmx and leaves a 62 GiB
# machine only ~6 GB for the OS, the JVM's off-heap and the page cache, which is deliberate and
# tight -- see the note beside gs.xmx in ft-db-exp2/pom.xml before raising it further.
# Override per run with GS_XMX if a machine has more or less.
: "${GS_XMX:=56g}"

# The jar: lib/gdist.jar if the build put it there, since gdist has every goal of Genestrip and
# Genestrip-FT and adds its own (gdmatch, primer, ...), otherwise lib/genestrip.jar. GS_JAR names
# another one, e.g. GS_JAR=lib/genestrip.jar to run without gdist.
if [ -z "$GS_JAR" ]; then
  GS_JAR="$scriptdir/../lib/gdist.jar"
  if [ ! -f "$GS_JAR" ]; then
    GS_JAR="$scriptdir/../lib/genestrip.jar"
  fi
fi

# The base directory beside this script, unless the call names one itself: with -d given twice, the
# first would count, and a -d of the call would be ignored.
basedir="$scriptdir/../data"
for arg in "$@"; do
  if [ "$arg" = "-d" ]; then
    basedir=""
  fi
done

if [ -n "$basedir" ]; then
  java -Xmx"$GS_XMX" -jar "$GS_JAR" -d "$basedir" "$@"
else
  java -Xmx"$GS_XMX" -jar "$GS_JAR" "$@"
fi
