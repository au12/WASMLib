#!/usr/bin/env bash
# Build a native program against the native SMLib (made first if it isn't there):
#   tools/native/build.sh [replay] [flags]                 replay.cpp, to profile (e.g. -g for callgrind's source lines)
#   tools/native/build.sh player [flags]                   player.cpp: an app's calls made again
#   tools/native/build.sh player -fsanitize=address        …with kernel and all under AddressSanitizer (build-asan/)
#   tools/native/build.sh filfuzz -fsanitize=address       filfuzz.cpp: fillets of saved parts, at random
set -euo pipefail
cd "$(dirname "$0")/../.."
what=replay
case "${1:-}" in replay|player|filfuzz) what=$1; shift;; esac
dir=build-native flags=""
case " $* " in *" -fsanitize=address "*) dir=build-asan flags="-fsanitize=address -g1 -fno-omit-frame-pointer";; esac
[ -f $dir/build.ninja ] || cmake -B $dir -G Ninja -DCMAKE_BUILD_TYPE=Release -DCMAKE_CXX_FLAGS="$flags"
ninja -C $dir smlib smapi
common=(-std=c++17 -w -DNDEBUG -DNOMINMAX "$@" -Itools/native -Ibind -Ismlib/source/SMLib/inc -Ismlib/source/SM_API/inc)
if [ $what = replay ]; then
  g++ -O2 "${common[@]}" tools/native/replay.cpp $dir/libsmapi.a $dir/libsmlib.a -o $dir/replay
elif [ $what = filfuzz ]; then
  g++ -O1 -g1 "${common[@]}" tools/native/filfuzz.cpp $dir/libsmapi.a $dir/libsmlib.a -o $dir/filfuzz
else
  g++ -O1 -g1 "${common[@]}" tools/native/player.cpp bind/build.cpp bind/objects.cpp bind/step.cpp bind/gen/smapi.gen.cpp \
    $dir/libsmapi.a $dir/libsmlib.a -o $dir/player
fi
echo $dir/$what
