#!/bin/sh
# *****************************************************************************************************************************
# det_math_xbuild.sh OUT_DIR
# Deterministic Math - test_det_math built with every compiler / C library / flag combination on this machine, each
# run (the arm64 ones are only built: tools/run_on_phone.sh runs them), one line per build: the fingerprint result.
#	g++ (glibc, libstdc++) -O0 / -O2 / -O3, with -ffp-contract=off; and without it, with -mfma, -march=native
#	the Android NDK's clang: x86-64 glibc, x86-64 bionic (static, runs on Linux), arm64 bionic (static, for the phone)
# Environment: NDK (default ~/Android/Sdk/ndk/29.0.14206865), API (default 28).
# Author(s): Cory Douthat (prototype drafted with Claude)
# Copyright (c) 2026 Cory Douthat, All Rights Reserved.
# *****************************************************************************************************************************
out=${1:?usage: det_math_xbuild.sh OUT_DIR}
root=$(cd "$(dirname "$0")/.." && pwd)
ndk=${NDK:-$HOME/Android/Sdk/ndk/29.0.14206865}
api=${API:-28}
clang=$ndk/toolchains/llvm/prebuilt/linux-x86_64/bin/clang++
src="$root/tests/test_det_math.cpp"
mkdir -p "$out"

# build NAME COMPILER FLAGS... ; runs it unless it is an arm64 build
build()
{
	name=$1; cxx=$2; shift 2
	if ! $cxx -std=c++20 -I"$root/src" "$@" "$src" -o "$out/$name" -pthread 2> "$out/$name.build.txt"; then
		echo "$name: BUILD FAILED ($(head -c 300 "$out/$name.build.txt" | tr '\n' ' '))"
		return
	fi
	case "$name" in
		*arm64*) echo "$name: built (run on the phone)"; return ;;
	esac
	"$out/$name" > "$out/$name.txt" 2>&1
	res=$(grep -E "^(PASSED|FAILED)" "$out/$name.txt")
	diff=$(grep -c "DIFFERENT" "$out/$name.txt")
	self=$(grep "^Self-test" "$out/$name.txt")
	all=$(grep "FP ALL" "$out/$name.txt" | awk '{print $4}' | tr '\n' ' ')
	echo "$name: $res; $diff fingerprints DIFFERENT; $self; ALL $all"
}

for o in 0 2 3; do build gcc-O$o g++ -O$o -ffp-contract=off; done
build gcc-O2-nocontractflag g++ -O2
build gcc-O3-mfma-nocontractflag g++ -O3 -mfma
build gcc-O3-mfma g++ -O3 -mfma -ffp-contract=off
build gcc-O3-native g++ -O3 -march=native -ffp-contract=off
build gcc-O3-native-fast-contract g++ -O3 -march=native -ffp-contract=fast
for o in 0 3; do build clang-glibc-O$o "$clang" --target=x86_64-linux-gnu -O$o -ffp-contract=off; done
build clang-glibc-O3-mfma "$clang" --target=x86_64-linux-gnu -O3 -mfma -ffp-contract=off
build clang-glibc-O3-mfma-default "$clang" --target=x86_64-linux-gnu -O3 -mfma
build clang-glibc-O3-mfma-fast "$clang" --target=x86_64-linux-gnu -O3 -mfma -ffp-contract=fast
for o in 0 3; do build clang-bionic-x86_64-O$o "$clang" --target=x86_64-linux-android$api -static -O$o -ffp-contract=off; done
build clang-bionic-x86_64-O3-native "$clang" --target=x86_64-linux-android$api -static -O3 -march=native -ffp-contract=off
for o in 0 3; do build clang-bionic-arm64-O$o "$clang" --target=aarch64-linux-android$api -static -O$o -ffp-contract=off; done
build clang-bionic-arm64-O3-default "$clang" --target=aarch64-linux-android$api -static -O3
build clang-bionic-arm64-O3-fast "$clang" --target=aarch64-linux-android$api -static -O3 -ffp-contract=fast
