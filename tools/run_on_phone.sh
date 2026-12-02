#!/bin/sh
# *****************************************************************************************************************************
# run_on_phone.sh SERIAL [BUILD_DIR]
# Deterministic Math - runs the arm64 builds of tools/det_math_xbuild.sh (and bench_det_math-arm64 if present) on an
# Android phone over adb: pushes them to /data/local/tmp/detmath/ only, runs them from adb shell, pulls the output
# into BUILD_DIR/phone/, and removes the folder from the phone again. Nothing is installed.
#	SERIAL      adb serial (adb devices), e.g. 100.102.130.28:34621 for wireless debugging
#	BUILD_DIR   det_math_xbuild.sh's OUT_DIR (default: the current folder)
# Author(s): Cory Douthat (prototype drafted with Claude)
# Copyright (c) 2026 Cory Douthat, All Rights Reserved.
# *****************************************************************************************************************************
serial=${1:?usage: run_on_phone.sh SERIAL [BUILD_DIR]}
dir=${2:-.}
adb=${ADB:-$HOME/Android/Sdk/platform-tools/adb}
remote=/data/local/tmp/detmath
set -e
$adb -s "$serial" shell mkdir -p $remote
mkdir -p "$dir/phone"
for exe in "$dir"/clang-bionic-arm64-* "$dir"/types-clang-bionic-arm64-* "$dir"/bench_det_*-arm64*; do
	[ -f "$exe" ] || continue
	case "$exe" in *.txt) continue ;; esac
	name=$(basename "$exe")
	$adb -s "$serial" push "$exe" $remote/$name > /dev/null
	$adb -s "$serial" shell "chmod 755 $remote/$name && cd $remote && ./$name > $name.txt 2>&1; echo exit \$? >> $name.txt"
	$adb -s "$serial" pull $remote/$name.txt "$dir/phone/$name.txt" > /dev/null
	case "$name" in
		bench*) echo "$name: $dir/phone/$name.txt" ;;
		*) echo "$name: $(grep -E '^(PASSED|FAILED)' "$dir/phone/$name.txt"); $(grep -c DIFFERENT "$dir/phone/$name.txt") DIFFERENT; $(grep '^Self-test' "$dir/phone/$name.txt"); ALL $(grep -E 'FP (ALL|templates)' "$dir/phone/$name.txt" | awk '{print $4}' | tr '\n' ' ')" ;;
	esac
done
$adb -s "$serial" shell rm -rf $remote
echo "removed $remote from the phone"
