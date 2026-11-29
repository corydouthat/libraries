#!/usr/bin/env python3
# *****************************************************************************************************************************
# det_math_expected.py
# Deterministic Math - writes the fingerprints printed by test_det_math ("FP name type hash" lines, from stdin) into
# tests/test_det_math.cpp's EXPECTED table. Use after a deliberate change to a function's results.
#	./test_det_math | python3 tools/det_math_expected.py
# Author(s): Cory Douthat (prototype drafted with Claude)
# Copyright (c) 2026 Cory Douthat, All Rights Reserved.
# *****************************************************************************************************************************

import os
import re
import sys

path = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "tests", "test_det_math.cpp")
rows = []
for line in sys.stdin:
	m = re.match(r"\s*FP (\S+)\s+(float|double)\s+([0-9a-f]{16})", line)
	if m and m.group(1) != "ALL":
		rows.append('\t{ "%s", "%s", 0x%sull },' % (m.group(1), m.group(2), m.group(3)))
src = open(path).read()
i = src.index("static const detExpected EXPECTED[] =")
i = src.index("{\n", i) + 2
j = src.index("\t{ nullptr, nullptr, 0 }", i)
src = src[:i] + "\n".join(rows) + "\n" + src[j:]
open(path, "w").write(src)
print("%d fingerprints written to %s" % (len(rows), path))
