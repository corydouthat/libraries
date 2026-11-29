#!/usr/bin/env python3
# *****************************************************************************************************************************
# det_math_gen.py
# Deterministic Math - constant and coefficient generator for src/det_math.hpp
# Every constant in det_math.hpp's GENERATED block comes from this script: high-precision values (Python's decimal and
# fractions modules only - no third-party packages), split constants (Cody-Waite), the bits of 2/pi (Payne-Hanek), the
# 2^(j/16) table (Tang's table method), and minimax polynomial coefficients found with the Remez exchange algorithm.
#	python3 tools/det_math_gen.py            print the GENERATED block (C++)
#	python3 tools/det_math_gen.py --check    compare it with the block in src/det_math.hpp (exit 1 if different)
#	python3 tools/det_math_gen.py --report   also print each polynomial's minimax error (slower)
# Author(s): Cory Douthat (prototype drafted with Claude)
# Copyright (c) 2026 Cory Douthat, All Rights Reserved.
# *****************************************************************************************************************************

import sys
import os
from decimal import Decimal as D, getcontext
from fractions import Fraction as F

getcontext().prec = 70

# -- High-precision constants ------------------------------------------------------------------------------------------

# pi * 2^bits as an integer, Machin's formula pi = 16 atan(1/5) - 4 atan(1/239) in fixed point (guard bits dropped)
def PiFixed(bits):
	guard = 64
	one = 1 << (bits + guard)

	def AtanInv(n):
		total = 0
		term = one // n
		k = 1
		sign = 1
		n2 = n * n
		while term:
			total += sign * (term // k)
			term //= n2
			k += 2
			sign = -sign
		return total

	return (16 * AtanInv(5) - 4 * AtanInv(239)) >> guard

PI_BITS = 1600
PI_INT = PiFixed(PI_BITS)
PI = F(PI_INT, 1 << PI_BITS)		# pi to 1600 bits (truncated: error < 2^-1590)
DPI = D(PI.numerator) / D(PI.denominator)
LN2 = D(2).ln()

# Fraction -> nearest double (round half even)
def ToDouble(x):
	return RoundBits(F(x), 53)

# x rounded to n significant bits (round half even), as a Fraction; also limits to the double exponent range
def RoundBits(x, n):
	x = F(x)
	if x == 0:
		return F(0)
	sign = -1 if x < 0 else 1
	x = abs(x)
	e = x.numerator.bit_length() - x.denominator.bit_length()
	if F(2) ** e > x:
		e -= 1
	scale = F(2) ** (n - 1 - e)
	m = x * scale
	q = m.numerator // m.denominator
	rem = m - q
	if rem > F(1, 2) or (rem == F(1, 2) and q % 2 == 1):
		q += 1
	return sign * F(q) / scale

def Hex(x):
	return float(x).hex()

def Frac(d):
	return F(d)

# -- Functions in high precision (Decimal) -----------------------------------------------------------------------------

def DSin(x):
	x = D(x)
	t = x
	s = x
	k = 1
	while True:
		t = -t * x * x / ((2 * k) * (2 * k + 1))
		if abs(t) < D(10) ** -68:
			break
		s += t
		k += 1
	return s

def DCos(x):
	x = D(x)
	t = D(1)
	s = D(1)
	k = 1
	while True:
		t = -t * x * x / ((2 * k - 1) * (2 * k))
		if abs(t) < D(10) ** -68:
			break
		s += t
		k += 1
	return s

def DAtan(x):
	x = D(x)
	halvings = 0
	while abs(x) > D("0.05"):
		x = x / (1 + (1 + x * x).sqrt())
		halvings += 1
	t = x
	s = x
	k = 1
	while True:
		t = -t * x * x
		term = t / (2 * k + 1)
		if abs(term) < D(10) ** -68:
			break
		s += term
		k += 1
	return s * (2 ** halvings)

def DAsin(x):
	x = D(x)
	return DAtan(x / (1 - x * x).sqrt())

def DTan(x):
	return DSin(x) / DCos(x)

# -- Remez exchange (minimax with a weight) ----------------------------------------------------------------------------
# Finds P (degree n, coefficients c0..cn) minimising max over [a, b] of |w(x) (g(x) - P(x))|.
# Reference: E. Remez (1934); the second (exchange) algorithm as described in texts on function approximation
# (e.g. J.-M. Muller, Elementary Functions: Algorithms and Implementation, ch. 3).

def Solve(A, y):
	n = len(y)
	M = [row[:] + [y[i]] for i, row in enumerate(A)]
	for c in range(n):
		p = max(range(c, n), key=lambda r: abs(M[r][c]))
		M[c], M[p] = M[p], M[c]
		for r in range(n):
			if r != c and M[r][c] != 0:
				f = M[r][c] / M[c][c]
				for k in range(c, n + 1):
					M[r][k] -= f * M[c][k]
	return [M[i][n] / M[i][i] for i in range(n)]

def PolyEval(c, x):
	s = D(0)
	for v in reversed(c):
		s = s * x + v
	return s

# Fit weights: the relative error of g itself (bounded, never 0), w = 1 / |g|
def RelW(g):
	return lambda x: 1 / abs(g(x))

def Remez(g, w, a, b, n, iters=12, grid=None):
	a = D(a)
	b = D(b)
	m = n + 2
	pi = DPI
	# Initial reference: Chebyshev extrema
	ref = [(a + b) / 2 - (b - a) / 2 * DCos(pi * i / (m - 1)) for i in range(m)]
	if grid is None:
		grid = 40 * m
	xs = [(a + b) / 2 - (b - a) / 2 * DCos(pi * i / (grid - 1)) for i in range(grid)]
	gx = [g(x) for x in xs]
	wx = [w(x) for x in xs]
	c = None
	E = None
	for it in range(iters):
		A = []
		y = []
		for i, x in enumerate(ref):
			A.append([x ** j if j else D(1) for j in range(n + 1)] + [D(-1) ** i / w(x)])
			y.append(g(x))
		sol = Solve(A, y)
		c = sol[:n + 1]
		E = sol[n + 1]
		err = [wx[i] * (gx[i] - PolyEval(c, xs[i])) for i in range(grid)]
		# Extrema: the largest |err| in each run of one sign
		runs = []
		start = 0
		for i in range(1, grid + 1):
			if i == grid or (err[i] >= 0) != (err[start] >= 0):
				k = max(range(start, i), key=lambda j: abs(err[j]))
				runs.append(k)
				start = i
		while len(runs) > m:
			# Drop the smaller end (keeps alternation)
			if abs(err[runs[0]]) < abs(err[runs[-1]]):
				runs.pop(0)
			else:
				runs.pop()
		if len(runs) < m:
			break
		ref = [xs[k] for k in runs]
	return c, abs(E)

# Max of |w (g - P)| over a dense grid with coefficients rounded to doubles (fixed: a list of exact leading terms
# is part of g already, so only the fitted coefficients are rounded here)
def MaxErr(g, w, a, b, coeffs, grid=3000, c0=None):
	a = D(a)
	b = D(b)
	cd = [D(float(v)) for v in coeffs]
	if c0 is not None:
		cd[0] = c0
	mx = D(0)
	for i in range(grid):
		x = a + (b - a) * i / (grid - 1)
		e = abs(w(x) * (g(x) - PolyEval(cd, x)))
		if e > mx:
			mx = e
	return mx

def Log2(d):
	import math
	return math.log2(float(d)) if d > 0 else -999.0

# -- The approximations ------------------------------------------------------------------------------------------------
# Each: name, g(z), weight, interval, degree. z = r^2 for the odd / even functions.

def Series(coef, z, start):
	# sum over k >= start of coef(k) z^(k - start), until the terms are negligible
	s = D(0)
	zk = D(1)
	k = start
	while True:
		t = coef(k) * zk
		s += t
		if abs(t) < D(10) ** -66 and k > start + 2:
			break
		zk *= z
		k += 1
	return s

def Fact(n):
	r = 1
	for i in range(2, n + 1):
		r *= i
	return r

def GSin(z):
	return Series(lambda k: D((-1) ** k) / Fact(2 * k + 1), z, 1)

def WSin(z):
	if z == 0:
		return D(0)
	r = z.sqrt()
	return r * z / DSin(r)

def GCos(z):
	return Series(lambda k: D((-1) ** k) / Fact(2 * k), z, 2)

def WCos(z):
	return z * z / DCos(z.sqrt())

def GAtan(z):
	return Series(lambda k: D((-1) ** k) / (2 * k + 1), z, 1)

def WAtan(z):
	if z == 0:
		return D(0)
	r = z.sqrt()
	return r * z / DAtan(r)

def AsinCoef(k):
	return D(Fact(2 * k)) / (D(4) ** k * D(Fact(k)) ** 2 * (2 * k + 1))

def GAsin(z):
	return Series(AsinCoef, z, 1)

def WAsin(z):
	if z == 0:
		return D(0)
	r = z.sqrt()
	return r * z / DAsin(r)

def GExp(r):
	return Series(lambda k: D(1) / Fact(k), r, 2)

def WExp(r):
	return r * r / r.exp()

def AtanhRatio(z):
	# 2 atanh(s) / s
	return Series(lambda k: D(2) / (2 * k + 1), z, 0)

def GLog5(z):
	return Series(lambda k: D(2) / (2 * k + 1), z, 2)

def WLog5(z):
	return z * z / AtanhRatio(z)

def GLog3(z):
	return Series(lambda k: D(2) / (2 * k + 1), z, 1)

def WLog3(z):
	return z / AtanhRatio(z)

def Cbrt(x):
	x = D(x)
	y = D(float(x) ** (1.0 / 3.0))
	for i in range(8):
		y = y - (y * y * y - x) / (3 * y * y)
	return y

PIO4_MARGIN = DPI / 4 * (1 + D(2) ** -30)
SIN_COS_Z = PIO4_MARGIN * PIO4_MARGIN
ATAN_U = D("0.19900")
LN2_32 = LN2 / 32 * (1 + D(2) ** -20)
LOG_S = (D(2).sqrt() - 1) / (D(2).sqrt() + 1) * (1 + D(2) ** -20)

POLYS = [
	# name, g, w, a, b, degree, comment
	("SIN_D", GSin, WSin, 0, SIN_COS_Z, 5, "sin(r) = r + r^3 S(r^2), |r| <= pi/4"),
	("COS_D", GCos, WCos, 0, SIN_COS_Z, 5, "cos(r) = 1 - r^2 / 2 + r^4 C(r^2), |r| <= pi/4"),
	("SIN_F", GSin, WSin, 0, SIN_COS_Z, 4, "float: sin(r) = r + r^3 S(r^2)"),
	("COS_F", GCos, WCos, 0, SIN_COS_Z, 4, "float: cos(r) = 1 - r^2 / 2 + r^4 C(r^2)"),
	("ATAN_D", GAtan, WAtan, 0, ATAN_U * ATAN_U, 7, "atan(u) = u + u^3 A(u^2), |u| <= tan(pi/16)"),
	("ATAN_F", GAtan, WAtan, 0, ATAN_U * ATAN_U, 5, "float: atan(u) = u + u^3 A(u^2)"),
	("ASIN_D", GAsin, WAsin, 0, D("0.25"), 12, "asin(t) = t + t^3 R(t^2), |t| <= 1/2"),
	("EXP_D", GExp, WExp, -LN2_32, LN2_32, 5, "exp(r) = 1 + r + r^2 E(r), |r| <= ln2 / 32"),
	("EXP_F", GExp, WExp, -LN2_32, LN2_32, 3, "float: exp(r) = 1 + r + r^2 E(r)"),
	("LOG_D", GLog5, WLog5, 0, LOG_S * LOG_S, 8, "2 atanh(s) = 2s + 2s^3 / 3 + s^5 L(s^2), |s| <= 3 - 2 sqrt(2) (L[0] also as hi + lo)"),
	("LOG_F", GLog3, WLog3, 0, LOG_S * LOG_S, 5, "float: 2 atanh(s) = 2s + s^3 L(s^2)"),
	("CBRT", lambda m: Cbrt(m), lambda m: 1 / Cbrt(m), 1, 2, 4, "initial guess cbrt(m), 1 <= m <= 2 (relative)"),
]

# -- Output ------------------------------------------------------------------------------------------------------------

def Line(name, value, comment=""):
	c = ("\t// " + comment) if comment else ""
	return "inline constexpr double %s = %s;%s" % (name, Hex(value), c)

def Generate(report):
	out = []
	pio2 = PI / 2
	# Cody-Waite: pi/2 in three parts, the first two with 33 significant bits (k * part exact for |k| < 2^20)
	p1 = RoundBits(pio2, 33)
	p2 = RoundBits(pio2 - p1, 33)
	p3 = ToDouble(pio2 - p1 - p2)
	out.append("// pi/2 in three parts (Cody-Waite): 33 + 33 + 53 bits")
	out.append(Line("DET_PIO2_1", p1))
	out.append(Line("DET_PIO2_2", p2))
	out.append(Line("DET_PIO2_3", p3))
	hi = ToDouble(pio2)
	out.append("// pi/2, pi/4, pi as double-double (hi + lo)")
	out.append(Line("DET_PIO2_HI", hi))
	out.append(Line("DET_PIO2_LO", ToDouble(pio2 - hi)))
	hi = ToDouble(PI / 4)
	out.append(Line("DET_PIO4_HI", hi))
	out.append(Line("DET_PIO4_LO", ToDouble(PI / 4 - hi)))
	hi = ToDouble(PI)
	out.append(Line("DET_PI_HI", hi))
	out.append(Line("DET_PI_LO", ToDouble(PI - hi)))
	out.append(Line("DET_INV_PIO2", ToDouble(2 / PI), "2/pi"))
	out.append(Line("DET_PIO4_D", ToDouble(PI / 4), "pi/4 (the direct-polynomial limit)"))
	# Payne-Hanek: bits of 2/pi after the binary point, 32 per word, 1216 bits
	words = 38
	total = 32 * words
	v = (1 << (total + 1 + PI_BITS)) // PI_INT		# floor(2/pi * 2^total), within 1 of exact (bits far below used)
	out.append("// 2/pi: bits 1 .. %d after the binary point, 32 per word (Payne-Hanek reduction)" % total)
	out.append("inline constexpr uint32_t DET_TWO_OVER_PI[%d] =" % words)
	out.append("{")
	ws = []
	for i in range(words):
		ws.append("0x%08X" % ((v >> (total - 32 * (i + 1))) & 0xFFFFFFFF))
	for i in range(0, words, 8):
		out.append("\t" + ", ".join(ws[i:i + 8]) + ("," if i + 8 < words else ""))
	out.append("};")
	# atan: the reduction's centres c_k = tan(k pi / 8) (as doubles), boundaries tan(pi/16), tan(3pi/16)
	out.append("// atan: reduction boundaries tan(pi/16), tan(3pi/16) and centre tan(pi/8) (doubles)")
	b1 = ToDouble(F(DTan(DPI / 16)))
	b3 = ToDouble(F(DTan(3 * DPI / 16)))
	c1 = ToDouble(F(DTan(DPI / 8)))
	out.append(Line("DET_TAN_PI16", b1))
	out.append(Line("DET_TAN_3PI16", b3))
	out.append(Line("DET_TAN_PI8", c1))
	# Octant constants: result = K + s * atan(u), K = C + s * atan(c_k): C, s by octant (swap: |y| > |x|; neg: x < 0)
	at = [D(0), DAtan(D(float(c1))), DPI / 4]
	octs = [(D(0), 1), (DPI / 2, -1), (DPI, -1), (DPI / 2, 1)]
	out.append("// atan2: K[octant * 3 + k] = C + s atan(c_k), c = {0, DET_TAN_PI8, 1}; octant bit 0: |y| > |x|, bit 1: x < 0")
	his = []
	los = []
	for (C, s) in octs:
		for k in range(3):
			val = F(C + s * at[k])
			h = ToDouble(val)
			his.append(Hex(h))
			los.append(Hex(ToDouble(val - h)))
	out.append("inline constexpr double DET_ATAN_K_HI[12] =")
	out.append("{")
	for i in range(0, 12, 3):
		out.append("\t" + ", ".join(his[i:i + 3]) + ("," if i + 3 < 12 else ""))
	out.append("};")
	out.append("inline constexpr double DET_ATAN_K_LO[12] =")
	out.append("{")
	for i in range(0, 12, 3):
		out.append("\t" + ", ".join(los[i:i + 3]) + ("," if i + 3 < 12 else ""))
	out.append("};")
	out.append("inline constexpr double DET_ATAN_S[4] = { 1.0, -1.0, -1.0, 1.0 };\t// s by octant")
	# exp: 16/ln2, ln2/16 in two parts (36 + 53 bits: m * part1 exact for |m| < 2^17), 2^(j/16) as hi + lo
	out.append("// exp: 16/ln2; ln2/16 in two parts (36 + 53 bits)")
	l16 = F(LN2) / 16
	l1 = RoundBits(l16, 36)
	out.append(Line("DET_INV_LN2_16", ToDouble(16 / F(LN2))))
	out.append(Line("DET_LN2_16_1", l1))
	out.append(Line("DET_LN2_16_2", ToDouble(l16 - l1)))
	out.append("// exp: 2^(j/16), j = 0 .. 15, as hi + lo (Tang's table method)")
	his = []
	los = []
	for j in range(16):
		val = F((LN2 * j / 16).exp())
		h = ToDouble(val)
		his.append(Hex(h))
		los.append(Hex(ToDouble(val - h)))
	for nm, arr in (("DET_EXP2_16_HI", his), ("DET_EXP2_16_LO", los)):
		out.append("inline constexpr double %s[16] =" % nm)
		out.append("{")
		for i in range(0, 16, 4):
			out.append("\t" + ", ".join(arr[i:i + 4]) + ("," if i + 4 < 16 else ""))
		out.append("};")
	# log: ln2 in two parts (40 + 53 bits: e * part1 exact for |e| < 2^13); 2/3 as hi + lo; sqrt(2)
	out.append("// log: ln2 in two parts (40 + 53 bits), 2/3 as hi + lo, sqrt(2)")
	l1 = RoundBits(F(LN2), 40)
	out.append(Line("DET_LN2_1", l1))
	out.append(Line("DET_LN2_2", ToDouble(F(LN2) - l1)))
	h = ToDouble(F(2, 3))
	out.append(Line("DET_TWO_THIRDS_HI", h))
	out.append(Line("DET_TWO_THIRDS_LO", ToDouble(F(2, 3) - h)))
	out.append(Line("DET_SQRT2", ToDouble(F(D(2).sqrt()))))
	# cbrt: 2^(1/3), 2^(2/3)
	out.append("// cbrt: 1, 2^(1/3), 2^(2/3)")
	out.append("inline constexpr double DET_CBRT2[3] = { 1.0, %s, %s };" % (Hex(ToDouble(F(Cbrt(2)))),
		Hex(ToDouble(F(Cbrt(4))))))
	# Polynomials
	for (name, g, w, a, b, n, comment) in POLYS:
		c, E = Remez(g, RelW(g), a, b, n)
		cd = [ToDouble(F(v)) for v in c]
		line = "// %s: minimax (Remez), degree %d" % (comment, n)
		if report:
			me = MaxErr(g, w, a, b, cd, c0=c[0] if name == "LOG_D" else None)
			line += "; max relative error 2^%.1f (of g: 2^%.1f)" % (Log2(me), Log2(E))
		out.append(line)
		out.append("inline constexpr double DET_%s[%d] = { %s };" % (name, n + 1, ", ".join(Hex(v) for v in cd)))
		if name == "LOG_D":
			out.append(Line("DET_LOG_D0_LO", ToDouble(F(c[0]) - cd[0]), "DET_LOG_D[0] + this: L[0] to 106 bits"))
	return out

BEGIN = "// BEGIN GENERATED (tools/det_math_gen.py)"
END = "// END GENERATED"

def main():
	report = "--report" in sys.argv
	lines = Generate(report)
	text = "\n".join(lines)
	if "--check" in sys.argv:
		path = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "src", "det_math.hpp")
		src = open(path).read()
		i = src.find(BEGIN)
		j = src.find(END)
		if i < 0 or j < 0:
			print("no GENERATED block in", path)
			return 1
		block = src[i + len(BEGIN):j].strip("\n")
		# Comments with the measured errors (--report) are not compared
		strip = lambda t: [l.split(";")[0] if l.startswith("// ") else l for l in t.split("\n")]
		if strip(block) != strip(text):
			print("DIFFERENT: src/det_math.hpp's GENERATED block is not this script's output")
			return 1
		print("SAME: src/det_math.hpp's GENERATED block matches")
		return 0
	print(BEGIN)
	print(text)
	print(END)
	return 0

if __name__ == "__main__":
	sys.exit(main())
