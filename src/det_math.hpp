// *****************************************************************************************************************************
// det_math.hpp
// Deterministic Math Functions
// sin, cos, tan, atan, atan2, asin, acos, exp, log, pow, cbrt for float and double that give the SAME bits on every
// IEEE-754 platform, compiler and optimisation level: only + - * /, sqrt (correctly rounded by IEEE 754), comparisons,
// integer operations and exact conversions - no calls into the C library's maths functions, no long double, no FMA.
// Written from published methods (cited where used): Cody-Waite and Payne-Hanek argument reduction, minimax
// polynomials (Remez exchange; coefficients from tools/det_math_gen.py), Tang's table method for exp, error-free
// transformations (Knuth's TwoSum, Dekker's Fast2Sum, Veltkamp splitting, Dekker's product).
// Note: PROVISIONAL NAMES - the kernels (DetSin ...) are meant to sit under deterministic number types and be renamed.
// Accuracy (measured: tests/test_det_math.cpp, docs/det_math_results.txt): float < 1 ulp, almost always correctly
// rounded (computed in double, rounded once); double < 1 ulp.
// Build requirement: no floating-point contraction (GCC / clang: -ffp-contract=off; MSVC: /fp:precise, the default)
// and no fast-math. The header protects itself where the compiler lets it (see CONTRACTION below) and
// DetMathSelfTest() checks at run time.
// Requires C++20 (std::bit_cast, std::is_constant_evaluated): every function is constexpr - evaluated by the compiler
// it gives the same bits as at run time (static_asserts at the end of this file check this on every compiler).
// Author(s): Cory Douthat (prototype drafted with Claude)
// Copyright (c) 2026 Cory Douthat, All Rights Reserved.
// *****************************************************************************************************************************

#ifndef DET_MATH_HPP_
#define DET_MATH_HPP_

#include <cstdint>
#include <cfloat>
#include <cmath>			// sqrt only (correctly rounded on every IEEE-754 platform)
#include <bit>
#include <type_traits>

// -- Build checks --------------------------------------------------------------------------------------------------------
#if defined(__FAST_MATH__) || defined(__FINITE_MATH_ONLY__) && __FINITE_MATH_ONLY__ || defined(_M_FP_FAST)
#error "det_math.hpp: fast-math changes floating-point results - build without -ffast-math / /fp:fast"
#endif
#if defined(FLT_EVAL_METHOD) && FLT_EVAL_METHOD != 0
#error "det_math.hpp: needs FLT_EVAL_METHOD == 0 (SSE2 / NEON arithmetic, not x87 extended precision)"
#endif
#if defined(_M_IX86) && (!defined(_M_IX86_FP) || _M_IX86_FP < 2)
#error "det_math.hpp: 32-bit MSVC needs /arch:SSE2 or higher (x87 arithmetic is not IEEE double)"
#endif

// -- CONTRACTION ---------------------------------------------------------------------------------------------------------
// A fused multiply-add (a * b + c rounded once) gives other bits than a multiply and an add. What each compiler does:
//	clang	contracts within an expression by default (-ffp-contract=on; arm64 has FMA, x86-64 with -mfma / -march).
//			DET_MATH_STRICT (#pragma clang fp contract(off) at the start of every function body) turns it off for these
//			functions, inlined or not. -ffp-contract=fast IGNORES the pragma (fast-honor-pragmas does not): build with
//			-ffp-contract=off (or on / fast-honor-pragmas), DetMathSelfTest() catches the rest.
//	GCC		contracts across statements by default in C++ (-ffp-contract=fast, any -std) and ignores
//			#pragma STDC FP_CONTRACT. #pragma GCC optimize("fp-contract=off") below makes these functions exact whatever
//			the command line; with -ffp-contract=off they are inlined as usual, with contraction on GCC will not inline
//			them into callers (different options) - correct, a little slower.
//	MSVC	/fp:precise (the default) does not contract since Visual Studio 2022 (/fp:contract or /fp:fast would).
//			#pragma fp_contract(off) below (file scope; it stays off for the rest of the translation unit) and
//			float_control(precise) for this header.
#if defined(__clang__)
#define DET_MATH_STRICT _Pragma("clang fp contract(off)")
#elif defined(__GNUC__)
#pragma GCC push_options
#pragma GCC optimize("fp-contract=off")
#define DET_MATH_STRICT
#elif defined(_MSC_VER)
#pragma float_control(precise, on, push)
#pragma fp_contract(off)
#define DET_MATH_STRICT
#else
#define DET_MATH_STRICT
#endif

// -- Constants -----------------------------------------------------------------------------------------------------------
// BEGIN GENERATED (tools/det_math_gen.py)
// pi/2 in three parts (Cody-Waite): 33 + 33 + 53 bits
inline constexpr double DET_PIO2_1 = 0x1.921fb54400000p+0;
inline constexpr double DET_PIO2_2 = 0x1.0b4611a600000p-34;
inline constexpr double DET_PIO2_3 = 0x1.3198a2e037073p-69;
// pi/2, pi/4, pi as double-double (hi + lo)
inline constexpr double DET_PIO2_HI = 0x1.921fb54442d18p+0;
inline constexpr double DET_PIO2_LO = 0x1.1a62633145c07p-54;
inline constexpr double DET_PIO4_HI = 0x1.921fb54442d18p-1;
inline constexpr double DET_PIO4_LO = 0x1.1a62633145c07p-55;
inline constexpr double DET_PI_HI = 0x1.921fb54442d18p+1;
inline constexpr double DET_PI_LO = 0x1.1a62633145c07p-53;
inline constexpr double DET_INV_PIO2 = 0x1.45f306dc9c883p-1;	// 2/pi
inline constexpr double DET_PIO4_D = 0x1.921fb54442d18p-1;	// pi/4 (the direct-polynomial limit)
// 2/pi: bits 1 .. 1216 after the binary point, 32 per word (Payne-Hanek reduction)
inline constexpr uint32_t DET_TWO_OVER_PI[38] =
{
	0xA2F9836E, 0x4E441529, 0xFC2757D1, 0xF534DDC0, 0xDB629599, 0x3C439041, 0xFE5163AB, 0xDEBBC561,
	0xB7246E3A, 0x424DD2E0, 0x06492EEA, 0x09D1921C, 0xFE1DEB1C, 0xB129A73E, 0xE88235F5, 0x2EBB4484,
	0xE99C7026, 0xB45F7E41, 0x3991D639, 0x835339F4, 0x9C845F8B, 0xBDF9283B, 0x1FF897FF, 0xDE05980F,
	0xEF2F118B, 0x5A0A6D1F, 0x6D367ECF, 0x27CB09B7, 0x4F463F66, 0x9E5FEA2D, 0x7527BAC7, 0xEBE5F17B,
	0x3D0739F7, 0x8A5292EA, 0x6BFB5FB1, 0x1F8D5D08, 0x56033046, 0xFC7B6BAB
};
// atan: reduction boundaries tan(pi/16), tan(3pi/16) and centre tan(pi/8) (doubles)
inline constexpr double DET_TAN_PI16 = 0x1.975f5e0553158p-3;
inline constexpr double DET_TAN_3PI16 = 0x1.561b82ab7f990p-1;
inline constexpr double DET_TAN_PI8 = 0x1.a827999fcef32p-2;
// atan2: K[octant * 3 + k] = C + s atan(c_k), c = {0, DET_TAN_PI8, 1}; octant bit 0: |y| > |x|, bit 1: x < 0
inline constexpr double DET_ATAN_K_HI[12] =
{
	0x0.0p+0, 0x1.921fb54442d18p-2, 0x1.921fb54442d18p-1,
	0x1.921fb54442d18p+0, 0x1.2d97c7f3321d2p+0, 0x1.921fb54442d18p-1,
	0x1.921fb54442d18p+1, 0x1.5fdbbe9bba775p+1, 0x1.2d97c7f3321d2p+1,
	0x1.921fb54442d18p+0, 0x1.f6a7a2955385ep+0, 0x1.2d97c7f3321d2p+1
};
inline constexpr double DET_ATAN_K_LO[12] =
{
	0x0.0p+0, 0x1.c398861b78b55p-59, 0x1.1a62633145c07p-55,
	0x1.1a62633145c07p-54, 0x1.0c459f0069facp-54, 0x1.1a62633145c07p-55,
	0x1.1a62633145c07p-53, 0x1.13540118d7ddap-53, 0x1.a79394c9e8a0ap-54,
	0x1.1a62633145c07p-54, 0x1.287f276221862p-54, 0x1.a79394c9e8a0ap-54
};
inline constexpr double DET_ATAN_S[4] = { 1.0, -1.0, -1.0, 1.0 };	// s by octant
// exp: 16/ln2; ln2/16 in two parts (36 + 53 bits)
inline constexpr double DET_INV_LN2_16 = 0x1.71547652b82fep+4;
inline constexpr double DET_LN2_16_1 = 0x1.62e42fefa0000p-5;
inline constexpr double DET_LN2_16_2 = 0x1.cf79abc9e3b3ap-44;
// exp: 2^(j/16), j = 0 .. 15, as hi + lo (Tang's table method)
inline constexpr double DET_EXP2_16_HI[16] =
{
	0x1.0000000000000p+0, 0x1.0b5586cf9890fp+0, 0x1.172b83c7d517bp+0, 0x1.2387a6e756238p+0,
	0x1.306fe0a31b715p+0, 0x1.3dea64c123422p+0, 0x1.4bfdad5362a27p+0, 0x1.5ab07dd485429p+0,
	0x1.6a09e667f3bcdp+0, 0x1.7a11473eb0187p+0, 0x1.8ace5422aa0dbp+0, 0x1.9c49182a3f090p+0,
	0x1.ae89f995ad3adp+0, 0x1.c199bdd85529cp+0, 0x1.d5818dcfba487p+0, 0x1.ea4afa2a490dap+0
};
inline constexpr double DET_EXP2_16_LO[16] =
{
	0x0.0p+0, 0x1.8a62e4adc610bp-54, -0x1.19041b9d78a76p-55, 0x1.9b07eb6c70573p-54,
	0x1.6f46ad23182e4p-55, 0x1.ada0911f09ebcp-55, 0x1.d4397afec42e2p-56, 0x1.6324c054647adp-54,
	-0x1.bdd3413b26456p-54, -0x1.41577ee04992fp-55, 0x1.6e9f156864b27p-54, 0x1.c7c46b071f2bep-56,
	0x1.7a1cd345dcc81p-54, 0x1.11065895048ddp-55, 0x1.2ed02d75b3707p-55, -0x1.e9c23179c2893p-54
};
// log: ln2 in two parts (40 + 53 bits), 2/3 as hi + lo, sqrt(2)
inline constexpr double DET_LN2_1 = 0x1.62e42fefa4000p-1;
inline constexpr double DET_LN2_2 = -0x1.8432a1b0e2634p-43;
inline constexpr double DET_TWO_THIRDS_HI = 0x1.5555555555555p-1;
inline constexpr double DET_TWO_THIRDS_LO = 0x1.5555555555555p-55;
inline constexpr double DET_SQRT2 = 0x1.6a09e667f3bcdp+0;
// cbrt: 1, 2^(1/3), 2^(2/3)
inline constexpr double DET_CBRT2[3] = { 1.0, 0x1.428a2f98d728bp+0, 0x1.965fea53d6e3dp+0 };
// sin(r) = r + r^3 S(r^2), |r| <= pi/4: minimax (Remez), degree 5; max relative error 2^-55.5 (of g: 2^-52.8)
inline constexpr double DET_SIN_D[6] = { -0x1.5555555555555p-3, 0x1.1111111110ba5p-7, -0x1.a01a019e80e50p-13, 0x1.71de379365b7dp-19, -0x1.ae60081a825ccp-26, 0x1.5e0a28e931f3cp-33 };
// cos(r) = 1 - r^2 / 2 + r^4 C(r^2), |r| <= pi/4: minimax (Remez), degree 5; max relative error 2^-59.5 (of g: 2^-54.8)
inline constexpr double DET_COS_D[6] = { 0x1.5555555555555p-5, -0x1.6c16c16c16962p-10, 0x1.a01a019f4dc9fp-16, -0x1.27e4fa16d5447p-22, 0x1.1eeb67f7ee385p-29, -0x1.907d07110e4e0p-37 };
// float: sin(r) = r + r^3 S(r^2): minimax (Remez), degree 4; max relative error 2^-45.6 (of g: 2^-42.4)
inline constexpr double DET_SIN_F[5] = { -0x1.555555555515ep-3, 0x1.1111110fd103cp-7, -0x1.a019fd9583fb5p-13, 0x1.71d9a6430069fp-19, -0x1.aa26d879dc005p-26 };
// float: cos(r) = 1 - r^2 / 2 + r^4 C(r^2): minimax (Remez), degree 4; max relative error 2^-49.7 (of g: 2^-44.2)
inline constexpr double DET_COS_F[5] = { 0x1.5555555555434p-5, -0x1.6c16c16b6048dp-10, 0x1.a019ff5191258p-16, -0x1.27e25df11554bp-22, 0x1.1c8136942de01p-29 };
// atan(u) = u + u^3 A(u^2), |u| <= tan(pi/16): minimax (Remez), degree 7; max relative error 2^-60.2 (of g: 2^-55.1)
inline constexpr double DET_ATAN_D[8] = { -0x1.5555555555555p-2, 0x1.99999999995c8p-3, -0x1.249249241356ap-3, 0x1.c71c70fe05e31p-4, -0x1.745cc8ee042c1p-4, 0x1.3b0311ce3490ep-4, -0x1.0f19fad6601b2p-4, 0x1.a30d60a087adbp-5 };
// float: atan(u) = u + u^3 A(u^2): minimax (Remez), degree 5; max relative error 2^-47.7 (of g: 2^-41.4)
inline constexpr double DET_ATAN_F[6] = { -0x1.5555555554d69p-2, 0x1.999999928cdb2p-3, -0x1.249240fffb183p-3, 0x1.c7158c6e7f6aap-4, -0x1.7309aed0bcfb3p-4, 0x1.1caa6a2e2bdc5p-4 };
// asin(t) = t + t^3 R(t^2), |t| <= 1/2: minimax (Remez), degree 12; max relative error 2^-57.6 (of g: 2^-53.6)
inline constexpr double DET_ASIN_D[13] = { 0x1.5555555555556p-3, 0x1.3333333332e84p-4, 0x1.6db6db6e387fep-5, 0x1.f1c71c19d518dp-6, 0x1.6e8bb25deb90ep-6, 0x1.1c4d286a5e1f9p-6, 0x1.c9d08be392dccp-7, 0x1.7817d7f6b41e8p-7, 0x1.529e1c02c270bp-7, 0x1.62a49f20ea95ep-8, 0x1.1f1b0ec45dde5p-6, -0x1.eccf80015ecb5p-7, 0x1.d938f3b31c42ap-6 };
// exp(r) = 1 + r + r^2 E(r), |r| <= ln2 / 32: minimax (Remez), degree 5; max relative error 2^-64.4 (of g: 2^-52.5)
inline constexpr double DET_EXP_D[6] = { 0x1.0000000000001p-1, 0x1.5555555555552p-3, 0x1.55555554e9470p-5, 0x1.111111114bc10p-7, 0x1.6c17ed4c59c07p-10, 0x1.a01a5a7f074ebp-13 };
// float: exp(r) = 1 + r + r^2 E(r): minimax (Remez), degree 3; max relative error 2^-45.6 (of g: 2^-33.6)
inline constexpr double DET_EXP_F[4] = { 0x1.ffffffff57e02p-2, 0x1.55555555e35d9p-3, 0x1.5556b334e236bp-5, 0x1.111154c77b129p-7 };
// 2 atanh(s) = 2s + 2s^3 / 3 + s^5 L(s^2), |s| <= 3 - 2 sqrt(2): minimax (Remez), degree 6; max relative error 2^-62.7 (of g: 2^-50.4)
inline constexpr double DET_LOG_D[7] = { 0x1.999999999999ep-2, 0x1.249249248e519p-2, 0x1.c71c71d7ec841p-3, 0x1.745d09ee0508dp-3, 0x1.3b18b981f8efcp-3, 0x1.10189e056921bp-3, 0x1.087935fa6af4ap-3 };
// float: 2 atanh(s) = 2s + s^3 L(s^2): minimax (Remez), degree 5; max relative error 2^-50.4 (of g: 2^-43.7)
inline constexpr double DET_LOG_F[6] = { 0x1.55555555553b7p-1, 0x1.9999999b87effp-2, 0x1.2492462967f16p-2, 0x1.c71fce0338682p-3, 0x1.7382aec0c5363p-3, 0x1.546c986be6e2cp-3 };
// initial guess cbrt(m), 1 <= m <= 2 (relative): minimax (Remez), degree 4; max relative error 2^-16.7 (of g: 2^-16.7)
inline constexpr double DET_CBRT[5] = { 0x1.0392d13752d2dp-1, 0x1.6fb1d39d69487p-1, -0x1.33d36b6e0b2cdp-2, 0x1.60a1250a2acf9p-4, -0x1.5b77b2c0be3b7p-7 };
// END GENERATED

inline constexpr double DET_SHIFTER = 0x1.8p52;			// x + 1.5 * 2^52 - 1.5 * 2^52: x rounded to an integer (|x| < 2^51)
inline constexpr double DET_SPLITTER = 134217729.0;		// 2^27 + 1 (Veltkamp splitting)
inline constexpr double DET_TINY_TRIG = 0x1p-27;		// |x| below: sin x = x, cos x = 1, tan x = x (correctly rounded)
inline constexpr double DET_MEDIUM_TRIG = 0x1p19;		// |x| below: Cody-Waite reduction; at and above: Payne-Hanek
inline constexpr double DET_CANCEL_TRIG = 0x1p-33;		// Cody-Waite result below (x close to k pi/2): Payne-Hanek
inline constexpr double DET_EXP_OVER = 709.8;			// exp(x) = +inf above (overflow from 709.78)
inline constexpr double DET_EXP_UNDER = -745.2;			// exp(x) = 0 below (underflow below -745.13)
inline constexpr float DET_EXPF_OVER = 89.0f;			// float exp: +inf above (overflow from 88.72)
inline constexpr float DET_EXPF_UNDER = -104.0f;		// float exp: 0 below (underflow below -103.97)

// -- Bits and exact helpers ----------------------------------------------------------------------------------------------
// NaN results: always the one quiet NaN below (sign 0, payload 0) - hardware NaNs differ (x86's 0/0 has the sign set)

constexpr uint64_t DetBits(double x) { return std::bit_cast<uint64_t>(x); }
constexpr double DetFromBitsD(uint64_t b) { return std::bit_cast<double>(b); }
constexpr uint32_t DetBits(float x) { return std::bit_cast<uint32_t>(x); }
constexpr float DetFromBitsF(uint32_t b) { return std::bit_cast<float>(b); }

constexpr double DetNanD() { return DetFromBitsD((uint64_t)0x7FF8000000000000ull); }
constexpr float DetNanF() { return DetFromBitsF((uint32_t)0x7FC00000u); }
constexpr double DetInfD() { return DetFromBitsD((uint64_t)0x7FF0000000000000ull); }
constexpr float DetInfF() { return DetFromBitsF((uint32_t)0x7F800000u); }

constexpr bool DetIsNan(double x) { return (DetBits(x) & 0x7FFFFFFFFFFFFFFFull) > 0x7FF0000000000000ull; }
constexpr bool DetIsNan(float x) { return (DetBits(x) & 0x7FFFFFFFu) > 0x7F800000u; }
constexpr bool DetIsInf(double x) { return (DetBits(x) & 0x7FFFFFFFFFFFFFFFull) == 0x7FF0000000000000ull; }
constexpr bool DetIsInf(float x) { return (DetBits(x) & 0x7FFFFFFFu) == 0x7F800000u; }
constexpr bool DetSignBit(double x) { return (DetBits(x) >> 63) != 0; }
constexpr bool DetSignBit(float x) { return (DetBits(x) >> 31) != 0; }
constexpr double DetAbs(double x) { return DetFromBitsD(DetBits(x) & 0x7FFFFFFFFFFFFFFFull); }
constexpr float DetAbs(float x) { return DetFromBitsF(DetBits(x) & 0x7FFFFFFFu); }

// 2^e for -1022 <= e <= 1023 (exact)
constexpr double DetPow2(int e)
{
	return DetFromBitsD((uint64_t)(e + 1023) << 52);
}

// x rounded to the nearest integer (ties to even), |x| < 2^51
constexpr double DetRoundInt(double x)
{
	DET_MATH_STRICT
	return (x + DET_SHIFTER) - DET_SHIFTER;
}

// TwoSum (Knuth / Moller): s + e = a + b exactly
constexpr void DetTwoSum(double a, double b, double* s, double* e)
{
	DET_MATH_STRICT
	double t, bb;

	t = a + b;
	bb = t - a;
	*e = (a - (t - bb)) + (b - bb);
	*s = t;
}

// Fast2Sum (Dekker): s + e = a + b exactly, needs |a| >= |b| (or a = 0)
constexpr void DetFastTwoSum(double a, double b, double* s, double* e)
{
	DET_MATH_STRICT
	double t;

	t = a + b;
	*e = b - (t - a);
	*s = t;
}

// Veltkamp splitting: a = hi + lo, each with at most 26 significant bits (|a| < 2^996)
constexpr void DetSplit(double a, double* hi, double* lo)
{
	DET_MATH_STRICT
	double c, h;

	c = DET_SPLITTER * a;
	h = c - (c - a);
	*hi = h;
	*lo = a - h;
}

// Dekker's product (no FMA): p + e = a * b exactly (no overflow, no underflow of the error term)
constexpr void DetTwoProd(double a, double b, double* p, double* e)
{
	DET_MATH_STRICT
	double ah, al, bh, bl, t;

	t = a * b;
	DetSplit(a, &ah, &al);
	DetSplit(b, &bh, &bl);
	*e = (((ah * bh - t) + ah * bl) + al * bh) + al * bl;
	*p = t;
}

// Polynomial c[0] + c[1] z + ... + c[N - 1] z^(N - 1), Horner's scheme (one fixed order of operations)
template <int N>
constexpr double DetPoly(const double (&c)[N], double z)
{
	DET_MATH_STRICT
	double s = c[N - 1];

	for (int i = N - 2; i >= 0; i--)
		s = s * z + c[i];

	return s;
}

// Square root, correctly rounded, of a finite x >= 0, as the compiler evaluates it: the digit-by-digit (restoring)
// integer method on the significand. At run time std::sqrt gives the same (IEEE 754 requires correct rounding).
constexpr double DetSqrtExact(double x)
{
	uint64_t b = DetBits(x);
	uint64_t m, root = 0, rem = 0, q;
	int ex;

	if (x == 0.0)
		return x;
	if ((b >> 52) == 0)
	{
		// Subnormal: normalise the significand
		m = b;
		ex = -1074;
		while (m < (1ull << 52))
		{
			m <<= 1;
			ex--;
		}
	}
	else
	{
		m = (b & 0xFFFFFFFFFFFFFull) | (1ull << 52);
		ex = (int)(b >> 52) - 1075;
	}
	// x = m 2^ex with an even ex, m in [2^52, 2^54)
	if (ex & 1)
	{
		m <<= 1;
		ex--;
	}
	// root = floor(sqrt(m 2^54)), 54 bits: two bits of m 2^54 per step (bit pairs below m's are zeros)
	for (int j = 53; j >= 0; j--)
	{
		uint64_t pair = j >= 27 ? (m >> (2 * j - 54)) & 3 : 0;
		uint64_t trial;

		rem = (rem << 2) | pair;
		trial = (root << 2) | 1;
		if (rem >= trial)
		{
			rem -= trial;
			root = (root << 1) | 1;
		}
		else
			root <<= 1;
	}
	// Round to 53 bits: the last bit is the rounding bit (a tie cannot happen: x would need more than 53 bits)
	q = (root >> 1) + (root & 1);

	return (double)q * DetPow2(ex / 2 - 26);
}

constexpr double DetSqrt(double x)
{
	if (std::is_constant_evaluated())
		return DetSqrtExact(x);
	return std::sqrt(x);
}

// -- Argument reduction for sin / cos / tan ------------------------------------------------------------------------------
// x = k pi/2 + r: returns k mod 4, r as r_hi + r_lo (|r| <= ~pi/4)

// Bits j .. j + 31 of 2/pi (bit 1 is the first after the binary point; bits at 0 and before are zero)
constexpr uint32_t DetTwoOverPiBits(int j)
{
	int w, sh;

	if (j + 31 < 1)
		return 0;
	if (j < 1)
		return DET_TWO_OVER_PI[0] >> (1 - j);
	w = (j - 1) / 32;
	sh = (j - 1) % 32;
	if (sh == 0)
		return DET_TWO_OVER_PI[w];
	return (DET_TWO_OVER_PI[w] << sh) | (DET_TWO_OVER_PI[w + 1] >> (32 - sh));
}

// Payne-Hanek reduction (exact integer arithmetic) of any finite x with |x| >= 2^-1000: x (2/pi) mod 4 from a
// 224-bit window of 2/pi's bits (the bits before it contribute multiples of 4), the fraction to 128 bits.
constexpr int DetReduceHuge(double x, double* r_hi, double* r_lo)
{
	DET_MATH_STRICT
	uint64_t b = DetBits(x);
	uint64_t m = (b & 0xFFFFFFFFFFFFFull) | (1ull << 52);
	int ex = (int)((b >> 52) & 0x7FF) - 1075;			// |x| = m 2^ex
	uint64_t ml = m & 0xFFFFFFFFull, mh = m >> 32;
	uint64_t col[9] = {}, carry = 0, f_hi, f_lo;
	uint32_t p[9] = {};
	int q, lz;
	bool neg = false;
	double h, l, ph, pe;

	// m * W, W = window bits ex - 1 .. ex + 222 as a 224-bit integer (little-endian 32-bit limbs, column sums)
	for (int i = 0; i < 7; i++)
	{
		uint64_t a = DetTwoOverPiBits(ex - 1 + 32 * (6 - i));
		uint64_t t1 = ml * a, t2 = mh * a;

		col[i] += t1 & 0xFFFFFFFFull;
		col[i + 1] += t1 >> 32;
		col[i + 1] += t2 & 0xFFFFFFFFull;
		col[i + 2] += t2 >> 32;
	}
	for (int i = 0; i < 9; i++)
	{
		col[i] += carry;
		p[i] = (uint32_t)(col[i] & 0xFFFFFFFFull);
		carry = col[i] >> 32;
	}
	// x (2/pi) = m W 2^-222: bits 223, 222 are the integer part mod 4, bits 221 .. 94 the fraction (128 bits)
	q = (int)((p[6] >> 30) & 3);
	f_hi = ((uint64_t)(p[6] & 0x3FFFFFFFu) << 34) | ((uint64_t)p[5] << 2) | (p[4] >> 30);
	f_lo = ((uint64_t)(p[4] & 0x3FFFFFFFu) << 34) | ((uint64_t)p[3] << 2) | (p[2] >> 30);
	// Fraction >= 1/2: the next k, negative fraction (128-bit two's complement)
	if (f_hi >> 63)
	{
		q = (q + 1) & 3;
		neg = true;
		f_lo = ~f_lo + 1;
		f_hi = ~f_hi + (f_lo == 0 ? 1 : 0);
	}
	// Fraction to double-double: the top 53 bits and the next 53
	if (f_hi == 0)
	{
		f_hi = f_lo;
		f_lo = 0;
		lz = 64;
	}
	else
		lz = 0;
	if (f_hi == 0)
	{
		*r_hi = 0.0;
		*r_lo = 0.0;
		return q;
	}
	{
		int z = std::countl_zero(f_hi);

		if (z > 0)
		{
			f_hi = (f_hi << z) | (f_lo >> (64 - z));
			f_lo <<= z;
		}
		lz += z;
	}
	h = (double)(f_hi >> 11) * DetPow2(-53 - lz);
	l = (double)(((f_hi & 0x7FFull) << 42) | (f_lo >> 22)) * DetPow2(-106 - lz);
	// r = fraction * pi/2
	DetTwoProd(h, DET_PIO2_HI, &ph, &pe);
	pe = pe + (h * DET_PIO2_LO + l * DET_PIO2_HI);
	DetFastTwoSum(ph, pe, &h, &l);
	if (neg)
	{
		h = -h;
		l = -l;
	}
	if (DetSignBit(x))
	{
		h = -h;
		l = -l;
		q = (4 - q) & 3;
	}
	*r_hi = h;
	*r_lo = l;

	return q;
}

// Double: |x| >= DET_TINY_TRIG, finite
constexpr int DetReduce(double x, double* r_hi, double* r_lo)
{
	DET_MATH_STRICT
	double ax = DetAbs(x);
	double k, t, w, r, re;

	if (ax <= DET_PIO4_D)
	{
		*r_hi = x;
		*r_lo = 0.0;
		return 0;
	}
	if (ax < DET_MEDIUM_TRIG)
	{
		// Cody-Waite: k * DET_PIO2_1 and k * DET_PIO2_2 are exact (|k| < 2^19, 33-bit parts), x - k DET_PIO2_1 exact
		k = DetRoundInt(x * DET_INV_PIO2);
		t = x - k * DET_PIO2_1;
		w = k * DET_PIO2_2;
		DetTwoSum(t, -w, &r, &re);
		re = re - k * DET_PIO2_3;
		DetFastTwoSum(r, re, r_hi, r_lo);
		if (DetAbs(*r_hi) >= DET_CANCEL_TRIG)
			return (int)k & 3;
	}

	return DetReduceHuge(x, r_hi, r_lo);
}

// Float (in double): x as a double; error well below float's needs
constexpr int DetReduce(float x, double* r)
{
	DET_MATH_STRICT
	double xd = (double)x;
	double ax = DetAbs(xd);
	double k, lo;

	if (ax <= DET_PIO4_D)
	{
		*r = xd;
		return 0;
	}
	if (ax < DET_MEDIUM_TRIG)
	{
		k = DetRoundInt(xd * DET_INV_PIO2);
		*r = ((xd - k * DET_PIO2_1) - k * DET_PIO2_2) - k * DET_PIO2_3;
		return (int)k & 3;
	}

	return DetReduceHuge(xd, r, &lo);
}

// sin and cos of x from those of r, x = k pi/2 + r (q = k mod 4)
constexpr void DetQuadrant(int q, double s, double c, double* sin_x, double* cos_x)
{
	double a = (q & 1) ? c : s;
	double b = (q & 1) ? s : c;

	*sin_x = (q & 2) ? -a : a;
	*cos_x = ((q + 1) & 2) ? -b : b;
}

// -- sin, cos, tan: float ------------------------------------------------------------------------------------------------
// Reduced in double, minimax polynomials on |r| <= pi/4 (relative error 2^-45.6 sin, 2^-49.7 cos), rounded once

constexpr void DetSinCos(float x, float* s, float* c)
{
	DET_MATH_STRICT
	double r, z, ps, pc, so, co;
	int q;

	if (DetIsNan(x) || DetIsInf(x))
	{
		*s = DetNanF();
		*c = DetNanF();
		return;
	}
	q = DetReduce(x, &r);
	z = r * r;
	ps = r * (1.0 + z * DetPoly(DET_SIN_F, z));		// keeps sin(-0) = -0
	pc = (1.0 - 0.5 * z) + (z * z) * DetPoly(DET_COS_F, z);
	DetQuadrant(q, ps, pc, &so, &co);
	*s = (float)so;
	*c = (float)co;
}

constexpr float DetSin(float x)
{
	float s, c;

	DetSinCos(x, &s, &c);
	return s;
}

constexpr float DetCos(float x)
{
	float s, c;

	DetSinCos(x, &s, &c);
	return c;
}

constexpr float DetTan(float x)
{
	DET_MATH_STRICT
	double r, z, ps, pc;
	int q;

	if (DetIsNan(x) || DetIsInf(x))
		return DetNanF();
	q = DetReduce(x, &r);
	z = r * r;
	ps = r * (1.0 + z * DetPoly(DET_SIN_F, z));		// keeps sin(-0) = -0
	pc = (1.0 - 0.5 * z) + (z * z) * DetPoly(DET_COS_F, z);

	return (float)((q & 1) ? -pc / ps : ps / pc);
}

// DET_MATH_PART2

// -- Self-test -----------------------------------------------------------------------------------------------------------
// Run-time results against the compiler's own (constexpr) evaluation of the same functions: different bits mean the
// run-time code was built differently (contraction, fast-math) - call at start-up where determinism matters

inline bool DetMathSelfTest()
{
	static constexpr float in_f[4] = { 0.5f, -2.75f, 100.0f, 1.0e7f };
	static constexpr float sin_f[4] = { DetSin(0.5f), DetSin(-2.75f), DetSin(100.0f), DetSin(1.0e7f) };
	static constexpr float cos_f[4] = { DetCos(0.5f), DetCos(-2.75f), DetCos(100.0f), DetCos(1.0e7f) };
	volatile float vf;
	bool ok = true;

	for (int i = 0; i < 4; i++)
	{
		vf = in_f[i];
		ok = ok && DetBits(DetSin((float)vf)) == DetBits(sin_f[i]) && DetBits(DetCos((float)vf)) == DetBits(cos_f[i]);
	}

	return ok;
}

// -- End -----------------------------------------------------------------------------------------------------------------
#if defined(__clang__)
#elif defined(__GNUC__)
#pragma GCC pop_options
#elif defined(_MSC_VER)
#pragma float_control(pop)
#endif

#endif
