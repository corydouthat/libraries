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
// 2 atanh(s) = 2s + 2s^3 / 3 + s^5 L(s^2), |s| <= 3 - 2 sqrt(2) (L[0] also as hi + lo): minimax (Remez), degree 8; max relative error 2^-74.5 (of g: 2^-64.8)
inline constexpr double DET_LOG_D[9] = { 0x1.999999999999ap-2, 0x1.2492492492491p-2, 0x1.c71c71c71cfdcp-3, 0x1.745d1745132c9p-3, 0x1.3b13b1bc8bb9dp-3, 0x1.1110dfa73d0e9p-3, 0x1.e1f7fc29cd708p-4, 0x1.ac4a68ad8d51bp-4, 0x1.b8d536a2717aap-4 };
inline constexpr double DET_LOG_D0_LO = -0x1.995e9b7039a49p-56;	// DET_LOG_D[0] + this: L[0] to 106 bits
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
constexpr bool DetIsNanOrInf(float x) { return (DetBits(x) & 0x7F800000u) == 0x7F800000u; }
constexpr bool DetIsNanOrInf(double x) { return (DetBits(x) & 0x7FF0000000000000ull) == 0x7FF0000000000000ull; }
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

// The same polynomial without its first coefficient, divided by z: c[1] + c[2] z + ... + c[N - 1] z^(N - 2)
template <int N>
constexpr double DetPolyFrom1(const double (&c)[N], double z)
{
	DET_MATH_STRICT
	double s = c[N - 1];

	for (int i = N - 2; i >= 1; i--)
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

	// Note: no separate branch for |x| <= pi/4 (an unpredictable one for angles in [-pi, pi]): k = 0 gives r = x
	if (ax < DET_MEDIUM_TRIG)
	{
		k = DetRoundInt(xd * DET_INV_PIO2);
		*r = ((xd - k * DET_PIO2_1) - k * DET_PIO2_2) - k * DET_PIO2_3;
		return (int)k & 3;
	}

	return DetReduceHuge(xd, r, &lo);
}

// sin and cos of x from those of r, x = k pi/2 + r (q = k mod 4): q 1 and 3 swap them, signs by quadrant.
// Branch-free on the bits (exact): the quadrant of an angle in [-pi, pi] is unpredictable for a branch.
constexpr void DetQuadrant(int q, double s, double c, double* sin_x, double* cos_x)
{
	uint64_t bs = DetBits(s), bc = DetBits(c);
	uint64_t swap = (uint64_t)0 - (uint64_t)(q & 1);					// all ones: swap
	uint64_t a = bs ^ ((bs ^ bc) & swap);
	uint64_t b = bc ^ ((bs ^ bc) & swap);

	*sin_x = DetFromBitsD(a ^ ((uint64_t)(q & 2) << 62));				// q 2, 3: -
	*cos_x = DetFromBitsD(b ^ ((uint64_t)((q + 1) & 2) << 62));		// q 1, 2: -
}

// -- sin, cos, tan: float ------------------------------------------------------------------------------------------------
// Reduced in double, minimax polynomials on |r| <= pi/4 (relative error 2^-45.6 sin, 2^-49.7 cos), rounded once

constexpr void DetSinCos(float x, float* s, float* c)
{
	DET_MATH_STRICT
	double r, z, ps, pc, so, co;
	int q;

	if (DetIsNanOrInf(x))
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

	if (DetIsNanOrInf(x))
		return DetNanF();
	q = DetReduce(x, &r);
	z = r * r;
	ps = r * (1.0 + z * DetPoly(DET_SIN_F, z));		// keeps sin(-0) = -0
	pc = (1.0 - 0.5 * z) + (z * z) * DetPoly(DET_COS_F, z);

	return (float)((q & 1) ? -pc / ps : ps / pc);
}

// -- sin, cos, tan: double -----------------------------------------------------------------------------------------------
// Reduced to r_hi + r_lo (|r| <= pi/4); sin(r_hi + r_lo) = sin(r_hi) + r_lo cos(r_hi), cos(r_hi + r_lo) =
// cos(r_hi) - r_lo sin(r_hi); 1 - r^2/2 is kept exact with Fast2Sum. Minimax polynomials (2^-55.5 sin, 2^-59.5 cos).

// sin and cos of r_hi + r_lo: each as a head and a tail (s_hi + s_lo, c_hi + c_lo)
constexpr void DetSinCosKernel(double r, double r_lo, double* s_hi, double* s_lo, double* c_hi, double* c_lo)
{
	DET_MATH_STRICT
	double z, ze, hz, w;

	DetTwoProd(r, r, &z, &ze);				// r^2 exactly: cos's 1 - r^2/2 is then exact as w + ((1 - w) - hz) - ze/2
	hz = 0.5 * z;
	w = 1.0 - hz;
	*s_hi = r;
	*s_lo = (r * z) * DetPoly(DET_SIN_D, z) + r_lo * w;
	*c_hi = w;
	*c_lo = (((1.0 - w) - hz) - 0.5 * ze) + ((z * z) * DetPoly(DET_COS_D, z) - r * r_lo);
}

constexpr void DetSinCos(double x, double* s, double* c)
{
	DET_MATH_STRICT
	double r, r_lo, sh, sl, ch, cl;
	int q;

	if (DetIsNanOrInf(x))
	{
		*s = DetNanD();
		*c = DetNanD();
		return;
	}
	if (DetAbs(x) < DET_TINY_TRIG)
	{
		*s = x;
		*c = 1.0;
		return;
	}
	q = DetReduce(x, &r, &r_lo);
	DetSinCosKernel(r, r_lo, &sh, &sl, &ch, &cl);
	DetQuadrant(q, sh + sl, ch + cl, s, c);
}

constexpr double DetSin(double x)
{
	double s, c;

	DetSinCos(x, &s, &c);
	return s;
}

constexpr double DetCos(double x)
{
	double s, c;

	DetSinCos(x, &s, &c);
	return c;
}

// sin and cos of r_hi + r_lo for tan: as DetSinCosKernel, with the polynomials' first terms (c0 r^3, c0' r^4) as
// double-doubles too, so each of sin and cos is good to ~2^-60 before the division
constexpr void DetSinCosKernelAcc(double r, double r_lo, double* s_hi, double* s_lo, double* c_hi, double* c_lo)
{
	DET_MATH_STRICT
	double z, ze, hz, w, a, ae, b, be, sh, sl, z2, z2e;

	DetTwoProd(r, r, &z, &ze);
	hz = 0.5 * z;
	w = 1.0 - hz;
	// sin: r + c0 r^3 + r^5 S'(z) + r_lo w
	DetTwoProd(r, z, &a, &ae);
	ae = ae + r * ze;
	DetTwoProd(a, DET_SIN_D[0], &b, &be);
	be = be + ae * DET_SIN_D[0];
	DetFastTwoSum(r, b, &sh, &sl);
	*s_hi = sh;
	*s_lo = sl + (be + ((a * z) * DetPolyFrom1(DET_SIN_D, z) + r_lo * w));
	// cos: w + ((1 - w) - hz - ze/2) + c0' z^2 + z^3 C'(z) - r r_lo
	DetTwoProd(z, z, &z2, &z2e);
	z2e = z2e + 2.0 * z * ze;
	DetTwoProd(z2, DET_COS_D[0], &b, &be);
	be = be + z2e * DET_COS_D[0];
	DetFastTwoSum(w, b, &sh, &sl);
	*c_hi = sh;
	*c_lo = sl + ((((1.0 - w) - hz) - 0.5 * ze) + (be + ((z2 * z) * DetPolyFrom1(DET_COS_D, z) - r * r_lo)));
}

// tan = sin / cos (odd quadrants: -cos / sin), the quotient corrected with its exact remainder (Dekker's product)
constexpr double DetTan(double x)
{
	DET_MATH_STRICT
	double r, r_lo, sh, sl, ch, cl, nh, nl, dh, dl, t, p, pe, t_lo;
	int q;

	if (DetIsNanOrInf(x))
		return DetNanD();
	if (DetAbs(x) < DET_TINY_TRIG)
		return x;
	q = DetReduce(x, &r, &r_lo);
	DetSinCosKernelAcc(r, r_lo, &sh, &sl, &ch, &cl);
	if (q & 1)
	{
		DetFastTwoSum(-ch, -cl, &nh, &nl);
		DetFastTwoSum(sh, sl, &dh, &dl);
	}
	else
	{
		DetFastTwoSum(sh, sl, &nh, &nl);
		DetFastTwoSum(ch, cl, &dh, &dl);
	}
	t = nh / dh;
	DetTwoProd(t, dh, &p, &pe);
	t_lo = ((((nh - p) - pe) + nl) - t * dl) / dh;

	return t + t_lo;
}

// -- atan2, atan ---------------------------------------------------------------------------------------------------------
// Octant fold: a = min(|x|, |y|), b = max, atan(a / b) in [0, pi/4]; then the reduction atan(t) = atan(c) +
// atan((t - c) / (1 + t c)) with c = 0, tan(pi/8) or 1, chosen so |u| <= tan(pi/16), computed as
// u = (a - c b) / (b + c a) - one division. Minimax polynomial on |u| <= tan(pi/16). The octant's constant and
// atan(c) are one table entry (DET_ATAN_K: C + s atan(c_k)); result = K + s atan(u), then y's sign.

// Special cases of atan2 (C Annex F); true if handled (result in r)
template <typename T>
constexpr bool DetAtan2Special(T y, T x, T pi, T pio2, T pio4, T* r)
{
	T ay = DetAbs(y), ax = DetAbs(x);
	bool neg_y = DetSignBit(y), neg_x = DetSignBit(x);
	T v;

	if (ay == (T)0)
		v = neg_x ? pi : (T)0;
	else if (ax == (T)0)
		v = pio2;
	else if (DetIsInf(ax))
		v = DetIsInf(ay) ? (neg_x ? (T)3 * pio4 : pio4) : (neg_x ? pi : (T)0);
	else if (DetIsInf(ay))
		v = pio2;
	else
		return false;
	*r = neg_y ? -v : v;

	return true;
}

constexpr float DetAtan2(float y, float x)
{
	DET_MATH_STRICT
	double a, b, c, u, z, t, res;
	int o, k;
	float sp;

	if (DetIsNan(x) || DetIsNan(y))
		return DetNanF();
	if (DetAtan2Special(y, x, (float)DET_PI_HI, (float)DET_PIO2_HI, (float)DET_PIO4_HI, &sp))
		return sp;
	// Float range in double: no overflow, underflow or scaling to worry about
	a = DetAbs((double)y);
	b = DetAbs((double)x);
	o = DetSignBit(x) ? 2 : 0;
	if (a > b)
	{
		t = a;
		a = b;
		b = t;
		o |= 1;
	}
	k = (a > DET_TAN_PI16 * b ? 1 : 0) + (a > DET_TAN_3PI16 * b ? 1 : 0);
	c = k == 0 ? 0.0 : k == 1 ? DET_TAN_PI8 : 1.0;
	u = (a - c * b) / (b + c * a);
	z = u * u;
	t = u + (u * z) * DetPoly(DET_ATAN_F, z);
	res = DET_ATAN_K_HI[o * 3 + k] + DET_ATAN_S[o] * t;

	return (float)(DetSignBit(y) ? -res : res);
}

constexpr double DetAtan2(double y, double x)
{
	DET_MATH_STRICT
	double a, b, c, t, u, u_lo, z, tail, p, pe, n, ne, d, de, h, he, res;
	int o, k;

	if (DetIsNan(x) || DetIsNan(y))
		return DetNanD();
	if (DetAtan2Special(y, x, DET_PI_HI, DET_PIO2_HI, DET_PIO4_HI, &res))
		return res;
	a = DetAbs(y);
	b = DetAbs(x);
	o = DetSignBit(x) ? 2 : 0;
	if (a > b)
	{
		t = a;
		a = b;
		b = t;
		o |= 1;
	}
	if (a <= 0x1p-28 * b)
	{
		// Tiny ratio: atan(t) = t correctly rounded (t^3/3 < 2^-56 t)
		k = 0;
		u = a / b;
		u_lo = 0.0;
		tail = 0.0;
	}
	else
	{
		// Scale into a safe range for Dekker's products (exact: powers of two, a >= 2^-28 b)
		if (b > 0x1p500)
		{
			a = a * 0x1p-600;
			b = b * 0x1p-600;
		}
		else if (b < 0x1p-500)
		{
			a = a * 0x1p600;
			b = b * 0x1p600;
		}
		k = (a > DET_TAN_PI16 * b ? 1 : 0) + (a > DET_TAN_3PI16 * b ? 1 : 0);
		c = k == 0 ? 0.0 : k == 1 ? DET_TAN_PI8 : 1.0;
		// Numerator a - c b and denominator b + c a as double-doubles
		DetTwoProd(c, b, &p, &pe);
		DetTwoSum(a, -p, &n, &ne);
		ne = ne - pe;
		DetTwoProd(c, a, &p, &pe);
		DetTwoSum(b, p, &d, &de);
		de = de + pe;
		// u = n / d with its correction from the exact remainder
		u = n / d;
		DetTwoProd(u, d, &p, &pe);
		u_lo = ((((n - p) - pe) + ne) - u * de) / d;
		z = u * u;
		tail = (u * z) * DetPoly(DET_ATAN_D, z);
	}
	DetTwoSum(DET_ATAN_K_HI[o * 3 + k], DET_ATAN_S[o] * u, &h, &he);
	res = h + (he + (DET_ATAN_K_LO[o * 3 + k] + DET_ATAN_S[o] * (u_lo + tail)));

	return DetSignBit(y) ? -res : res;
}

// atan(x) = atan2(x, 1)
constexpr float DetAtan(float x)
{
	return DetAtan2(x, 1.0f);
}

constexpr double DetAtan(double x)
{
	return DetAtan2(x, 1.0);
}

// -- asin, acos ----------------------------------------------------------------------------------------------------------
// |x| <= 1/2: asin(x) = x + x^3 R(x^2) (minimax). |x| > 1/2: the half-angle identity asin(x) = pi/2 - 2 asin(s),
// s = sqrt((1 - |x|) / 2) <= 1/2, with s's rounding error recovered exactly (s_lo = (w - s^2) / 2s, Dekker's product).
// acos from the same pieces: pi/2 - asin(x), 2 asin(s), pi - 2 asin(s). Float: the double functions, rounded once.

// asin(s) - s for s = sqrt(w) as s + s_lo; also returns s, s_lo
constexpr double DetAsinHalf(double w, double* s, double* s_lo)
{
	DET_MATH_STRICT
	double r, p, pe;

	r = DetSqrt(w);
	DetTwoProd(r, r, &p, &pe);
	*s = r;
	*s_lo = ((w - p) - pe) / (r + r);

	return (r * w) * DetPoly(DET_ASIN_D, w);
}

constexpr double DetAsin(double x)
{
	DET_MATH_STRICT
	double ax = DetAbs(x);
	double z, w, s, s_lo, tail, h, e, res;

	if (DetIsNan(x) || ax > 1.0)
		return DetNanD();
	if (ax <= 0.5)
	{
		z = x * x;
		return x + (x * z) * DetPoly(DET_ASIN_D, z);
	}
	if (ax == 1.0)
		res = DET_PIO2_HI;
	else
	{
		w = 0.5 * (1.0 - ax);
		tail = DetAsinHalf(w, &s, &s_lo);
		DetTwoSum(DET_PIO2_HI, -2.0 * s, &h, &e);
		res = h + (e + (DET_PIO2_LO - 2.0 * (s_lo + tail)));
	}

	return DetSignBit(x) ? -res : res;
}

constexpr double DetAcos(double x)
{
	DET_MATH_STRICT
	double ax = DetAbs(x);
	double z, w, s, s_lo, tail, h, e;

	if (DetIsNan(x) || ax > 1.0)
		return DetNanD();
	if (ax <= 0.5)
	{
		z = x * x;
		tail = (x * z) * DetPoly(DET_ASIN_D, z);
		DetTwoSum(DET_PIO2_HI, -x, &h, &e);
		return h + (e + (DET_PIO2_LO - tail));
	}
	if (x == 1.0)
		return 0.0;
	if (x == -1.0)
		return DET_PI_HI;
	w = 0.5 * (1.0 - ax);
	tail = DetAsinHalf(w, &s, &s_lo);
	if (x > 0.0)
		return 2.0 * s + 2.0 * (s_lo + tail);
	DetTwoSum(DET_PI_HI, -2.0 * s, &h, &e);

	return h + (e + (DET_PI_LO - 2.0 * (s_lo + tail)));
}

constexpr float DetAsin(float x)
{
	if (DetIsNan(x))
		return DetNanF();
	return (float)DetAsin((double)x);
}

constexpr float DetAcos(float x)
{
	if (DetIsNan(x))
		return DetNanF();
	return (float)DetAcos((double)x);
}

// -- exp -----------------------------------------------------------------------------------------------------------------
// Tang's table method: x = (16 k + j) ln2/16 + r, |r| <= ln2/32 (Cody-Waite, two-part ln2/16), exp(x) =
// 2^k 2^(j/16) exp(r); 2^(j/16) from the table (hi + lo), exp(r) - 1 a minimax polynomial. Results near overflow and
// underflow: the scaling by 2^k in two exact-or-once-rounded steps.

// 2^k y for -1100 < k < 1100 (one rounding at most: the result's)
constexpr double DetScale(double y, int k)
{
	DET_MATH_STRICT
	int k1;

	if (k >= -1020 && k <= 1020)
		return y * DetPow2(k);
	k1 = k / 2;

	return (y * DetPow2(k1)) * DetPow2(k - k1);
}

// exp(hi + lo), |lo| <= 2^-40 |hi|, DET_EXP_UNDER <= hi <= DET_EXP_OVER
constexpr double DetExpKernel(double hi, double lo)
{
	DET_MATH_STRICT
	double md = DetRoundInt(hi * DET_INV_LN2_16);
	int m = (int)md;
	int j = m & 15;
	int k = (m - j) / 16;
	double r, re, p, q, th, tl, y;

	DetTwoSum(hi - md * DET_LN2_16_1, -(md * DET_LN2_16_2), &r, &re);
	re = re + lo;
	// exp(r + re) - 1 = q0 + re (1 + q0), q0 = r + r^2 E(r)
	p = (r * r) * DetPoly(DET_EXP_D, r);
	q = r + (p + re * (1.0 + (r + p)));
	th = DET_EXP2_16_HI[j];
	tl = DET_EXP2_16_LO[j];
	y = th + (th * q + tl * (1.0 + q));

	return DetScale(y, k);
}

constexpr double DetExp(double x)
{
	if (DetIsNan(x))
		return DetNanD();
	if (x > DET_EXP_OVER)
		return DetInfD();
	if (x < DET_EXP_UNDER)
		return 0.0;
	return DetExpKernel(x, 0.0);
}

// Float: exp(t) for a double t in float's range (DET_EXPF_UNDER .. DET_EXPF_OVER), relative error ~2^-45
constexpr double DetExpKernelF(double t)
{
	DET_MATH_STRICT
	double md = DetRoundInt(t * DET_INV_LN2_16);
	int m = (int)md;
	int j = m & 15;
	int k = (m - j) / 16;
	double r = (t - md * DET_LN2_16_1) - md * DET_LN2_16_2;
	double q = r + (r * r) * DetPoly(DET_EXP_F, r);
	double th = DET_EXP2_16_HI[j];

	return (th + th * q) * DetPow2(k);
}

constexpr float DetExp(float x)
{
	if (DetIsNan(x))
		return DetNanF();
	if (x > DET_EXPF_OVER)
		return DetInfF();
	if (x < DET_EXPF_UNDER)
		return 0.0f;
	return (float)DetExpKernelF((double)x);
}

// -- log -----------------------------------------------------------------------------------------------------------------
// x = 2^e m, sqrt(1/2) <= m < sqrt(2); log(m) = 2 atanh(s), s = (m - 1) / (m + 1), |s| <= 3 - 2 sqrt(2): 2s + 2s^3/3 +
// s^5 L(s^2) (minimax), the leading terms in double-double arithmetic; plus e ln2 (two-part ln2). Result as hi + lo
// (relative error ~2^-63) - pow uses both, log returns hi.

// Finite x > 0. full: also s^5's first coefficient term as a double-double (relative error ~2^-70, for pow);
// otherwise ~2^-62
constexpr void DetLogKernel(double x, bool full, double* hi, double* lo)
{
	DET_MATH_STRICT
	uint64_t b = DetBits(x);
	int e = 0;
	double m, f, d, de, s, s_lo, p, pe, z, ze, c3, c3e, t3, t3e, c5, c5e, t5, t5e, tail, l, le, l2, le2, eh, el, sh, se;

	if ((b >> 52) == 0)
	{
		// Subnormal: scale by 2^54 (exact)
		b = DetBits(x * 0x1p54);
		e = -54;
	}
	e += (int)(b >> 52) - 1023;
	m = DetFromBitsD((b & 0xFFFFFFFFFFFFFull) | 0x3FF0000000000000ull);
	if (m > DET_SQRT2)
	{
		m = 0.5 * m;
		e++;
	}
	f = m - 1.0;								// exact (Sterbenz)
	// s = f / (2 + f) as s + s_lo
	DetFastTwoSum(2.0, f, &d, &de);
	s = f / d;
	DetTwoProd(s, d, &p, &pe);
	s_lo = (((f - p) - pe) - s * de) / d;
	// z = s^2, s^3, (2/3) s^3 as double-doubles
	DetTwoProd(s, s, &z, &ze);
	ze = ze + 2.0 * s * s_lo;
	DetTwoProd(s, z, &c3, &c3e);
	c3e = c3e + (s * ze + s_lo * z);
	DetTwoProd(c3, DET_TWO_THIRDS_HI, &t3, &t3e);
	t3e = t3e + (c3 * DET_TWO_THIRDS_LO + c3e * DET_TWO_THIRDS_HI);
	// log(m) = 2s + (2/3) s^3 + s^5 L(z)
	DetFastTwoSum(2.0 * s, t3, &l, &le);
	if (full)
	{
		// L[0] s^5 as a double-double, the rest of the polynomial in double
		DetTwoProd(c3, z, &c5, &c5e);
		c5e = c5e + (c3 * ze + c3e * z);
		DetTwoProd(c5, DET_LOG_D[0], &t5, &t5e);
		t5e = t5e + (c5 * DET_LOG_D0_LO + c5e * DET_LOG_D[0]);
		tail = (c5 * z) * DetPolyFrom1(DET_LOG_D, z);
		DetFastTwoSum(l, t5, &l2, &le2);
		l = l2;
		le = (le + le2) + ((2.0 * s_lo + t3e) + (t5e + tail));
	}
	else
	{
		tail = (c3 * z) * DetPoly(DET_LOG_D, z);
		le = le + ((2.0 * s_lo + t3e) + tail);
	}
	// + e ln2 (e DET_LN2_1 exact)
	eh = (double)e * DET_LN2_1;
	el = (double)e * DET_LN2_2;
	DetTwoSum(eh, l, &sh, &se);
	se = se + (le + el);
	DetFastTwoSum(sh, se, hi, lo);
}

constexpr double DetLog(double x)
{
	double hi, lo;

	if (DetIsNan(x) || x < 0.0)
		return DetNanD();
	if (x == 0.0)
		return -DetInfD();
	if (DetIsInf(x))
		return x;
	DetLogKernel(x, false, &hi, &lo);

	return hi;
}

constexpr float DetLog(float x)
{
	DET_MATH_STRICT
	uint64_t b;
	int e;
	double m, f, s, z;

	if (DetIsNan(x) || x < 0.0f)
		return DetNanF();
	if (x == 0.0f)
		return -DetInfF();
	if (DetIsInf(x))
		return x;
	// In double: float's subnormals are normal
	b = DetBits((double)x);
	e = (int)(b >> 52) - 1023;
	m = DetFromBitsD((b & 0xFFFFFFFFFFFFFull) | 0x3FF0000000000000ull);
	if (m > DET_SQRT2)
	{
		m = 0.5 * m;
		e++;
	}
	f = m - 1.0;
	s = f / (2.0 + f);
	z = s * s;

	return (float)((double)e * DET_LN2_1 + ((double)e * DET_LN2_2 + (2.0 * s + (s * z) * DetPoly(DET_LOG_F, z))));
}

// log in plain double arithmetic for float pow: x > 0 finite, a float's value; relative error ~2^-52
constexpr double DetLogKernelF(double x)
{
	DET_MATH_STRICT
	uint64_t b = DetBits(x);
	int e = (int)(b >> 52) - 1023;
	double m = DetFromBitsD((b & 0xFFFFFFFFFFFFFull) | 0x3FF0000000000000ull);
	double f, s, z;

	if (m > DET_SQRT2)
	{
		m = 0.5 * m;
		e++;
	}
	f = m - 1.0;
	s = f / (2.0 + f);
	z = s * s;

	return (double)e * DET_LN2_1 + ((double)e * DET_LN2_2 + (2.0 * s + (s * z) * (DET_TWO_THIRDS_HI +
		z * DetPoly(DET_LOG_D, z))));
}

// -- pow -----------------------------------------------------------------------------------------------------------------
// pow(x, y) = exp(y log x): log as a double-double, the product as a double-double (Dekker), exp of it. Special cases
// as C Annex F; a negative x with an integer y gives the sign of x^|y|'s parity.

// y: 0 not an integer, 1 even integer, 2 odd integer (finite y)
constexpr int DetIntKind(double y)
{
	uint64_t b = DetBits(y);
	int ex = (int)((b >> 52) & 0x7FF) - 1023;
	uint64_t m = (b & 0xFFFFFFFFFFFFFull) | (1ull << 52);

	if (y == 0.0)
		return 1;
	if (ex < 0)
		return 0;
	if (ex >= 53)
		return 1;
	if (m & ((1ull << (52 - ex)) - 1))
		return 0;
	return ((m >> (52 - ex)) & 1) ? 2 : 1;
}

// Special cases (C Annex F); true if handled. Also gives the sign of a negative x's result.
template <typename T>
constexpr bool DetPowSpecial(T x, T y, T nan, T inf, T* r, bool* negate)
{
	T ax = DetAbs(x);
	int kind;
	T v;

	*negate = false;
	if (y == (T)0 || x == (T)1)
	{
		*r = (T)1;
		return true;
	}
	if (DetIsNan(x) || DetIsNan(y))
	{
		*r = nan;
		return true;
	}
	if (DetIsInf(y))
	{
		if (ax == (T)1)
			*r = (T)1;
		else
			*r = ((ax > (T)1) == (y > (T)0)) ? inf : (T)0;
		return true;
	}
	kind = DetIntKind((double)y);
	if (x == (T)0 || DetIsInf(x))
	{
		v = ((x == (T)0) == (y < (T)0)) ? inf : (T)0;
		*r = (DetSignBit(x) && kind == 2) ? -v : v;
		return true;
	}
	if (x < (T)0)
	{
		if (kind == 0)
		{
			*r = nan;
			return true;
		}
		*negate = kind == 2;
	}

	return false;
}

constexpr double DetPow(double x, double y)
{
	DET_MATH_STRICT
	double r, lh, ll, th, tl, ay = DetAbs(y);
	bool negate;

	if (DetPowSpecial(x, y, DetNanD(), DetInfD(), &r, &negate))
		return r;
	DetLogKernel(DetAbs(x), true, &lh, &ll);
	if (ay > 0x1p64 || ay < 0x1p-64)
	{
		// Far outside the range where the product's low part matters (|log x| >= ~2^-53 for x != 1)
		th = y * lh;
		tl = 0.0;
	}
	else
	{
		DetTwoProd(y, lh, &th, &tl);
		tl = tl + y * ll;
	}
	if (th > DET_EXP_OVER)
		r = DetInfD();
	else if (th < DET_EXP_UNDER)
		r = 0.0;
	else
		r = DetExpKernel(th, tl);

	return negate ? -r : r;
}

constexpr float DetPow(float x, float y)
{
	DET_MATH_STRICT
	double t;
	float r;
	bool negate;

	if (DetPowSpecial(x, y, DetNanF(), DetInfF(), &r, &negate))
		return r;
	t = (double)y * DetLogKernelF(DetAbs((double)x));
	if (t > (double)DET_EXPF_OVER)
		r = DetInfF();
	else if (t < (double)DET_EXPF_UNDER)
		r = 0.0f;
	else
		r = (float)DetExpKernelF(t);

	return negate ? -r : r;
}

// -- cbrt ----------------------------------------------------------------------------------------------------------------
// x = 2^(3q + i) m, m in [1, 2): cbrt(x) = 2^q cbrt(2^i m). A minimax first guess (2^-16.7), one Halley step (cubic
// convergence), and for double one Newton step with the exact residual y^3 - a (Dekker's products).

// Cube root of a = 2^i m (exponent part q returned separately); finite x != 0. steps: false for float
constexpr double DetCbrtKernel(double x, bool full, int* q_out)
{
	DET_MATH_STRICT
	uint64_t b = DetBits(x);
	int e = 0, q, i;
	double m, a, y, y3, p, pe, c, ce, res;

	if ((b >> 52 & 0x7FF) == 0)
	{
		b = DetBits(x * 0x1p54);
		e = -54;
	}
	e += (int)((b >> 52) & 0x7FF) - 1023;
	m = DetFromBitsD((b & 0xFFFFFFFFFFFFFull) | 0x3FF0000000000000ull);
	q = e >= 0 ? e / 3 : -((2 - e) / 3);
	i = e - 3 * q;
	a = m * DetPow2(i);
	y = DetPoly(DET_CBRT, m) * DET_CBRT2[i];
	// Halley: y (y^3 + 2a) / (2 y^3 + a)
	y3 = (y * y) * y;
	y = y * ((y3 + 2.0 * a) / (2.0 * y3 + a));
	if (full)
	{
		// Newton with the exact residual y^3 - a
		DetTwoProd(y, y, &p, &pe);
		DetTwoProd(p, y, &c, &ce);
		ce = ce + pe * y;
		res = (c - a) + ce;
		y = y - res / (3.0 * p);
	}
	*q_out = q;

	return y;
}

constexpr double DetCbrt(double x)
{
	double y;
	int q;

	if (DetIsNan(x))
		return DetNanD();
	if (x == 0.0 || DetIsInf(x))
		return x;
	y = DetCbrtKernel(DetAbs(x), true, &q) * DetPow2(q);

	return DetSignBit(x) ? -y : y;
}

constexpr float DetCbrt(float x)
{
	double y;
	int q;

	if (DetIsNan(x))
		return DetNanF();
	if (x == 0.0f || DetIsInf(x))
		return x;
	y = DetCbrtKernel(DetAbs((double)x), false, &q) * DetPow2(q);

	return (float)(DetSignBit(x) ? -y : y);
}


// -- Self-test -----------------------------------------------------------------------------------------------------------
// Known inputs -> exact expected bits, for float and double. The static_asserts check them with the compiler's own
// (constexpr) evaluation on every compiler that includes this header; DetMathSelfTest() checks them at run time -
// different bits there mean the run-time code was built differently (contraction, fast-math): call it at start-up
// where determinism matters.

enum detMathFn
{
	DET_FN_SIN, DET_FN_COS, DET_FN_TAN, DET_FN_ATAN, DET_FN_ATAN2, DET_FN_ASIN, DET_FN_ACOS, DET_FN_EXP, DET_FN_LOG,
	DET_FN_POW, DET_FN_CBRT
};

template <typename T>
constexpr T DetMathEval(int fn, T a, T b)
{
	switch (fn)
	{
	case DET_FN_SIN: return DetSin(a);
	case DET_FN_COS: return DetCos(a);
	case DET_FN_TAN: return DetTan(a);
	case DET_FN_ATAN: return DetAtan(a);
	case DET_FN_ATAN2: return DetAtan2(a, b);
	case DET_FN_ASIN: return DetAsin(a);
	case DET_FN_ACOS: return DetAcos(a);
	case DET_FN_EXP: return DetExp(a);
	case DET_FN_LOG: return DetLog(a);
	case DET_FN_POW: return DetPow(a, b);
	case DET_FN_CBRT: return DetCbrt(a);
	}
	return a;
}

struct detMathCheckF
{
	int fn;
	float a, b;
	uint32_t bits;
};

struct detMathCheckD
{
	int fn;
	double a, b;
	uint64_t bits;
};

// Expected bits: printed by the compiler's constexpr evaluation (GCC 16); every compiler must agree
inline constexpr detMathCheckF DET_MATH_CHECKS_F[] =
{
	{ DET_FN_SIN, 0.5f, 0.0f, 0x3EF57744 },
	{ DET_FN_SIN, 1.0e6f, 0.0f, 0xBEB33259 },
	{ DET_FN_SIN, 1.0e22f, 0.0f, 0xBF3BECC4 },
	{ DET_FN_COS, -2.75f, 0.0f, 0xBF6C9F15 },
	{ DET_FN_COS, 3.0e38f, 0.0f, 0xBEF7F57C },
	{ DET_FN_TAN, 1.2f, 0.0f, 0x40249E23 },
	{ DET_FN_TAN, 1.0e10f, 0.0f, 0xBF0EF000 },
	{ DET_FN_ATAN, 0.3f, 0.0f, 0x3E9539D4 },
	{ DET_FN_ATAN, -7.5f, 0.0f, 0xBFB81868 },
	{ DET_FN_ATAN2, 1.5f, -2.25f, 0x40236E05 },
	{ DET_FN_ATAN2, -3.0e-5f, 4.0f, 0xB6FBA882 },
	{ DET_FN_ASIN, 0.3f, 0.0f, 0x3E9C00AD },
	{ DET_FN_ASIN, -0.87f, 0.0f, 0xBF8710DF },
	{ DET_FN_ACOS, 0.6f, 0.0f, 0x3F6D6338 },
	{ DET_FN_ACOS, -0.95f, 0.0f, 0x4034BCF1 },
	{ DET_FN_EXP, 1.5f, 0.0f, 0x408F69FF },
	{ DET_FN_EXP, -100.5f, 0.0f, 0x00000010 },
	{ DET_FN_LOG, 0.01f, 0.0f, 0xC0935D8E },
	{ DET_FN_LOG, 1.0e-40f, 0.0f, 0xC2B834F2 },
	{ DET_FN_POW, 1.7f, 3.3f, 0x40B85854 },
	{ DET_FN_POW, -2.5f, 7.0f, 0xC4189680 },
	{ DET_FN_POW, 0.9f, 600.5f, 0x11D32636 },
	{ DET_FN_CBRT, 10.0f, 0.0f, 0x4009E242 },
	{ DET_FN_CBRT, -3.0e-40f, 0.0f, 0xA996BE2C }
};
inline constexpr detMathCheckD DET_MATH_CHECKS_D[] =
{
	{ DET_FN_SIN, 0.5, 0.0, 0x3FDEAEE8744B05F0ull },
	{ DET_FN_SIN, 1.0e6, 0.0, 0xBFD6664B2568D867ull },
	{ DET_FN_SIN, 1.0e22, 0.0, 0xBFEB453AB76BF397ull },
	{ DET_FN_COS, -2.75, 0.0, 0xBFED93E294FAED14ull },
	{ DET_FN_COS, 1.0e300, 0.0, 0xBFE2699022ADC4C1ull },
	{ DET_FN_TAN, 1.2, 0.0, 0x400493C43ACB164Dull },
	{ DET_FN_TAN, 1.0e10, 0.0, 0xBFE1DE000F443F50ull },
	{ DET_FN_ATAN, 0.3, 0.0, 0x3FD2A73A661EAF06ull },
	{ DET_FN_ATAN, -7.5, 0.0, 0xBFF7030CF9403197ull },
	{ DET_FN_ATAN2, 1.5, -2.25, 0x40046DC09EC29433ull },
	{ DET_FN_ATAN2, -3.0e-5, 4.0, 0xBEDF75104D5294E4ull },
	{ DET_FN_ASIN, 0.3, 0.0, 0x3FD380159E14F6FEull },
	{ DET_FN_ASIN, -0.87, 0.0, 0xBFF0E21BD416BA16ull },
	{ DET_FN_ACOS, 0.6, 0.0, 0x3FEDAC670561BB50ull },
	{ DET_FN_ACOS, -0.95, 0.0, 0x4006979E34F1B091ull },
	{ DET_FN_EXP, 1.5, 0.0, 0x4011ED3FE64FC541ull },
	{ DET_FN_EXP, -740.3, 0.0, 0x000000000000003Full },
	{ DET_FN_LOG, 0.01, 0.0, 0xC0126BB1BBB55515ull },
	{ DET_FN_LOG, 5.0e-310, 0.0, 0xC086418918519E41ull },
	{ DET_FN_POW, 1.7, 3.3, 0x40170B0A6F6ECCFAull },
	{ DET_FN_POW, -2.5, 7.0, 0xC08312D000000000ull },
	{ DET_FN_POW, 0.9, 6000.5, 0x06EDF84520E30A86ull },
	{ DET_FN_CBRT, 10.0, 0.0, 0x40013C484138704Full },
	{ DET_FN_CBRT, -3.0e-300, 0.0, 0xAB34306EF515DE2Aull }
};

// The table against an evaluation of the functions (bit-exact)
constexpr bool DetMathChecksPass()
{
	for (const detMathCheckF& c : DET_MATH_CHECKS_F)
		if (DetBits(DetMathEval<float>(c.fn, c.a, c.b)) != c.bits)
			return false;
	for (const detMathCheckD& c : DET_MATH_CHECKS_D)
		if (DetBits(DetMathEval<double>(c.fn, c.a, c.b)) != c.bits)
			return false;
	return true;
}

#if !defined(DET_MATH_NO_STATIC_CHECKS)
static_assert(DetMathChecksPass(), "det_math.hpp: compile-time results differ from the expected bits");
#endif

// Run time: the same table through volatile inputs (no constant folding)
inline bool DetMathSelfTest()
{
	volatile float vfa, vfb;
	volatile double vda, vdb;
	bool ok = true;

	for (const detMathCheckF& c : DET_MATH_CHECKS_F)
	{
		vfa = c.a;
		vfb = c.b;
		ok = ok && DetBits(DetMathEval<float>(c.fn, vfa, vfb)) == c.bits;
	}
	for (const detMathCheckD& c : DET_MATH_CHECKS_D)
	{
		vda = c.a;
		vdb = c.b;
		ok = ok && DetBits(DetMathEval<double>(c.fn, vda, vdb)) == c.bits;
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
