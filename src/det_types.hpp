// *****************************************************************************************************************************
// det_types.hpp
// Deterministic Number Types
// dfloat and ddouble: number types for the existing templates (Vec2<T>, Vec3<T>, Mat3<T>, Quat<T>, a physics engine on
// T ...) that give the SAME bits on every IEEE-754 platform, compiler and optimisation level. Each holds one float /
// double (same size, same alignment, trivially copyable); + - * / are the hardware's, sin / cos / atan2 ... are
// det_math.hpp's (our own, no C library), sqrt / floor / fmod ... are the C library's exactly specified functions.
// Plain float and double are untouched: they keep the platform's functions and full speed.
//
// WHAT THEY PROMISE
//	Identical results on every IEEE-754 platform (x86-64 SSE2, arm64 NEON ...) for + - * / (unary -), comparisons,
//	conversions, and every maths function listed under MATHS FUNCTIONS - under the BUILD RULES below.
//	Code that uses them cannot reach a platform maths function by accident: a d-type converts OUT only explicitly, so
//	std::cos(x), cosf(x), a function taking float or a Vec2f will not take a dfloat; unqualified cos(x) finds ours.
//	The engine can tell: DetNumber<T> is true for dfloat / ddouble and false for float / double (and everything else).
// WHAT THEY DO NOT PROMISE
//	- The order of evaluation of your own code: (a + b) + c and a + (b + c) differ; the compiler keeps the order you
//	  write (no fast-math), so the same source gives the same bits, other source gives other bits.
//	- Values coming IN: conversion into a d-type is implicit, so dfloat x = std::cos(1.0) or x = cos(angle_float)
//	  takes the platform's result. Keep a deterministic simulation's state in d-types from the start.
//	- Library algorithms with unspecified order or ties (std::sort of equal keys, unordered containers), random
//	  number distributions (std::uniform_real_distribution differs between standard libraries), the wall clock.
//	- Builds with x87 arithmetic (32-bit without SSE2) or fast-math: refused at compile time (det_math.hpp #error).
// BUILD RULES - fused multiply-add (contraction): a * b + c rounded once gives other bits than a * b then + c.
//	GCC		contracts across statements by default (-ffp-contract=fast) - after inlining, so a d-type's operators
//			alone cannot prevent it. This header's operators and functions are compiled with fp-contract=off
//			(#pragma GCC optimize); GCC will not inline them into code built with other options, so d-type arithmetic
//			stays exact whatever the command line - but without -ffp-contract=off every operator is a function call
//			(slow). With -ffp-contract=off they are inlined and vectorised as plain float. (Tried and rejected:
//			__builtin_assoc_barrier on each product - GCC's SLP vectoriser still fused d-type products into vector
//			FMAs at -O3 -mfma.)
//	clang	contracts only inside one source expression (-ffp-contract=on, the default; arm64 always has FMA): a d-type
//			product and sum are two functions, so they are never fused (checked on arm64 and x86-64 -mfma; plain
//			float a * b + c IS fused there). Each operator also carries #pragma clang fp contract(off), which covers
//			-ffp-contract=fast-honor-pragmas. NOT covered: -ffp-contract=fast (clang ignores the pragma, fuses after
//			inlining) - do not use it; DetTypesSelfTest() catches it at start-up.
//	MSVC	/fp:precise (the default) does not contract in Visual Studio 2022; det_math.hpp sets #pragma fp_contract(off)
//			for the rest of the translation unit. /fp:fast is refused.
//	The rule for every compiler stays: build with -ffp-contract=off (MSVC /fp:precise) and call DetMathSelfTest() and
//	DetTypesSelfTest() at start-up where determinism matters. Plain float / double code in the same program is not
//	protected by any of this - only the d-types are.
// CONVERSIONS
//	INTO a d-type: implicit from the built-in arithmetic types except long double (its width differs between
//	platforms) and bool: dfloat x = 0; T(0.5); (T)1.0; x * 2; x < 1.0 all compile. A double literal becomes a dfloat
//	first, at compile time: x * 0.1 multiplies by (float)0.1 - the d-type's own precision, no double intermediate
//	(plain float x * 0.1 computes in double and rounds the product: the two can differ in the last bit).
//	OUT of a d-type: explicit only - (float)x, (int)x, static_cast<double>(x), x.raw() (the raw float / double);
//	if (x) / !x test x != 0 (explicit bool).
//	Mixed operations: the built-in operand is converted to the d-type first; the result is the d-type (never a
//	built-in type). dfloat with ddouble: dfloat -> ddouble is implicit (exact), ddouble -> dfloat explicit (it rounds),
//	so dfloat + ddouble is a ddouble and dfloat f = some_ddouble does not compile.
// MATHS FUNCTIONS (found by argument-dependent lookup: unqualified calls in template code resolve to these)
//	ours (det_math.hpp, < 1 ulp):	sin cos tan asin acos atan atan2 exp log pow cbrt, sincos(x, &s, &c)
//	exact (IEEE 754 / C: one correct result for every input; the C library's at run time, our own exact version in
//	constant expressions):			sqrt fabs abs floor ceil trunc round fmod copysign isnan isinf isfinite signbit
//	defined here (exact):			fmin fmax (a NaN argument gives the other one; -0 < +0)
//	defined here (NOT correctly rounded, the same everywhere): hypot (dfloat: in double; ddouble: scaled sqrt(x x + y y))
//	run time only (exact):			ldexp frexp
//	Not provided (use a conversion): lround / lrint / rint / nearbyint (the rounding mode), log2 / log10 / exp2 /
//	sinh ... (no kernels yet), remainder, modf.
//	Two-argument forms take a d-type with another d-type or a built-in number: pow(x, 2), atan2(y, 0), fmod(x, 1.0).
// WHICH TYPE DO I USE
//	Anything that feeds the state of a simulation that must replay or stay in step over a network: dfloat (ddouble
//	where float's precision is not enough). Drawing, camera, interpolation for the screen, effects that push nothing:
//	float - convert explicitly at the boundary ((float)x, Vec2f(v)). Cost (docs/det_types.txt): optimised with
//	-ffp-contract=off, Vec2<dfloat> arithmetic runs at the speed of Vec2<float> (dot products, an integration loop:
//	1.0x; one rotation loop that clang did not vectorise: 3.3x); the det_math functions ~1-2x the C library's. At -O0
//	2.3-6.4x Vec2<float> (each operator a call on GCC; forced inline on clang). GCC without -ffp-contract=off: exact
//	but 3-10x (no inlining, see BUILD RULES).
// A new deterministic type costs a detNumberTraits specialisation (DetNumber, raw value, from raw): the maths functions
// below are written once for every type with that trait.
// Requires C++20.
// Author(s): Cory Douthat (prototype drafted with Claude)
// Copyright (c) 2026 Cory Douthat, All Rights Reserved.
// *****************************************************************************************************************************

#ifndef DET_TYPES_HPP_
#define DET_TYPES_HPP_

#include <cstdint>
#include <cmath>
#include <limits>
#include <type_traits>
#include <concepts>

#include "det_math.hpp"

// -- Contraction guard and inlining --------------------------------------------------------------------------------------
// GCC: the operators and functions of this header are compiled with fp-contract=off (pragma below, popped before the
// self-test); GCC does not inline them into code built with other fp-contract options, so they stay exact (calls).
// clang: #pragma clang fp contract(off) in each operator (DET_MATH_STRICT); DET_TYPES_INLINE inlines them even at -O0.
// (GCC's always_inline would override the option check and let the caller fuse: not used there.)
#if defined(__clang__)
#define DET_TYPES_INLINE [[gnu::always_inline]]
#elif defined(__GNUC__)
#pragma GCC push_options
#pragma GCC optimize("fp-contract=off")
#define DET_TYPES_INLINE
#else
#define DET_TYPES_INLINE
#endif

// -- Number type traits --------------------------------------------------------------------------------------------------

// The built-in types that convert into a d-type implicitly (all arithmetic types but bool and long double)
template <typename U>
concept DetBuiltIn = std::is_arithmetic_v<U> && !std::is_same_v<std::remove_cv_t<U>, bool> &&
	!std::is_same_v<std::remove_cv_t<U>, long double>;

// Deterministic number type traits - specialise for a new type:
//	is_det = true, raw_type (the built-in type it holds), raw(x) and fromRaw(r)
template <typename T>
struct detNumberTraits
{
	static constexpr bool is_det = false;
};

// DetNumber<T>: T is a deterministic number type (dfloat, ddouble); false for float, double and everything else
template <typename T>
concept DetNumber = detNumberTraits<std::remove_cv_t<T>>::is_det;

// NumberType<T>: a built-in arithmetic type or a deterministic one (use in place of std::is_arithmetic)
template <typename T>
concept NumberType = std::is_arithmetic_v<T> || DetNumber<T>;

// DetRaw<T>: the built-in type a d-type holds (float for dfloat); any other T: T itself
template <typename T>
struct detRawType
{
	typedef T type;
};
template <DetNumber T>
struct detRawType<T>
{
	typedef typename detNumberTraits<std::remove_cv_t<T>>::raw_type type;
};
template <typename T>
using DetRaw = typename detRawType<T>::type;

// -- dfloat, ddouble -----------------------------------------------------------------------------------------------------

template <typename R>
class detReal
{
	static_assert(std::is_same_v<R, float> || std::is_same_v<R, double>, "detReal: R must be float or double");

	// DATA
	R val;

public:
	// FUNCTIONS
	// Constructors
	detReal() = default;																// Constructor: uninitialised, as float (keeps it trivial)
	template <DetBuiltIn U>
	constexpr detReal(U x) : val((R)x) {}												// Constructor: from a built-in number (implicit)
	template <typename R2>
	constexpr explicit(sizeof(R2) > sizeof(R)) detReal(detReal<R2> x) : val((R)x.raw()) {}	// Constructor: widening implicit, narrowing explicit
	// Conversions
	template <typename U>
		requires DetBuiltIn<U> || std::is_same_v<U, bool>
	constexpr explicit operator U()const { return (U)val; }						// Conversion to a built-in type (explicit only)
	constexpr R raw()const { return val; }										// Raw value
	// Arithmetic Operators
	DET_TYPES_INLINE friend constexpr detReal operator +(detReal a, detReal b) { DET_MATH_STRICT return detReal(a.val + b.val); }
	DET_TYPES_INLINE friend constexpr detReal operator -(detReal a, detReal b) { DET_MATH_STRICT return detReal(a.val - b.val); }
	DET_TYPES_INLINE friend constexpr detReal operator *(detReal a, detReal b) { DET_MATH_STRICT return detReal(a.val * b.val); }
	DET_TYPES_INLINE friend constexpr detReal operator /(detReal a, detReal b) { DET_MATH_STRICT return detReal(a.val / b.val); }
	DET_TYPES_INLINE friend constexpr detReal operator -(detReal a) { return detReal(-a.val); }
	DET_TYPES_INLINE friend constexpr detReal operator +(detReal a) { return a; }
	DET_TYPES_INLINE constexpr detReal& operator +=(detReal b) { return *this = *this + b; }
	DET_TYPES_INLINE constexpr detReal& operator -=(detReal b) { return *this = *this - b; }
	DET_TYPES_INLINE constexpr detReal& operator *=(detReal b) { return *this = *this * b; }
	DET_TYPES_INLINE constexpr detReal& operator /=(detReal b) { return *this = *this / b; }
	// Comparison Operators
	DET_TYPES_INLINE friend constexpr bool operator ==(detReal a, detReal b) { return a.val == b.val; }
	DET_TYPES_INLINE friend constexpr bool operator !=(detReal a, detReal b) { return a.val != b.val; }
	DET_TYPES_INLINE friend constexpr bool operator <(detReal a, detReal b) { return a.val < b.val; }
	DET_TYPES_INLINE friend constexpr bool operator <=(detReal a, detReal b) { return a.val <= b.val; }
	DET_TYPES_INLINE friend constexpr bool operator >(detReal a, detReal b) { return a.val > b.val; }
	DET_TYPES_INLINE friend constexpr bool operator >=(detReal a, detReal b) { return a.val >= b.val; }
};

typedef detReal<float> dfloat;
typedef detReal<double> ddouble;

static_assert(sizeof(dfloat) == sizeof(float) && alignof(dfloat) == alignof(float), "dfloat: not the layout of float");
static_assert(sizeof(ddouble) == sizeof(double) && alignof(ddouble) == alignof(double), "ddouble: not the layout of double");
static_assert(std::is_trivially_copyable_v<dfloat> && std::is_standard_layout_v<dfloat> && std::is_trivial_v<dfloat>);
static_assert(std::is_trivially_copyable_v<ddouble> && std::is_standard_layout_v<ddouble> && std::is_trivial_v<ddouble>);

template <typename R>
struct detNumberTraits<detReal<R>>
{
	static constexpr bool is_det = true;
	typedef R raw_type;
	static constexpr R raw(detReal<R> x) { return x.raw(); }
	static constexpr detReal<R> fromRaw(R r) { return detReal<R>(r); }
};

// -- Raw values and bits (hashing, saving, sending) ----------------------------------------------------------------------

// DetRawValue(x): the raw built-in value of a d-type (a built-in x: x itself)
template <typename T>
constexpr DetRaw<T> DetRawValue(T x)
{
	if constexpr (DetNumber<T>)
		return detNumberTraits<std::remove_cv_t<T>>::raw(x);
	else
		return x;
}

// DetFromRaw<T>(r): the d-type holding raw value r
template <DetNumber T>
constexpr T DetFromRaw(DetRaw<T> r)
{
	return detNumberTraits<std::remove_cv_t<T>>::fromRaw(r);
}

// DetBits(x): the bits of a d-type's raw value (uint32_t for dfloat, uint64_t for ddouble), as DetBits(float / double)
template <DetNumber T>
constexpr auto DetBits(T x)
{
	return DetBits(DetRawValue(x));
}

// DetFromBits<T>(b): the d-type with these bits
template <DetNumber T>
constexpr T DetFromBits(decltype(DetBits(DetRaw<T>())) b)
{
	return DetFromRaw<T>(std::bit_cast<DetRaw<T>>(b));
}

// -- Common type of a two-argument function ------------------------------------------------------------------------------
// Two d-types: the wider; a d-type and a built-in number: the d-type (as the operators)

template <typename A, typename B>
struct detCommonType
{
};
template <DetNumber A, DetBuiltIn B>
struct detCommonType<A, B>
{
	typedef std::remove_cv_t<A> type;
};
template <DetBuiltIn A, DetNumber B>
struct detCommonType<A, B>
{
	typedef std::remove_cv_t<B> type;
};
template <DetNumber A, DetNumber B>
struct detCommonType<A, B>
{
	typedef std::conditional_t<(sizeof(DetRaw<A>) >= sizeof(DetRaw<B>)), std::remove_cv_t<A>, std::remove_cv_t<B>> type;
};
template <typename A, typename B>
using DetCommon = typename detCommonType<A, B>::type;

// -- numeric_limits ------------------------------------------------------------------------------------------------------

namespace std
{
template <typename R>
class numeric_limits<detReal<R>> : public numeric_limits<R>
{
public:
	static constexpr detReal<R> min() noexcept { return std::numeric_limits<R>::min(); }
	static constexpr detReal<R> max() noexcept { return std::numeric_limits<R>::max(); }
	static constexpr detReal<R> lowest() noexcept { return std::numeric_limits<R>::lowest(); }
	static constexpr detReal<R> epsilon() noexcept { return std::numeric_limits<R>::epsilon(); }
	static constexpr detReal<R> round_error() noexcept { return std::numeric_limits<R>::round_error(); }
	static constexpr detReal<R> infinity() noexcept { return std::numeric_limits<R>::infinity(); }
	static constexpr detReal<R> quiet_NaN() noexcept { return std::numeric_limits<R>::quiet_NaN(); }
	static constexpr detReal<R> signaling_NaN() noexcept { return std::numeric_limits<R>::signaling_NaN(); }
	static constexpr detReal<R> denorm_min() noexcept { return std::numeric_limits<R>::denorm_min(); }
};
}

// -- Exact functions of the raw types, as constant expressions -----------------------------------------------------------
// The C library's floor / ceil / trunc / round / fmod / sqrt are exactly specified (one correct result for every
// input) but not constexpr before C++23; these give the same results by integer operations on the bits, for constant
// evaluation (the test checks them against the C library's on many inputs, specials included).

template <typename R>
struct detRawInfo;
template <>
struct detRawInfo<float>
{
	typedef uint32_t bits_type;
	static constexpr int MANT = 23, BIAS = 127, EXP_MAX = 255;
};
template <>
struct detRawInfo<double>
{
	typedef uint64_t bits_type;
	static constexpr int MANT = 52, BIAS = 1023, EXP_MAX = 2047;
};

// Raw value from bits (float or double)
template <typename R>
constexpr R DetRawFromBits(typename detRawInfo<R>::bits_type b)
{
	return std::bit_cast<R>(b);
}

// copysign: magnitude of x, sign of y
template <typename R>
constexpr R DetCopySign(R x, R y)
{
	typedef detRawInfo<R> I;
	typedef typename I::bits_type B;
	constexpr B SIGN = (B)1 << (I::MANT + (sizeof(R) == 4 ? 8 : 11));

	return DetRawFromBits<R>((DetBits(x) & ~SIGN) | (DetBits(y) & SIGN));
}

// trunc: clear the fraction bits
template <typename R>
constexpr R DetTruncExact(R x)
{
	typedef detRawInfo<R> I;
	typedef typename I::bits_type B;
	B b = DetBits(x);
	int e = (int)((b >> I::MANT) & (B)I::EXP_MAX) - I::BIAS;

	if (e >= I::MANT)
		return x;			// integral already (or inf, NaN)
	if (e < 0)
		return DetCopySign((R)0, x);
	return DetRawFromBits<R>(b & ~((((B)1) << (I::MANT - e)) - 1));
}

template <typename R>
constexpr R DetFloorExact(R x)
{
	R t = DetTruncExact(x);

	return t > x ? t - (R)1 : t;
}

template <typename R>
constexpr R DetCeilExact(R x)
{
	R t = DetTruncExact(x);

	return t < x ? t + (R)1 : t;
}

// round: half away from zero (C round()); x - t is exact
template <typename R>
constexpr R DetRoundExact(R x)
{
	DET_MATH_STRICT
	R t = DetTruncExact(x);

	return DetAbs(x - t) >= (R)0.5 ? t + DetCopySign((R)1, x) : t;
}

// |x| = m 2^e, m an integer (finite x != 0)
template <typename R>
constexpr void DetDecompose(R x, uint64_t* m, int* e)
{
	typedef detRawInfo<R> I;
	uint64_t b = (uint64_t)DetBits(DetAbs(x));
	int ex = (int)(b >> I::MANT);

	*m = b & ((1ull << I::MANT) - 1);
	if (ex == 0)
		*e = 1 - I::BIAS - I::MANT;
	else
	{
		*m |= 1ull << I::MANT;
		*e = ex - I::BIAS - I::MANT;
	}
}

// m 2^e (exact: m < 2^(MANT + 1), the value representable), sign of s
template <typename R>
constexpr R DetCompose(uint64_t m, int e, R s)
{
	typedef detRawInfo<R> I;
	typedef typename I::bits_type B;
	constexpr int E_MIN = 1 - I::BIAS - I::MANT;

	if (m == 0)
		return DetCopySign((R)0, s);
	while (m < (1ull << I::MANT) && e > E_MIN)
	{
		m <<= 1;
		e--;
	}
	if (m < (1ull << I::MANT))
		return DetCopySign(DetRawFromBits<R>((B)m), s);		// subnormal
	return DetCopySign(DetRawFromBits<R>((B)(((uint64_t)(e + I::BIAS + I::MANT) << I::MANT) | (m & ((1ull << I::MANT) - 1)))), s);
}

// fmod: x - n y, n = trunc(x / y), exact (long division on the significands)
template <typename R>
constexpr R DetFmodExact(R x, R y)
{
	uint64_t mx, my, r;
	int ex, ey;

	if (DetIsNan(x) || DetIsNan(y) || DetIsInf(x) || y == (R)0)
		return std::numeric_limits<R>::quiet_NaN();
	if (DetIsInf(y) || DetAbs(x) < DetAbs(y))
		return x;
	DetDecompose(x, &mx, &ex);
	DetDecompose(y, &my, &ey);
	r = mx % my;
	for (int i = ex; i > ey; i--)
		r = (r << 1) % my;

	return DetCompose(r, ey, x);
}

// sqrt, correctly rounded (float: through double, which rounds correctly as 53 >= 2 * 24 + 2)
template <typename R>
constexpr R DetSqrtExactR(R x)
{
	if (DetIsNan(x) || x < (R)0)
		return std::numeric_limits<R>::quiet_NaN();
	if (DetIsInf(x) || x == (R)0)
		return x;
	return (R)DetSqrtExact((double)x);
}

// -- Maths functions -----------------------------------------------------------------------------------------------------
// Written once for every deterministic number type (DetNumber): the function of its raw type. Found by argument-
// dependent lookup, so unqualified calls (in templates too) resolve here; the C library's overloads do not take a
// d-type (no implicit conversion out), and std::cos(x) on a d-type does not compile.

// DetPair<A, B>: a two-argument function's arguments - two d-types, or a d-type and a built-in number
template <typename A, typename B>
concept DetPair = requires { typename DetCommon<A, B>; };

// Ours (det_math.hpp): the same bits everywhere, < 1 ulp
template <DetNumber T>
constexpr T sin(T x) { return DetFromRaw<T>(DetSin(DetRawValue(x))); }
template <DetNumber T>
constexpr T cos(T x) { return DetFromRaw<T>(DetCos(DetRawValue(x))); }
template <DetNumber T>
constexpr T tan(T x) { return DetFromRaw<T>(DetTan(DetRawValue(x))); }
template <DetNumber T>
constexpr T asin(T x) { return DetFromRaw<T>(DetAsin(DetRawValue(x))); }
template <DetNumber T>
constexpr T acos(T x) { return DetFromRaw<T>(DetAcos(DetRawValue(x))); }
template <DetNumber T>
constexpr T atan(T x) { return DetFromRaw<T>(DetAtan(DetRawValue(x))); }
template <DetNumber T>
constexpr T exp(T x) { return DetFromRaw<T>(DetExp(DetRawValue(x))); }
template <DetNumber T>
constexpr T log(T x) { return DetFromRaw<T>(DetLog(DetRawValue(x))); }
template <DetNumber T>
constexpr T cbrt(T x) { return DetFromRaw<T>(DetCbrt(DetRawValue(x))); }

// sincos: sin and cos in one call (DetSinCos: one argument reduction)
template <DetNumber T>
constexpr void sincos(T x, T* s, T* c)
{
	DetRaw<T> rs, rc;

	DetSinCos(DetRawValue(x), &rs, &rc);
	*s = DetFromRaw<T>(rs);
	*c = DetFromRaw<T>(rc);
}

template <typename A, typename B>
	requires DetPair<A, B>
constexpr DetCommon<A, B> atan2(A y, B x)
{
	typedef DetCommon<A, B> T;
	return DetFromRaw<T>(DetAtan2(DetRawValue(T(y)), DetRawValue(T(x))));
}

template <typename A, typename B>
	requires DetPair<A, B>
constexpr DetCommon<A, B> pow(A x, B y)
{
	typedef DetCommon<A, B> T;
	return DetFromRaw<T>(DetPow(DetRawValue(T(x)), DetRawValue(T(y))));
}

// Exact (IEEE 754 / C: one correct result for every input) - the C library's at run time, the same result from the
// functions above in a constant expression
template <DetNumber T>
constexpr T sqrt(T x)
{
	if (std::is_constant_evaluated())
		return DetFromRaw<T>(DetSqrtExactR(DetRawValue(x)));
	return DetFromRaw<T>(std::sqrt(DetRawValue(x)));
}
template <DetNumber T>
constexpr T floor(T x)
{
	if (std::is_constant_evaluated())
		return DetFromRaw<T>(DetFloorExact(DetRawValue(x)));
	return DetFromRaw<T>(std::floor(DetRawValue(x)));
}
template <DetNumber T>
constexpr T ceil(T x)
{
	if (std::is_constant_evaluated())
		return DetFromRaw<T>(DetCeilExact(DetRawValue(x)));
	return DetFromRaw<T>(std::ceil(DetRawValue(x)));
}
template <DetNumber T>
constexpr T trunc(T x)
{
	if (std::is_constant_evaluated())
		return DetFromRaw<T>(DetTruncExact(DetRawValue(x)));
	return DetFromRaw<T>(std::trunc(DetRawValue(x)));
}
template <DetNumber T>
constexpr T round(T x)
{
	if (std::is_constant_evaluated())
		return DetFromRaw<T>(DetRoundExact(DetRawValue(x)));
	return DetFromRaw<T>(std::round(DetRawValue(x)));
}
template <typename A, typename B>
	requires DetPair<A, B>
constexpr DetCommon<A, B> fmod(A x, B y)
{
	typedef DetCommon<A, B> T;
	if (std::is_constant_evaluated())
		return DetFromRaw<T>(DetFmodExact(DetRawValue(T(x)), DetRawValue(T(y))));
	return DetFromRaw<T>(std::fmod(DetRawValue(T(x)), DetRawValue(T(y))));
}
// Sign and classification (bit operations: exact by construction)
template <DetNumber T>
constexpr T fabs(T x) { return DetFromRaw<T>(DetAbs(DetRawValue(x))); }
template <DetNumber T>
constexpr T abs(T x) { return DetFromRaw<T>(DetAbs(DetRawValue(x))); }
template <typename A, typename B>
	requires DetPair<A, B>
constexpr DetCommon<A, B> copysign(A x, B y)
{
	typedef DetCommon<A, B> T;
	return DetFromRaw<T>(DetCopySign(DetRawValue(T(x)), DetRawValue(T(y))));
}
template <DetNumber T>
constexpr bool isnan(T x) { return DetIsNan(DetRawValue(x)); }
template <DetNumber T>
constexpr bool isinf(T x) { return DetIsInf(DetRawValue(x)); }
template <DetNumber T>
constexpr bool isfinite(T x) { return !DetIsNanOrInf(DetRawValue(x)); }
template <DetNumber T>
constexpr bool signbit(T x) { return DetSignBit(DetRawValue(x)); }
// Run time only (exact: a power-of-two scaling, rounded once if the result is subnormal; the exponent split)
template <DetNumber T>
inline T ldexp(T x, int e) { return DetFromRaw<T>(std::ldexp(DetRawValue(x), e)); }
template <DetNumber T>
inline T frexp(T x, int* e) { return DetFromRaw<T>(std::frexp(DetRawValue(x), e)); }

// fmin / fmax, defined here (C leaves the sign of a zero result open): a NaN argument gives the other argument (both
// NaN: NaN), and -0 < +0
template <typename A, typename B>
	requires DetPair<A, B>
constexpr DetCommon<A, B> fmin(A a, B b)
{
	typedef DetCommon<A, B> T;
	T x = a, y = b;

	if (isnan(x))
		return y;
	if (isnan(y))
		return x;
	if (x == y)
		return signbit(x) ? x : y;
	return x < y ? x : y;
}
template <typename A, typename B>
	requires DetPair<A, B>
constexpr DetCommon<A, B> fmax(A a, B b)
{
	typedef DetCommon<A, B> T;
	T x = a, y = b;

	if (isnan(x))
		return y;
	if (isnan(y))
		return x;
	if (x == y)
		return signbit(x) ? y : x;
	return x > y ? x : y;
}

// hypot, defined here: NOT correctly rounded (the C library's hypot is not exactly specified - it differs between
// libraries), but the same everywhere. dfloat: sqrt(x^2 + y^2) in double (the squares exact, one rounding in the sum,
// one in sqrt, one to float). ddouble: the same in double, scaled by a power of two when large or small (no overflow).
// hypot(+-inf, anything) = +inf, else a NaN argument gives NaN.
template <typename A, typename B>
	requires DetPair<A, B>
constexpr DetCommon<A, B> hypot(A a, B b)
{
	DET_MATH_STRICT
	typedef DetCommon<A, B> T;
	typedef DetRaw<T> R;
	R x = DetAbs(DetRawValue(T(a))), y = DetAbs(DetRawValue(T(b)));
	double m, s = 1.0, dx, dy;

	if (DetIsInf(x) || DetIsInf(y))
		return std::numeric_limits<T>::infinity();
	if (DetIsNan(x) || DetIsNan(y))
		return std::numeric_limits<T>::quiet_NaN();
	dx = (double)x;
	dy = (double)y;
	if constexpr (sizeof(R) < sizeof(double))
		return DetFromRaw<T>((R)DetSqrt(dx * dx + dy * dy));
	m = dx > dy ? dx : dy;
	if (m > 0x1p500)
	{
		s = 0x1p600;
		dx *= 0x1p-600;
		dy *= 0x1p-600;
	}
	else if (m < 0x1p-500)
	{
		s = 0x1p-600;
		dx *= 0x1p600;
		dy *= 0x1p600;
	}

	return DetFromRaw<T>((R)(DetSqrt(dx * dx + dy * dy) * s));
}

#if defined(__GNUC__) && !defined(__clang__)
#pragma GCC pop_options
#endif

// -- Self-test -----------------------------------------------------------------------------------------------------------
// Known inputs -> exact bits for the operators and the maths functions; the operators in the patterns a compiler would fuse into a multiply-add (one
// expression, across statements, a cross product, a dot product, +=). The inputs make a fused result differ: with
// a = 1 + 2^-23, b = 1 - 2^-23 (float), a * b rounds to 1 and a * b - 1 is 0; fused it is -2^-46.
// DetTypesSelfTest() runs them through volatile inputs, compiled with the including file's options (it is outside any
// pragma of this header): a FAIL means d-type arithmetic in that build is not deterministic.

// The cases (index i), inputs a, b, c, d; no contraction gives: 0 for 0 .. 4; 7 .. 9 every maths function
template <typename T>
constexpr T DetTypesCase(int i, T a, T b, T c, T d)
{
	T t;

	switch (i)
	{
	case 0: return a * b - c;
	case 1: t = a * b; return t - c;
	case 2: return a * b - c * d;
	case 3: t = c; t -= a * b; return t;
	case 4: return a * b + (-c) * d;
	case 5: return (a + c) / (b - d * 3) * 7 + a;
	case 6: return T(0.1) * a + T(1) / T(3);
	case 7: return sqrt(a) * b + floor(c) - fmod(d, 0.75) + round(-b) * ceil(c) + trunc(-d) * fabs(c);
	case 8: sincos(c, &t, &d); return sin(a) * cos(b) + atan2(c, d) - pow(a, 2.5) + t * d;
	case 9: return exp(b) * log(a) + cbrt(d) - asin(b) * acos(-b) + tan(c) + atan(d) + hypot(a, b);
	}
	return a;
}

template <typename R>
struct detTypesCheck
{
	int i;
	R a, b, c, d;
	decltype(DetBits(R())) bits;
};

inline constexpr detTypesCheck<float> DET_TYPES_CHECKS_F[] =
{
	{ 0, 0x1.000002p0f, 0x1.fffffcp-1f, 1.0f, 1.0f, 0x00000000u },
	{ 1, 0x1.000002p0f, 0x1.fffffcp-1f, 1.0f, 1.0f, 0x00000000u },
	{ 2, 0x1.000002p0f, 0x1.fffffcp-1f, 1.0f, 1.0f, 0x00000000u },
	{ 3, 0x1.000002p0f, 0x1.fffffcp-1f, 1.0f, 1.0f, 0x00000000u },
	{ 4, 0x1.000002p0f, 0x1.fffffcp-1f, 1.0f, 1.0f, 0x00000000u },
	{ 5, 1.25f, -3.5f, 0.375f, 2.0f, 0x3D579440u },
	{ 6, 3.7f, 0.0f, 0.0f, 0.0f, 0x3F340DA8u },
	{ 7, 2.0f, 0.7f, -1.3f, 5.1f, 0xC0E38588u },
	{ 8, 2.0f, 0.7f, -1.3f, 5.1f, 0xC0D2C8ACu },
	{ 9, 2.0f, 0.7f, -1.3f, 5.1f, 0x3F989126u }
};
inline constexpr detTypesCheck<double> DET_TYPES_CHECKS_D[] =
{
	{ 0, 0x1.0000000000001p0, 0x1.fffffffffffffp-1, 1.0, 1.0, 0x0000000000000000ull },
	{ 1, 0x1.0000000000001p0, 0x1.fffffffffffffp-1, 1.0, 1.0, 0x0000000000000000ull },
	{ 2, 0x1.0000000000001p0, 0x1.fffffffffffffp-1, 1.0, 1.0, 0x0000000000000000ull },
	{ 3, 0x1.0000000000001p0, 0x1.fffffffffffffp-1, 1.0, 1.0, 0x0000000000000000ull },
	{ 4, 0x1.0000000000001p0, 0x1.fffffffffffffp-1, 1.0, 1.0, 0x0000000000000000ull },
	{ 5, 1.25, -3.5, 0.375, 2.0, 0x3FAAF286BCA1AF20ull },
	{ 6, 3.7, 0.0, 0.0, 0.0, 0x3FE681B4E81B4E82ull },
	{ 7, 2.0, 0.7, -1.3, 5.1, 0xC01C70B1147688BCull },
	{ 8, 2.0, 0.7, -1.3, 5.1, 0xC01A591595A7CCAAull },
	{ 9, 2.0, 0.7, -1.3, 5.1, 0x3FF31223D710EC82ull }
};

// The table against a constant evaluation (the platform-independent truth: constant evaluation never contracts)
constexpr bool DetTypesChecksPass()
{
	for (const detTypesCheck<float>& c : DET_TYPES_CHECKS_F)
		if (DetBits(DetTypesCase<dfloat>(c.i, c.a, c.b, c.c, c.d)) != c.bits)
			return false;
	for (const detTypesCheck<double>& c : DET_TYPES_CHECKS_D)
		if (DetBits(DetTypesCase<ddouble>(c.i, c.a, c.b, c.c, c.d)) != c.bits)
			return false;
	return true;
}

#if !defined(DET_MATH_NO_STATIC_CHECKS)
static_assert(DetTypesChecksPass(), "det_types.hpp: compile-time results differ from the expected bits");
#endif

// Run time: the same table through volatile inputs (no constant folding)
inline bool DetTypesSelfTest()
{
	volatile float vf[4];
	volatile double vd[4];
	bool ok = true;

	for (const detTypesCheck<float>& c : DET_TYPES_CHECKS_F)
	{
		vf[0] = c.a;	vf[1] = c.b;	vf[2] = c.c;	vf[3] = c.d;
		ok = ok && DetBits(DetTypesCase<dfloat>(c.i, vf[0], vf[1], vf[2], vf[3])) == c.bits;
	}
	for (const detTypesCheck<double>& c : DET_TYPES_CHECKS_D)
	{
		vd[0] = c.a;	vd[1] = c.b;	vd[2] = c.c;	vd[3] = c.d;
		ok = ok && DetBits(DetTypesCase<ddouble>(c.i, vd[0], vd[1], vd[2], vd[3])) == c.bits;
	}

	return ok;
}

#endif
