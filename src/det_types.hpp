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
//	GCC		every product of a d-type goes through __builtin_assoc_barrier (GCC 12+), which GCC never fuses: d-type
//			arithmetic is exact whatever -ffp-contract says (checked: -O3 -mfma / -march=native with the default
//			-ffp-contract=fast). Cost: GCC will not vectorise a loop over d-type products; build with
//			-ffp-contract=off and define DET_TYPES_NO_BARRIER to get vectorisation back.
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
//	float - convert explicitly at the boundary ((float)x, Vec2f(v)). Cost: none when optimised (the wrapper is
//	inlined; see docs/det_types.txt), the det_math functions themselves ~1-2x the C library's, every operator a call
//	at -O0 (forced inline on GCC / clang keeps it small).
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
// DET_TYPES_PRODUCT(p): every d-type product; on GCC a barrier contraction cannot cross (see BUILD RULES above)
#if defined(__GNUC__) && !defined(__clang__) && !defined(DET_TYPES_NO_BARRIER)
#if __GNUC__ < 12
#error "det_types.hpp: GCC 12 or later (__builtin_assoc_barrier), or -ffp-contract=off and DET_TYPES_NO_BARRIER"
#endif
#define DET_TYPES_PRODUCT(p) __builtin_assoc_barrier(p)
#else
#define DET_TYPES_PRODUCT(p) (p)
#endif
// DET_TYPES_INLINE: the operators are inlined even at -O0 (GCC, clang)
#if defined(__GNUC__) || defined(__clang__)
#define DET_TYPES_INLINE [[gnu::always_inline]]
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
	DET_TYPES_INLINE friend constexpr detReal operator *(detReal a, detReal b) { DET_MATH_STRICT return detReal(DET_TYPES_PRODUCT(a.val * b.val)); }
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

template <typename R>
class std::numeric_limits<detReal<R>> : public std::numeric_limits<R>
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

// -- Self-test -----------------------------------------------------------------------------------------------------------
// Known inputs -> exact bits for the operators, in the patterns a compiler would fuse into a multiply-add (one
// expression, across statements, a cross product, a dot product, +=). The inputs make a fused result differ: with
// a = 1 + 2^-23, b = 1 - 2^-23 (float), a * b rounds to 1 and a * b - 1 is 0; fused it is -2^-46.
// DetTypesSelfTest() runs them through volatile inputs, compiled with the including file's options (it is outside any
// pragma of this header): a FAIL means d-type arithmetic in that build is not deterministic.

// The cases (index i), inputs a, b, c, d; no contraction gives: 0 for 0 .. 4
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
	{ 6, 3.7f, 0.0f, 0.0f, 0.0f, 0x3F340DA8u }
};
inline constexpr detTypesCheck<double> DET_TYPES_CHECKS_D[] =
{
	{ 0, 0x1.0000000000001p0, 0x1.fffffffffffffp-1, 1.0, 1.0, 0x0000000000000000ull },
	{ 1, 0x1.0000000000001p0, 0x1.fffffffffffffp-1, 1.0, 1.0, 0x0000000000000000ull },
	{ 2, 0x1.0000000000001p0, 0x1.fffffffffffffp-1, 1.0, 1.0, 0x0000000000000000ull },
	{ 3, 0x1.0000000000001p0, 0x1.fffffffffffffp-1, 1.0, 1.0, 0x0000000000000000ull },
	{ 4, 0x1.0000000000001p0, 0x1.fffffffffffffp-1, 1.0, 1.0, 0x0000000000000000ull },
	{ 5, 1.25, -3.5, 0.375, 2.0, 0x3FAAF286BCA1AF20ull },
	{ 6, 3.7, 0.0, 0.0, 0.0, 0x3FE681B4E81B4E82ull }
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
