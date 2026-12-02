// det_math_shim.cpp - the C library's maths symbols the game calls, forwarded to det_math.hpp's functions
// (link into test_netgame with build.sh's LDEXTRA, like tools/xbuild/mathshim.cpp -DPT_SHIM_REPLACE).
//	-DDET_SHIM_COUNT	also count calls per function (atomic, relaxed) and print them at exit (stderr)
//	-DDET_SHIM_PLATFORM	(with DET_SHIM_COUNT) count only, forwarding to the C library through __real_ (link with
//						-Wl,--wrap=sinf,...): the platform's match, counted
#include "det_math.hpp"
#include <cstdio>
#include <atomic>

#if defined(DET_SHIM_COUNT)
static const char* const NAMES[] = { "sinf", "cosf", "tanf", "sincosf", "asinf", "acosf", "atanf", "atan2f", "expf",
	"logf", "powf", "cbrtf", "sin", "cos", "tan", "sincos", "asin", "acos", "atan", "atan2", "exp", "log", "pow", "cbrt" };
static std::atomic<unsigned long long> counts[24];
struct detShimReport
{
	~detShimReport()
	{
		for (int i = 0; i < 24; i++)
			if (counts[i].load())
				fprintf(stderr, "MATHCOUNT %s %llu\n", NAMES[i], counts[i].load());
	}
} report;
#define CNT(i) counts[i].fetch_add(1, std::memory_order_relaxed)
#else
#define CNT(i)
#endif

#if defined(DET_SHIM_BOTH)
// The platform's result is returned (the same match as the plain build), ours computed too and folded into a sink:
// time(both) - time(plain) = the cost of our functions on exactly the plain build's calls
static thread_local uint64_t det_acc;
struct detShimSink { ~detShimSink() { fprintf(stderr, "SINK %llx\n", (unsigned long long)det_acc); } } sink_report;
#define FWD1(T, name, i, det) T __real_##name(T); T __wrap_##name(T x) { det_acc ^= DetBits(det(x)); return __real_##name(x); }
#define FWD2(T, name, i, det) T __real_##name(T, T); T __wrap_##name(T a, T b) { det_acc ^= DetBits(det(a, b)); return __real_##name(a, b); }
#define FWDSC(T, name, i) void __real_##name(T, T*, T*); void __wrap_##name(T x, T* s, T* c) { T ds, dc; DetSinCos(x, &ds, &dc); det_acc ^= DetBits(ds) ^ DetBits(dc); __real_##name(x, s, c); }
#elif defined(DET_SHIM_PLATFORM)
#define FWD1(T, name, i, det) T __real_##name(T); T __wrap_##name(T x) { CNT(i); return __real_##name(x); }
#define FWD2(T, name, i, det) T __real_##name(T, T); T __wrap_##name(T a, T b) { CNT(i); return __real_##name(a, b); }
#define FWDSC(T, name, i) void __real_##name(T, T*, T*); void __wrap_##name(T x, T* s, T* c) { CNT(i); __real_##name(x, s, c); }
#else
#define FWD1(T, name, i, det) T name(T x) { CNT(i); return det(x); }
#define FWD2(T, name, i, det) T name(T a, T b) { CNT(i); return det(a, b); }
#define FWDSC(T, name, i) void name(T x, T* s, T* c) { CNT(i); DetSinCos(x, s, c); }
#endif

extern "C"
{
FWD1(float, sinf, 0, DetSin)
FWD1(float, cosf, 1, DetCos)
FWD1(float, tanf, 2, DetTan)
FWDSC(float, sincosf, 3)
FWD1(float, asinf, 4, DetAsin)
FWD1(float, acosf, 5, DetAcos)
FWD1(float, atanf, 6, DetAtan)
FWD2(float, atan2f, 7, DetAtan2)
FWD1(float, expf, 8, DetExp)
FWD1(float, logf, 9, DetLog)
FWD2(float, powf, 10, DetPow)
FWD1(float, cbrtf, 11, DetCbrt)
FWD1(double, sin, 12, DetSin)
FWD1(double, cos, 13, DetCos)
FWD1(double, tan, 14, DetTan)
FWDSC(double, sincos, 15)
FWD1(double, asin, 16, DetAsin)
FWD1(double, acos, 17, DetAcos)
FWD1(double, atan, 18, DetAtan)
FWD2(double, atan2, 19, DetAtan2)
FWD1(double, exp, 20, DetExp)
FWD1(double, log, 21, DetLog)
FWD2(double, pow, 22, DetPow)
FWD1(double, cbrt, 23, DetCbrt)
}
