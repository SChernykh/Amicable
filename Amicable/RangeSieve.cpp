#include "stdafx.h"
#include "PrimeTables.h"
#include "Engine.h"
#include "RangeGen.h"
#include "RangeSieve.h"
#include "sprp64.h"
#include <atomic>
#include <fstream>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <mutex>

// (x86-64: SSE2, and AVX2 / AVX-512 chosen at runtime; ARM64: NEON; RISC-V: the vector extension chosen at runtime; the portable
// code elsewhere)
#if AMICABLE_X64
#include <emmintrin.h>
#include <immintrin.h>
#define RANGE_SIEVE_SSE2 1
#else
#define RANGE_SIEVE_SSE2 0
#endif
#if AMICABLE_NEON
#include <arm_neon.h>
#endif
#if AMICABLE_RVV
// (the program is built for the base instruction set: only the functions with this attribute use the vector extension)
#include <riscv_vector.h>
#include <sys/prctl.h>
#define RANGE_SIEVE_TARGET_RVV __attribute__((target("arch=+v")))
#endif

// (MSVC compiles AVX intrinsics in any function; GCC needs the target attribute)
#if defined(_MSC_VER)
#define RANGE_SIEVE_TARGET_AVX2
#define RANGE_SIEVE_TARGET_AVX512
#else
#define RANGE_SIEVE_TARGET_AVX2 __attribute__((target("avx2")))
#define RANGE_SIEVE_TARGET_AVX512 __attribute__((target("avx512f")))
#endif

// See RangeSieve.h for the idea. Implementation notes:
//
// Layout: only p coprime to 30 are sieved, one row per residue class mod 30 (8 rows of SEG entries, 32-bit fixed-point sums of
// natural logarithms scaled by 2^26). Position j of class c is p = segStart + 30 * j + W30[c].
//
// Exactness: every increment is a difference of one rounded table entry T(q, e) = round(log(sigma(q^e) / q^e) * 2^26), so the sum
// over all powers of q telescopes to exactly T(q, v_q(N)). The total error is therefore at most 0.5 per distinct prime factor,
// far below MARGIN. If a prime power is longer than the whole range it can divide N(p) for at most one p of the range; that
// position gets the exact exponent of q, computed directly ("sparse" hits), so no power of q is ever missed.
//
// Prime powers are handled by size:
//  - 2^k: stride 2^(k-1) in every row; strides <= PRE2_PERIOD are summed into a periodic pattern used to initialize the rows
//  - 3^k, 5^k (k >= 2) and odd moduli <= M_SMALL: per-row strides, processed row by row while the row is in L1 cache
//  - other moduli coprime to 30, up to the range length: stepping through their hits that are coprime to 30 (wheel pattern)
//  - moduli longer than the range: at most one hit, exact exponent computed directly

bool g_UseRangeSieve = true;
num64 g_RangeSieveMinPrimes = 512; // measured crossover point for the 10^22 search limit (Zen 5)
int g_RangeSieveTierOverride = -1;
int g_RangeSieveScanLevel = -1;
int g_RangeSieveLayout = -1;
int g_RangeSieveRow = -1;
// (measured on Zen 5 with 32 threads: k9, t3, k11, k1)
int g_RangeSieveMaxTierByW[8] = { 5, 5, 5, 4, 3, 2, 2, 2 };
std::atomic<num64> g_RangeSieveStats[12];
int g_RangeSieveBand = 1;
int g_RangeSieveBandMinSpanLog2 = 14;
double g_RangeSieveTestBandL0 = 0.0;
double g_RangeSieveTestBandHi = 0.0;
std::atomic<num64> g_RangeSieveNumbersByW[8];
std::atomic<num64> g_RangeSieveTimeByW[8];

// time of the calls of SearchRangeSieve (all threads), and the slowest ranges
namespace
{
	std::atomic<num64> g_RangeSieveTimeNs(0);
	struct SlowRange
	{
		num64 ns;
		num128 M0;
		num64 p_lo, p_hi, survivors;
	};
	enum { NUM_SLOW_RANGES = 8 };
	SlowRange g_slowRanges[NUM_SLOW_RANGES] = {};
	std::atomic<num64> g_slowRangeMin(0);
	std::mutex g_slowRangeLock;
}
std::atomic<num64> g_RangeSieveVerifyCount(0);
std::atomic<num64> g_RangeSieveVerifyErrors(0);

namespace
{
	enum : unsigned
	{
		// Entries per row and segment: 8 rows * 8192 * 4 bytes = 256 KB. SieveLayout is compiled for two row sizes, and
		// RangeSieveInit takes the one that suits the L1 data cache (g_RangeSieveRow)
		SEG_LARGE = 8192,
		SEG_SMALL = 6144,
		SEG_PAD = 32,           // extra entries of a row (for the vectorized scan)
		PRE2_PERIOD = 1024,     // period (in entries) of the 2-adic pattern, must divide the row sizes
		M_SMALL = 2048,         // odd moduli up to M_SMALL use per-row strides
		MAX_Q = 65521,          // largest sieving prime
		T_MAX_E = 10,           // tables of T(q, e) for e <= T_MAX_E

		// Sieve depth by range size, measured for the 10^22 search limit (Zen 5): sieving primes up to 1021 for ranges with fewer
		// than TIER0_MAX_PRIMES primes (cheaper setup), up to 4093 below TIER1_MAX_PRIMES, up to 32749 for longer ranges (fewer
		// exact checks)
		NUM_TIERS = 6,
		TIER0_MAX_PRIMES = 4096,
		TIER1_MAX_PRIMES = 12288,
		NUM_W_CLASSES = 8,
	};

	const double FX = 67108864.0;       // fixed point: 2^26 per unit of natural logarithm
	const int MARGIN = 64;              // fixed-point slack (actual rounding error is at most ~10)
	const double W_SKIP = -1e-9;        // a range with W below this is skipped (the rounding error of W is below 1e-13)
	double* g_testW = nullptr;          // (/test) SearchRangeSieve stores W here and returns

	const unsigned int W30[8] = { 1, 7, 11, 13, 17, 19, 23, 29 };
	signed char CLS30[30];

	// Wheel stepping for a modulus m coprime to 30, u = index of (m mod 30) in W30:
	// from a hit in class c, the next hit coprime to 30 is DK[u][c] steps of m later, in class CN[u][c], and its position index
	// grows by DK[u][c] * (m / 30) + E30[u][c].
	unsigned char DK[8][8], CN[8][8], E30[8][8];
	// From residue s (mod 30), T0[u][s] steps of m reach the first residue coprime to 30, which is in class T0C[u][s]
	unsigned char T0[8][30], T0C[8][30];

	struct Tier
	{
		unsigned int Q;
		unsigned int numPrimes;
		double rho[100]; // rho[k] = max sigma(x)/x for x < 2^k with all prime factors > Q (rounded up)
	};
	Tier g_tiers[NUM_TIERS];

	std::vector<unsigned int> g_q;   // odd primes 3, 5, 7, ..., MAX_Q
	std::vector<num64> g_c64;        // 2^64 mod q
	std::vector<num64> g_c64sq;      // 2^64 mod q^2
	std::vector<num64> g_R;          // floor(2^64 / q), for fast reduction
	std::vector<num64> g_Rsq;        // floor(2^64 / q^2)
	std::vector<int> g_T[T_MAX_E + 1];
	int g_T2[128];
	num64 g_inv15;                   // 15^-1 mod 2^64
	bool g_initialized = false;

	// Inverses of the setup (a^-1 mod q for every sieving prime of a range): Fermat (a^(q-2)) with Montgomery multiplications in
	// 16-bit lanes (R = 2^16, q < 2^15), 8 primes per SSE2 or NEON vector, instead of an extended Euclid with a division per step for
	// every prime. The tables are padded to a multiple of MONT_GROUP with q = 3.
	enum : unsigned { MONT_GROUP = 8, MAX_TIER_PRIMES = 3584 };
	alignas(16) uint16_t g_mq[MAX_TIER_PRIMES];   // q
	alignas(16) uint16_t g_mqn[MAX_TIER_PRIMES];  // -q^-1 mod 2^16
	alignas(16) uint16_t g_mone[MAX_TIER_PRIMES]; // 2^16 mod q (1 in Montgomery form)
	alignas(16) uint16_t g_mr2[MAX_TIER_PRIMES];  // 2^32 mod q
	alignas(16) uint16_t g_mexp[MAX_TIER_PRIMES]; // q - 2
	unsigned char g_mtop[MAX_TIER_PRIMES / MONT_GROUP]; // the highest bit of the exponents of each group

	// Moduli m = q^k <= M_SMALL (q >= 7) of the rows: the first position in row c is jb - off[c] (mod m) with
	// jb = (r - P0) * 30^-1 mod m and off[c] = W30[c] * 30^-1 mod m (no divisions in AddModulus)
	struct RowMod
	{
		num64 R; // floor(2^64 / m)
		unsigned int m;
		unsigned int inv30;
		unsigned short off[8];
		// the same for the 210-wheel (q != 7): 210^-1 mod m and W210[s7][c] * 210^-1 mod m
		unsigned int inv210;
		unsigned short off210[6][8];
	};
	std::vector<RowMod> g_rowMod;
	unsigned short g_firstIdx[32768];
	std::vector<int> g_rowModIdx; // per prime index (q <= M_SMALL): index of q^1 in g_rowMod, -1 for 3 and 5

	FORCEINLINE double LogSigmaRatio(double q, int e)
	{
		if (e <= 0)
		{
			return 0.0;
		}
		// sigma(q^e) / q^e = (q - q^-e) / (q - 1)
		return log((q - pow(q, static_cast<double>(-e))) / (q - 1.0));
	}

	FORCEINLINE int FixedPoint(double x)
	{
		return static_cast<int>(llround(x * FX));
	}

	FORCEINLINE int T(unsigned int qi, int e)
	{
		return (e <= static_cast<int>(T_MAX_E)) ? g_T[e][qi] : FixedPoint(LogSigmaRatio(g_q[qi], e));
	}

	// x mod d for d < 2^32, R = floor(2^64 / d)
	FORCEINLINE num64 FastMod(num64 x, num64 d, num64 R)
	{
		num64 q;
		_umul128(x, R, &q);
		num64 r = x - q * d;
		if (r >= d)
		{
			r -= d;
		}
		return r;
	}

	// x mod d for 128-bit x and d < 2^32, c64 = 2^64 mod d
	FORCEINLINE num64 Mod128(const num128& x, num64 d, num64 c64, num64 R)
	{
		return FastMod(FastMod(HighWord(x), d, R) * c64 + FastMod(LowWord(x), d, R), d, R);
	}

	// a^-1 mod m, gcd(a, m) = 1, 0 < a < m < 2^32
	FORCEINLINE num64 InvMod32(num64 a, num64 m)
	{
		int64_t t = 0, nt = 1;
		unsigned int r = static_cast<unsigned int>(m), nr = static_cast<unsigned int>(a);
		while (nr)
		{
			const unsigned int q = r / nr;
			const int64_t tmp = t - static_cast<int64_t>(q) * nt;
			t = nt;
			nt = tmp;
			const unsigned int tmp2 = r - q * nr;
			r = nr;
			nr = tmp2;
		}
		return static_cast<num64>((t < 0) ? (t + static_cast<int64_t>(m)) : t);
	}

	// a^-1 mod m for any odd m < 2^63 coprime to a < m
	FORCEINLINE num64 InvMod64(num64 a, num64 m)
	{
		int64_t t = 0, nt = 1;
		num64 r = m, nr = a;
		while (nr)
		{
			const num64 q = r / nr;
			const int64_t tmp = t - static_cast<int64_t>(q) * nt;
			t = nt;
			nt = tmp;
			const num64 tmp2 = r - q * nr;
			r = nr;
			nr = tmp2;
		}
		return static_cast<num64>((t < 0) ? (t + static_cast<int64_t>(m)) : t);
	}

	FORCEINLINE num64 MulMod64(num64 a, num64 b, num64 m)
	{
		num64 hi;
		const num64 lo = _umul128(a, b, &hi);
		num64 rem;
		udiv128(hi, lo, m, &rem);
		return rem;
	}

#if RANGE_SIEVE_SSE2
	// x * y * 2^-16 mod q for x, y < q < 2^15 (q odd, qn = -q^-1 mod 2^16), result in [0, q)
	FORCEINLINE __m128i MontMul16(const __m128i x, const __m128i y, const __m128i q, const __m128i qn)
	{
		const __m128i lo = _mm_mullo_epi16(x, y);
		const __m128i hi = _mm_mulhi_epu16(x, y);
		const __m128i m = _mm_mullo_epi16(lo, qn);
		const __m128i mh = _mm_mulhi_epu16(m, q);
		// x y + m q == 0 (mod 2^16): the low halves add up to 2^16 (a carry) unless lo == 0
		const __m128i carry = _mm_andnot_si128(_mm_cmpeq_epi16(lo, _mm_setzero_si128()), _mm_set1_epi16(1));
		const __m128i u = _mm_add_epi16(_mm_add_epi16(hi, mh), carry); // < 1.5 q + 1 < 2 q
		// u - q is negative as a signed 16-bit number iff u < q (q < 2^15)
		const __m128i w = _mm_sub_epi16(u, q);
		return _mm_add_epi16(w, _mm_and_si128(_mm_srai_epi16(w, 15), q));
	}
#endif

#if AMICABLE_NEON
	// The same as the SSE2 code, 8 primes per NEON vector
	FORCEINLINE uint16x8_t MontMul16(const uint16x8_t x, const uint16x8_t y, const uint16x8_t q, const uint16x8_t qn)
	{
		const uint16x8_t xyl = vreinterpretq_u16_u32(vmull_u16(vget_low_u16(x), vget_low_u16(y)));
		const uint16x8_t xyh = vreinterpretq_u16_u32(vmull_high_u16(x, y));
		const uint16x8_t lo = vuzp1q_u16(xyl, xyh);
		const uint16x8_t hi = vuzp2q_u16(xyl, xyh);
		const uint16x8_t m = vmulq_u16(lo, qn);
		const uint16x8_t mh = vuzp2q_u16(vreinterpretq_u16_u32(vmull_u16(vget_low_u16(m), vget_low_u16(q))), vreinterpretq_u16_u32(vmull_high_u16(m, q)));
		// the carry: vtstq is -1 where lo != 0
		const uint16x8_t u = vsubq_u16(vaddq_u16(hi, mh), vtstq_u16(lo, lo)); // < 2 q
		// u - q wraps around above u iff u < q
		return vminq_u16(u, vsubq_u16(u, q));
	}

	void BatchInverseNEON(const uint16_t* a, const uint16_t* b, uint16_t* inv, uint16_t* r, unsigned int n)
	{
		const uint16x8_t one = vdupq_n_u16(1);
		unsigned int i = 0;
		for (; i + 4 * MONT_GROUP <= n; i += 4 * MONT_GROUP)
		{
			uint16x8_t q[4], qn[4], e[4], am[4], x[4];
			int top = 0;
			for (unsigned int k = 0; k < 4; ++k)
			{
				const unsigned int j = i + k * MONT_GROUP;
				q[k] = vld1q_u16(g_mq + j);
				qn[k] = vld1q_u16(g_mqn + j);
				e[k] = vld1q_u16(g_mexp + j);
				am[k] = MontMul16(vld1q_u16(a + j), vld1q_u16(g_mr2 + j), q[k], qn[k]);
				x[k] = vld1q_u16(g_mone + j);
				top = std::max(top, static_cast<int>(g_mtop[j / MONT_GROUP]));
			}
			for (int bit = top; bit >= 0; --bit)
			{
				const uint16x8_t bm = vdupq_n_u16(static_cast<uint16_t>(1U << bit));
				for (unsigned int k = 0; k < 4; ++k)
				{
					const uint16x8_t sq = MontMul16(x[k], x[k], q[k], qn[k]);
					x[k] = vbslq_u16(vtstq_u16(e[k], bm), MontMul16(sq, am[k], q[k], qn[k]), sq);
				}
			}
			for (unsigned int k = 0; k < 4; ++k)
			{
				const unsigned int j = i + k * MONT_GROUP;
				vst1q_u16(inv + j, MontMul16(x[k], one, q[k], qn[k]));
				vst1q_u16(r + j, MontMul16(x[k], vld1q_u16(b + j), q[k], qn[k]));
			}
		}
		for (; i < n; i += MONT_GROUP)
		{
			const uint16x8_t q = vld1q_u16(g_mq + i);
			const uint16x8_t qn = vld1q_u16(g_mqn + i);
			const uint16x8_t e = vld1q_u16(g_mexp + i);
			const uint16x8_t am = MontMul16(vld1q_u16(a + i), vld1q_u16(g_mr2 + i), q, qn);
			uint16x8_t x = vld1q_u16(g_mone + i);
			for (int bit = g_mtop[i / MONT_GROUP]; bit >= 0; --bit)
			{
				const uint16x8_t sq = MontMul16(x, x, q, qn);
				x = vbslq_u16(vtstq_u16(e, vdupq_n_u16(static_cast<uint16_t>(1U << bit))), MontMul16(sq, am, q, qn), sq);
			}
			vst1q_u16(inv + i, MontMul16(x, one, q, qn));
			vst1q_u16(r + i, MontMul16(x, vld1q_u16(b + i), q, qn));
		}
	}
#endif

#if AMICABLE_RVV
	bool g_rvv = false; // RangeSieveInit: the CPU and the kernel have the vector extension (and not /sieve_scan 0)

	// The kernel reports the ratified vector extension (1.0) with riscv_hwprobe (Linux 6.5); a process can have it switched off
	bool HasRVV()
	{
		if (!(RiscvExtensions() & 4))
		{
			return false;
		}
		const int state = prctl(70, 0UL, 0UL, 0UL, 0UL); // PR_RISCV_V_GET_CONTROL: 1 = off, 0 = the system's default
		if (state >= 0)
		{
			if ((state & 3) == 1)
			{
				return false;
			}
			if ((state & 3) == 0)
			{
				FILE* f = fopen("/proc/sys/abi/riscv_v_default_allow", "r");
				if (f)
				{
					const int c = fgetc(f);
					fclose(f);
					if (c == '0')
					{
						return false;
					}
				}
			}
		}
		return true;
	}

	RANGE_SIEVE_TARGET_RVV unsigned int VectorBitsRVV()
	{
		return static_cast<unsigned int>(__riscv_vsetvlmax_e8m1()) * 8;
	}

	// The same as the SSE2 code, as many primes per step as the vectors hold (2 registers: 32 primes with 256-bit vectors)
	RANGE_SIEVE_TARGET_RVV FORCEINLINE vuint16m2_t MontMul16RVV(const vuint16m2_t x, const vuint16m2_t y, const vuint16m2_t q, const vuint16m2_t qn, const size_t vl)
	{
		const vuint16m2_t lo = __riscv_vmul_vv_u16m2(x, y, vl);
		const vuint16m2_t hi = __riscv_vmulhu_vv_u16m2(x, y, vl);
		const vuint16m2_t mh = __riscv_vmulhu_vv_u16m2(__riscv_vmul_vv_u16m2(lo, qn, vl), q, vl);
		// the carry: 1 where lo != 0
		const vuint16m2_t s = __riscv_vadd_vv_u16m2(hi, mh, vl);
		const vuint16m2_t u = __riscv_vadd_vx_u16m2_mu(__riscv_vmsne_vx_u16m2_b8(lo, 0, vl), s, s, 1, vl); // < 2 q
		// u - q wraps around above u iff u < q
		return __riscv_vminu_vv_u16m2(u, __riscv_vsub_vv_u16m2(u, q, vl), vl);
	}

	RANGE_SIEVE_TARGET_RVV void BatchInverseRVV(const uint16_t* a, const uint16_t* b, uint16_t* inv, uint16_t* r, unsigned int n)
	{
		for (unsigned int i = 0; i < n;)
		{
			const size_t vl = __riscv_vsetvl_e16m2(n - i);
			const vuint16m2_t q = __riscv_vle16_v_u16m2(g_mq + i, vl);
			const vuint16m2_t qn = __riscv_vle16_v_u16m2(g_mqn + i, vl);
			const vuint16m2_t e = __riscv_vle16_v_u16m2(g_mexp + i, vl);
			const vuint16m2_t am = MontMul16RVV(__riscv_vle16_v_u16m2(a + i, vl), __riscv_vle16_v_u16m2(g_mr2 + i, vl), q, qn, vl);
			vuint16m2_t x = __riscv_vle16_v_u16m2(g_mone + i, vl);
			int top = 0;
			for (unsigned int g = i / MONT_GROUP; g <= (i + static_cast<unsigned int>(vl) - 1) / MONT_GROUP; ++g)
			{
				top = std::max(top, static_cast<int>(g_mtop[g]));
			}
			for (int bit = top; bit >= 0; --bit)
			{
				const vuint16m2_t sq = MontMul16RVV(x, x, q, qn, vl);
				const vbool8_t m = __riscv_vmsne_vx_u16m2_b8(__riscv_vand_vx_u16m2(e, static_cast<uint16_t>(1U << bit), vl), 0, vl);
				x = __riscv_vmerge_vvm_u16m2(sq, MontMul16RVV(sq, am, q, qn, vl), m, vl);
			}
			__riscv_vse16_v_u16m2(inv + i, MontMul16RVV(x, __riscv_vmv_v_x_u16m2(1, vl), q, qn, vl), vl);
			__riscv_vse16_v_u16m2(r + i, MontMul16RVV(x, __riscv_vle16_v_u16m2(b + i, vl), q, qn, vl), vl);
			i += static_cast<unsigned int>(vl);
		}
	}
#endif

	// For the first n primes (n a multiple of MONT_GROUP): inv[i] = a[i]^-1 mod q and r[i] = b[i] * a[i]^-1 mod q (a[i] < q, b[i] < q;
	// a[i] == 0 gives inv[i] == r[i] == 0)
	void BatchInverse(const uint16_t* a, const uint16_t* b, uint16_t* inv, uint16_t* r, unsigned int n)
	{
#if RANGE_SIEVE_SSE2
		const __m128i one = _mm_set1_epi16(1);
		unsigned int i = 0;
		// 4 groups at a time: each exponentiation is a chain of dependent multiplications (one group alone was latency bound)
		for (; i + 4 * MONT_GROUP <= n; i += 4 * MONT_GROUP)
		{
			__m128i am[4];
			__m128i x[4];
			int top = 0;
			for (unsigned int k = 0; k < 4; ++k)
			{
				const unsigned int j = i + k * MONT_GROUP;
				const __m128i q = _mm_load_si128(reinterpret_cast<const __m128i*>(g_mq + j));
				const __m128i qn = _mm_load_si128(reinterpret_cast<const __m128i*>(g_mqn + j));
				am[k] = MontMul16(_mm_load_si128(reinterpret_cast<const __m128i*>(a + j)), _mm_load_si128(reinterpret_cast<const __m128i*>(g_mr2 + j)), q, qn);
				x[k] = _mm_load_si128(reinterpret_cast<const __m128i*>(g_mone + j));
				top = std::max(top, static_cast<int>(g_mtop[j / MONT_GROUP]));
			}
			for (int bit = top; bit >= 0; --bit)
			{
				const __m128i bm = _mm_set1_epi16(static_cast<short>(1 << bit));
				for (unsigned int k = 0; k < 4; ++k)
				{
					const unsigned int j = i + k * MONT_GROUP;
					const __m128i q = _mm_load_si128(reinterpret_cast<const __m128i*>(g_mq + j));
					const __m128i qn = _mm_load_si128(reinterpret_cast<const __m128i*>(g_mqn + j));
					const __m128i e = _mm_load_si128(reinterpret_cast<const __m128i*>(g_mexp + j));
					const __m128i sq = MontMul16(x[k], x[k], q, qn);
					const __m128i y = MontMul16(sq, am[k], q, qn);
					const __m128i mask = _mm_cmpeq_epi16(_mm_and_si128(e, bm), bm);
					x[k] = _mm_or_si128(_mm_and_si128(mask, y), _mm_andnot_si128(mask, sq));
				}
			}
			for (unsigned int k = 0; k < 4; ++k)
			{
				const unsigned int j = i + k * MONT_GROUP;
				const __m128i q = _mm_load_si128(reinterpret_cast<const __m128i*>(g_mq + j));
				const __m128i qn = _mm_load_si128(reinterpret_cast<const __m128i*>(g_mqn + j));
				_mm_store_si128(reinterpret_cast<__m128i*>(inv + j), MontMul16(x[k], one, q, qn));
				_mm_store_si128(reinterpret_cast<__m128i*>(r + j), MontMul16(x[k], _mm_load_si128(reinterpret_cast<const __m128i*>(b + j)), q, qn));
			}
		}
		for (; i < n; i += MONT_GROUP)
		{
			const __m128i q = _mm_load_si128(reinterpret_cast<const __m128i*>(g_mq + i));
			const __m128i qn = _mm_load_si128(reinterpret_cast<const __m128i*>(g_mqn + i));
			const __m128i e = _mm_load_si128(reinterpret_cast<const __m128i*>(g_mexp + i));
			const __m128i am = MontMul16(_mm_load_si128(reinterpret_cast<const __m128i*>(a + i)), _mm_load_si128(reinterpret_cast<const __m128i*>(g_mr2 + i)), q, qn);
			__m128i x = _mm_load_si128(reinterpret_cast<const __m128i*>(g_mone + i));
			for (int bit = g_mtop[i / MONT_GROUP]; bit >= 0; --bit)
			{
				x = MontMul16(x, x, q, qn);
				const __m128i y = MontMul16(x, am, q, qn);
				const __m128i bm = _mm_set1_epi16(static_cast<short>(1 << bit));
				const __m128i mask = _mm_cmpeq_epi16(_mm_and_si128(e, bm), bm);
				x = _mm_or_si128(_mm_and_si128(mask, y), _mm_andnot_si128(mask, x));
			}
			// x = a^-1 * 2^16 mod q
			_mm_store_si128(reinterpret_cast<__m128i*>(inv + i), MontMul16(x, one, q, qn));
			_mm_store_si128(reinterpret_cast<__m128i*>(r + i), MontMul16(x, _mm_load_si128(reinterpret_cast<const __m128i*>(b + i)), q, qn));
		}
#else
#if AMICABLE_NEON
		// (/sieve_scan 0: the portable code)
		if (g_RangeSieveScanLevel != 0)
		{
			BatchInverseNEON(a, b, inv, r, n);
			return;
		}
#endif
#if AMICABLE_RVV
		if (g_rvv)
		{
			BatchInverseRVV(a, b, inv, r, n);
			return;
		}
#endif
		for (unsigned int i = 0; i < n; ++i)
		{
			const num64 q = g_mq[i];
			const num64 ai = (a[i] == 0) ? 0 : InvMod32(a[i], q);
			inv[i] = static_cast<uint16_t>(ai);
			r[i] = static_cast<uint16_t>((ai * b[i]) % q);
		}
#endif
	}

	// The scan: the sums v = row[j] + pat[j % PRE2_PERIOD] (pat: the 2-adic pattern of the row with the constants) of the positions
	// j < len (len a multiple of 32), the ones with lo <= v <= hi written to out (positions) and outVal (sums), their number returned;
	// it sets row[0..len) back to 0 (the rows are 0 outside the scan: the next segment and range start from 0, instead of a copy of
	// the pattern in every row of every segment). SSE2, AVX2 and AVX-512 versions, chosen at RangeSieveInit by the CPU (the build
	// targets SSE2; g_RangeSieveScanLevel can choose a lower one). (x - lo) <= (hi - lo) as unsigned 32-bit numbers <=> lo <= x <= hi.
	typedef unsigned int (*ScanRowFn)(int* row, const int* pat, unsigned int len, int lo, int hi, unsigned short* out, int* outVal);

#if !RANGE_SIEVE_SSE2
	FORCEINLINE unsigned int ScanBlock(const int* row, const int* pp, unsigned int j, unsigned int cnt, int lo, int hi, unsigned short* out, int* outVal, unsigned int n)
	{
		for (unsigned int t = 0; t < cnt; ++t)
		{
			const int v = row[j + t] + pp[t];
			if ((v >= lo) && (v <= hi))
			{
				out[n] = static_cast<unsigned short>(j + t);
				outVal[n] = v;
				++n;
			}
		}
		return n;
	}
#endif

	unsigned int ScanRowSSE2(int* row, const int* pat, unsigned int len, int lo, int hi, unsigned short* out, int* outVal)
	{
		unsigned int n = 0;
		const bool empty = (hi < lo);
#if RANGE_SIEVE_SSE2
		const __m128i vlo = _mm_set1_epi32(lo - 1);
		const __m128i vhi = _mm_set1_epi32(hi + 1);
		const __m128i zero = _mm_setzero_si128();
#endif
		for (unsigned int j = 0; j < len; j += 16)
		{
			const int* pp = pat + (j & (PRE2_PERIOD - 1));
#if RANGE_SIEVE_SSE2
			__m128i* r = reinterpret_cast<__m128i*>(row + j);
			if (!empty)
			{
				const __m128i a = _mm_add_epi32(_mm_loadu_si128(r), _mm_loadu_si128(reinterpret_cast<const __m128i*>(pp)));
				const __m128i b = _mm_add_epi32(_mm_loadu_si128(r + 1), _mm_loadu_si128(reinterpret_cast<const __m128i*>(pp + 4)));
				const __m128i d = _mm_add_epi32(_mm_loadu_si128(r + 2), _mm_loadu_si128(reinterpret_cast<const __m128i*>(pp + 8)));
				const __m128i e = _mm_add_epi32(_mm_loadu_si128(r + 3), _mm_loadu_si128(reinterpret_cast<const __m128i*>(pp + 12)));
				const __m128i ma = _mm_and_si128(_mm_cmpgt_epi32(a, vlo), _mm_cmplt_epi32(a, vhi));
				const __m128i mb = _mm_and_si128(_mm_cmpgt_epi32(b, vlo), _mm_cmplt_epi32(b, vhi));
				const __m128i md = _mm_and_si128(_mm_cmpgt_epi32(d, vlo), _mm_cmplt_epi32(d, vhi));
				const __m128i me = _mm_and_si128(_mm_cmpgt_epi32(e, vlo), _mm_cmplt_epi32(e, vhi));
				if (_mm_movemask_epi8(_mm_or_si128(_mm_or_si128(ma, mb), _mm_or_si128(md, me))) != 0)
				{
					// the entries in the window from the masks, as in the AVX-512 code
					unsigned int k = static_cast<unsigned int>(_mm_movemask_ps(_mm_castsi128_ps(ma)) | (_mm_movemask_ps(_mm_castsi128_ps(mb)) << 4)
						| (_mm_movemask_ps(_mm_castsi128_ps(md)) << 8) | (_mm_movemask_ps(_mm_castsi128_ps(me)) << 12));
					do
					{
						unsigned long t;
						_BitScanForward(&t, k);
						out[n] = static_cast<unsigned short>(j + t);
						outVal[n] = row[j + t] + pp[t];
						++n;
						k &= k - 1;
					} while (k);
				}
			}
			_mm_storeu_si128(r, zero);
			_mm_storeu_si128(r + 1, zero);
			_mm_storeu_si128(r + 2, zero);
			_mm_storeu_si128(r + 3, zero);
#else
			if (!empty)
			{
				n = ScanBlock(row, pp, j, 16, lo, hi, out, outVal, n);
			}
			for (unsigned int t = 0; t < 16; ++t)
			{
				row[j + t] = 0;
			}
#endif
		}
		return n;
	}

#if AMICABLE_X64
	RANGE_SIEVE_TARGET_AVX2 unsigned int ScanRowAVX2(int* row, const int* pat, unsigned int len, int lo, int hi, unsigned short* out, int* outVal)
	{
		unsigned int n = 0;
		const bool empty = (hi < lo);
		const __m256i vlo = _mm256_set1_epi32(lo);
		const __m256i vw = _mm256_set1_epi32(static_cast<int>(static_cast<unsigned int>(hi) - static_cast<unsigned int>(lo)));
		const __m256i zero = _mm256_setzero_si256();
		for (unsigned int j = 0; j < len; j += 32)
		{
			const int* pp = pat + (j & (PRE2_PERIOD - 1));
			__m256i* r = reinterpret_cast<__m256i*>(row + j);
			if (!empty)
			{
				const __m256i a = _mm256_sub_epi32(_mm256_add_epi32(_mm256_loadu_si256(r), _mm256_loadu_si256(reinterpret_cast<const __m256i*>(pp))), vlo);
				const __m256i b = _mm256_sub_epi32(_mm256_add_epi32(_mm256_loadu_si256(r + 1), _mm256_loadu_si256(reinterpret_cast<const __m256i*>(pp + 8))), vlo);
				const __m256i d = _mm256_sub_epi32(_mm256_add_epi32(_mm256_loadu_si256(r + 2), _mm256_loadu_si256(reinterpret_cast<const __m256i*>(pp + 16))), vlo);
				const __m256i e = _mm256_sub_epi32(_mm256_add_epi32(_mm256_loadu_si256(r + 3), _mm256_loadu_si256(reinterpret_cast<const __m256i*>(pp + 24))), vlo);
				const __m256i ma = _mm256_cmpeq_epi32(_mm256_min_epu32(a, vw), a);
				const __m256i mb = _mm256_cmpeq_epi32(_mm256_min_epu32(b, vw), b);
				const __m256i md = _mm256_cmpeq_epi32(_mm256_min_epu32(d, vw), d);
				const __m256i me = _mm256_cmpeq_epi32(_mm256_min_epu32(e, vw), e);
				const __m256i any = _mm256_or_si256(_mm256_or_si256(ma, mb), _mm256_or_si256(md, me));
				if (!_mm256_testz_si256(any, any))
				{
					unsigned int k = static_cast<unsigned int>(_mm256_movemask_ps(_mm256_castsi256_ps(ma))) | (static_cast<unsigned int>(_mm256_movemask_ps(_mm256_castsi256_ps(mb))) << 8)
						| (static_cast<unsigned int>(_mm256_movemask_ps(_mm256_castsi256_ps(md))) << 16) | (static_cast<unsigned int>(_mm256_movemask_ps(_mm256_castsi256_ps(me))) << 24);
					do
					{
						unsigned long t;
						_BitScanForward(&t, k);
						out[n] = static_cast<unsigned short>(j + t);
						outVal[n] = row[j + t] + pp[t];
						++n;
						k &= k - 1;
					} while (k);
				}
			}
			_mm256_storeu_si256(r, zero);
			_mm256_storeu_si256(r + 1, zero);
			_mm256_storeu_si256(r + 2, zero);
			_mm256_storeu_si256(r + 3, zero);
		}
		_mm256_zeroupper();
		return n;
	}

	RANGE_SIEVE_TARGET_AVX512 unsigned int ScanRowAVX512(int* row, const int* pat, unsigned int len, int lo, int hi, unsigned short* out, int* outVal)
	{
		unsigned int n = 0;
		const bool empty = (hi < lo);
		const __m512i vlo = _mm512_set1_epi32(lo);
		const __m512i vw = _mm512_set1_epi32(static_cast<int>(static_cast<unsigned int>(hi) - static_cast<unsigned int>(lo)));
		const __m512i zero = _mm512_setzero_si512();
		alignas(64) int vals[32];
		for (unsigned int j = 0; j < len; j += 32)
		{
			const int* pp = pat + (j & (PRE2_PERIOD - 1));
			const __m512i a = _mm512_add_epi32(_mm512_loadu_si512(row + j), _mm512_loadu_si512(pp));
			const __m512i b = _mm512_add_epi32(_mm512_loadu_si512(row + j + 16), _mm512_loadu_si512(pp + 16));
			_mm512_storeu_si512(row + j, zero);
			_mm512_storeu_si512(row + j + 16, zero);
			if (!empty)
			{
				const unsigned int ka = _mm512_cmple_epu32_mask(_mm512_sub_epi32(a, vlo), vw);
				const unsigned int kb = _mm512_cmple_epu32_mask(_mm512_sub_epi32(b, vlo), vw);
				unsigned int k = ka | (kb << 16);
				if (k)
				{
					_mm512_store_si512(vals, a);
					_mm512_store_si512(vals + 16, b);
					do
					{
						unsigned long t;
						_BitScanForward(&t, k);
						out[n] = static_cast<unsigned short>(j + t);
						outVal[n] = vals[t];
						++n;
						k &= k - 1;
					} while (k);
				}
			}
		}
		_mm256_zeroupper();
		return n;
	}

#endif

#if AMICABLE_NEON
	// 16 entries per step, as the SSE2 code
	unsigned int ScanRowNEON(int* row, const int* pat, unsigned int len, int lo, int hi, unsigned short* out, int* outVal)
	{
		unsigned int n = 0;
		const bool empty = (hi < lo);
		const uint32x4_t vlo = vdupq_n_u32(static_cast<unsigned int>(lo));
		const uint32x4_t vw = vdupq_n_u32(static_cast<unsigned int>(hi) - static_cast<unsigned int>(lo));
		const int32x4_t zero = vdupq_n_s32(0);
		for (unsigned int j = 0; j < len; j += 16)
		{
			const int* pp = pat + (j & (PRE2_PERIOD - 1));
			int* r = row + j;
			if (!empty)
			{
				const uint32x4_t a = vsubq_u32(vreinterpretq_u32_s32(vaddq_s32(vld1q_s32(r), vld1q_s32(pp))), vlo);
				const uint32x4_t b = vsubq_u32(vreinterpretq_u32_s32(vaddq_s32(vld1q_s32(r + 4), vld1q_s32(pp + 4))), vlo);
				const uint32x4_t d = vsubq_u32(vreinterpretq_u32_s32(vaddq_s32(vld1q_s32(r + 8), vld1q_s32(pp + 8))), vlo);
				const uint32x4_t e = vsubq_u32(vreinterpretq_u32_s32(vaddq_s32(vld1q_s32(r + 12), vld1q_s32(pp + 12))), vlo);
				if (vmaxvq_u32(vcleq_u32(vminq_u32(vminq_u32(a, b), vminq_u32(d, e)), vw)) != 0)
				{
					// 4 bits per entry (NEON has no movemask), then the entries in the window as in the AVX-512 code
					const uint16x8_t mab = vcombine_u16(vmovn_u32(vcleq_u32(a, vw)), vmovn_u32(vcleq_u32(b, vw)));
					const uint16x8_t mde = vcombine_u16(vmovn_u32(vcleq_u32(d, vw)), vmovn_u32(vcleq_u32(e, vw)));
					const uint16x8_t m = vreinterpretq_u16_u8(vcombine_u8(vmovn_u16(mab), vmovn_u16(mde)));
					num64 k = vget_lane_u64(vreinterpret_u64_u8(vshrn_n_u16(m, 4)), 0) & 0x1111111111111111ULL;
					do
					{
						unsigned long t;
						_BitScanForward64(&t, k);
						t >>= 2;
						out[n] = static_cast<unsigned short>(j + t);
						outVal[n] = r[t] + pp[t];
						++n;
						k &= k - 1;
					} while (k);
				}
			}
			vst1q_s32(r, zero);
			vst1q_s32(r + 4, zero);
			vst1q_s32(r + 8, zero);
			vst1q_s32(r + 12, zero);
		}
		return n;
	}
#endif

#if AMICABLE_RVV
	// As many entries per step as the vectors hold (8 registers: 64 entries with 256-bit vectors), at most to the end of the pattern
	RANGE_SIEVE_TARGET_RVV unsigned int ScanRowRVV(int* row, const int* pat, unsigned int len, int lo, int hi, unsigned short* out, int* outVal)
	{
		unsigned int n = 0;
		const bool empty = (hi < lo);
		const unsigned int w = static_cast<unsigned int>(hi) - static_cast<unsigned int>(lo);
		for (unsigned int j = 0; j < len;)
		{
			const unsigned int p = j & (PRE2_PERIOD - 1);
			const int* pp = pat + p;
			int* r = row + j;
			const size_t vl = __riscv_vsetvl_e32m8(std::min<unsigned int>(len - j, PRE2_PERIOD - p));
			if (!empty)
			{
				const vint32m8_t v = __riscv_vadd_vv_i32m8(__riscv_vle32_v_i32m8(r, vl), __riscv_vle32_v_i32m8(pp, vl), vl);
				const vbool4_t m = __riscv_vmsleu_vx_u32m8_b4(__riscv_vsub_vx_u32m8(__riscv_vreinterpret_v_i32m8_u32m8(v), static_cast<unsigned int>(lo), vl), w, vl);
				if (__riscv_vfirst_m_b4(m, vl) >= 0)
				{
					// the entries in the window from the mask, as in the AVX-512 code. The mask has vl <= PRE2_PERIOD bits and is stored
					// in whole bytes; its bits after vl can be set
					num64 bits[PRE2_PERIOD / 64];
					const size_t last = (vl - 1) / 64;
					bits[last] = 0;
					__riscv_vsm_v_b4(reinterpret_cast<uint8_t*>(bits), m, vl);
					if (vl & 63)
					{
						bits[last] &= (num64(1) << (vl & 63)) - 1;
					}
					for (size_t i = 0; i <= last; ++i)
					{
						for (num64 k = bits[i]; k; k &= k - 1)
						{
							unsigned long t;
							_BitScanForward64(&t, k);
							t += i * 64;
							out[n] = static_cast<unsigned short>(j + t);
							outVal[n] = r[t] + pp[t];
							++n;
						}
					}
				}
			}
			__riscv_vse32_v_i32m8(r, __riscv_vmv_v_x_i32m8(0, vl), vl);
			j += static_cast<unsigned int>(vl);
		}
		return n;
	}
#endif

	ScanRowFn g_scanRow = ScanRowSSE2;

	// 0: SSE2 (or the portable code), 1: AVX2, 2: AVX-512 (F), each with OS support of the registers. ARM64: 1 is NEON.
	// RISC-V: 1 is the vector extension
	int DetectScanLevel()
	{
#if AMICABLE_NEON
		return 1;
#elif AMICABLE_RVV
		return HasRVV() ? 1 : 0;
#elif !AMICABLE_X64
		return 0;
#elif defined(_MSC_VER)
		int r[4];
		__cpuid(r, 0);
		const int maxLeaf = r[0];
		__cpuid(r, 1);
		const bool osxsave = ((r[2] >> 27) & 1) != 0;
		const bool avx = ((r[2] >> 28) & 1) != 0;
		if (!osxsave || !avx || (maxLeaf < 7))
		{
			return 0;
		}
		const unsigned long long xcr0 = _xgetbv(0);
		__cpuidex(r, 7, 0);
		const bool avx2 = ((r[1] >> 5) & 1) != 0;
		const bool avx512f = ((r[1] >> 16) & 1) != 0;
		if (avx512f && ((xcr0 & 0xE6) == 0xE6))
		{
			return 2;
		}
		if (avx2 && ((xcr0 & 6) == 6))
		{
			return 1;
		}
		return 0;
#else
		__builtin_cpu_init();
		if (__builtin_cpu_supports("avx512f"))
		{
			return 2;
		}
		if (__builtin_cpu_supports("avx2"))
		{
			return 1;
		}
		return 0;
#endif
	}

	FORCEINLINE num64 PopCount64(num64 x)
	{
		x = x - ((x >> 1) & 0x5555555555555555ULL);
		x = (x & 0x3333333333333333ULL) + ((x >> 2) & 0x3333333333333333ULL);
		x = (x + (x >> 4)) & 0x0F0F0F0F0F0F0F0FULL;
		return (x * 0x0101010101010101ULL) >> 56;
	}

	struct NumberAndSum
	{
		num128 N;
		num128 S;
	};

	// max sigma(x)/x over x < maxN made of consecutive primes starting after p (non-increasing exponents), as in PrimeTables.cpp
	void MaxSumRatio(PrimeIterator p, num64 maxPower, const num128& maxN, NumberAndSum cur, double& best)
	{
		++p;
		const num128 startSum = cur.S;
		for (num64 k = 1; k <= maxPower; ++k)
		{
			const num128 nextN = cur.N * p.Get();
			if (nextN >= maxN)
			{
				const double r = Num128ToDouble(cur.S) / Num128ToDouble(cur.N);
				if (r > best)
				{
					best = r;
				}
				return;
			}
			cur.N = nextN;
			cur.S = cur.S * p.Get() + startSum;
			MaxSumRatio(p, k, maxN, cur, best);
		}
	}

	// Moduli of a row: fixed capacity (RangeSieveInit checks it: the moduli <= M_SMALL, at most 64 powers of 2 and 64 of 3 and 5)
	enum : unsigned { ROW_CAP = 512 };
	struct RowList
	{
		num64 next[ROW_CAP];
		num64 stride[ROW_CAP];
		int inc[ROW_CAP];
		unsigned int count;

		FORCEINLINE void Add(const num64 n, const num64 s, const int v)
		{
			next[count] = n;
			stride[count] = s;
			inc[count] = v;
			++count;
		}
	};

	// A modulus m > M_SMALL coprime to 30 (wheel-pattern stepping): its hits coprime to 30 repeat with period 30 m, 8 hits per
	// period, one in each row; the 8 hits are stored in order (row offset and position increment after the hit), and k is the
	// next one. (Before: the next row and step from tables indexed by the current row, a chain of dependent loads per hit.)
	struct WheelMod
	{
		unsigned short row[8];  // row offset (row * row stride) of hit k of the period
		unsigned short step[8]; // position increment after hit k
		unsigned int j;         // position of the next hit in its row
		int inc;
		unsigned int k;
	};
	static_assert(7 * (SEG_LARGE + SEG_PAD) < 65536, "WheelMod::row");
	static_assert((SEG_LARGE % PRE2_PERIOD == 0) && (SEG_SMALL % PRE2_PERIOD == 0), "row sizes");
	enum : unsigned { WHEEL_MOD_MAX = 1U << 18 }; // WheelMod for m < WHEEL_MOD_MAX (16-bit steps: 6 * (m / 30) + 6 < 2^16)

	// larger moduli (prime powers: fewer than 0.25 hits per segment): the same with 64-bit positions and steps
	struct BigWheelMod
	{
		num64 step[8];
		unsigned int row[8];
		num64 j;
		int inc;
		unsigned int k;
	};

	// ---- layouts ----
	// 30-wheel (s7 = 0): row c of a segment holds p = segStart + 30 j + W30[c]. 210-wheel (s7 = 1..6, long ranges): six sub-sieves,
	// one per p mod 7 = s7, each with the rows of the 30-wheel and the step 210: row c holds p = segStart + 210 j + W210[s7][c], where
	// W210[s7][c] = W30[c] + 30 tau == s7 (mod 7). A sub-sieve segment has as many positions as a 30-wheel segment and covers 7 times
	// as many numbers (6 sub-sieve segments instead of 7 segments): the positions with 7 | p are gone, and so are the hits of 7 (its
	// first power is a constant of the sub-sieve p == r (mod 7), its higher powers are row strides 7^(k-1) there). A modulus m
	// coprime to 210 has the hits p == r (mod m), p == s7 (mod 7) in a sub-sieve: the wheel stepping of 7 m.
	unsigned int W210[7][8]; // W210[0] = W30
	const unsigned int INV7[7] = { 0, 1, 4, 5, 2, 3, 6 };
	num64 g_inv35pow[2][2][48]; // [3 or 5][30- or 210-wheel][k]: (step / q)^-1 mod q^(k-1)
	num64 g_inv7pow[24];        // [k]: 30^-1 mod 7^(k-1)
	num64 g_inv105;             // 105^-1 mod 2^64
	enum : unsigned { LAYOUT210_MIN_SPAN = 4 * 210 * SEG_LARGE }; // (the same for both row sizes)

	// a modulus q^k <= span (q odd, not q = 3, 5 with k = 1) with its root r (q^k | A1 p + B1 <=> p == r (mod q^k)) and P0 mod q^k
	struct ModRoot
	{
		num64 m;
		num64 r;
		num64 P0modm;
		const RowMod* rm; // the entry of g_rowMod if q >= 7 and m <= M_SMALL
		int inc;
		unsigned int q;
		int k;
	};

	// a power of 2 (2^k <= span, k >= 2) with its root
	struct TwoRoot
	{
		num64 m;
		num64 r;
		int inc;
	};

	struct SparseHit
	{
		num64 p;
		int inc;

		bool operator<(const SparseHit& other) const { return p < other.p; }
	};

	struct SieveStateBase
	{
		unsigned int seg; // entries per row and segment: the state is a SieveState<seg>
		RowList rows[8];
		std::vector<WheelMod> wheel;
		std::vector<BigWheelMod> big;
		std::vector<SparseHit> sparse;
		std::vector<ModRoot> mods;
		std::vector<TwoRoot> two;
		std::vector<unsigned char> bandBytes;
		CofactorBand band;
		int pre2[8 * PRE2_PERIOD];
		// setup: A1 mod q, -B1 mod q, A1^-1 mod q and the root -B1 / A1 mod q for every sieving prime
		alignas(16) uint16_t a1[MAX_TIER_PRIMES];
		alignas(16) uint16_t nb1[MAX_TIER_PRIMES];
		alignas(16) uint16_t inv[MAX_TIER_PRIMES];
		alignas(16) uint16_t root[MAX_TIER_PRIMES];
	};

	// (SEG: entries per row and segment)
	template <unsigned int SEG> struct SieveState : SieveStateBase
	{
		enum : unsigned { SEG_STRIDE = SEG + SEG_PAD }; // row stride
		int S[8 * SEG_STRIDE];
		// positions of a row inside the window and their sums (the scan)
		unsigned short cand[SEG_STRIDE];
		int candVal[SEG_STRIDE];
	};

	THREAD_LOCAL SieveStateBase* t_state = nullptr;
	THREAD_LOCAL int t_lastTier = -1;
	THREAD_LOCAL double t_lastCheckShare = 0.0;
	// MODEL TIER: state of the last call (thread local) for the cost model that picks the sieve depth of the next chunk
	THREAD_LOCAL num64 t_lastCycles = 0;
	THREAD_LOCAL num64 t_lastCheckCycles = 0;
	THREAD_LOCAL num64 t_lastSurvivors = 0;
	THREAD_LOCAL num64 t_lastNumbers = 0;
	THREAD_LOCAL int t_lastWClass = NUM_W_CLASSES - 1;
	// MODEL TIER: per-tier sum of 1/(q-1) over the primes q <= Q(t), a proxy for the number of sieve hits per number
	double g_tierHits[NUM_TIERS];
	// MODEL TIER: the sieve cost of one number at each tier in the units of the study's measured table (ns/candidate, without the
	// survivor checks): S(t) = 0.07148 H(t) + 4.876e-5 numPrimes(t) + 0.01055. The constants fit the per-tier costs measured in the
	// study (DOC/01 section 1.1: 0.29/0.19/0.19/0.26/0.28/0.35 ns/candidate with check shares 38/21/10/5.6/2.3/1.2 %): the H(t)
	// proxy alone attributes only +10% to the deepest tier where the measured cost is +60%, the per-prime term covers the modulus
	// registration (DivStep) cost. Filled in RangeSieveInit.
	double g_tierSieveCost[NUM_TIERS];
	std::atomic<num64> g_tierUsedCount[NUM_TIERS];
	std::atomic<num64> g_tierUsedNumbers[NUM_TIERS];


	int DirectSum(num128 N, unsigned int numQ, int* sums = nullptr);

	struct SieveRange
	{
		num128 M0, sumM0, A, B;
		unsigned int mask;
	};

	FORCEINLINE void CheckCandidate(const SieveRange& R, num64 p)
	{
		if ((CandidatesDataMask[Mod385(p + 1)] & R.mask) == 0)
		{
			CheckPair128NoInline(R.M0 * p, R.sumM0 * (p + 1));
		}
	}

	// A prime index (of g_q) at most the first one with T(q, 1) <= delta (numQ if there is none): T(q, 1) = round(2^26 log(1 + 1/q)) and
	// log(1 + 1/q) >= 1 / (q + 1/2), so T(q, 1) <= delta needs q >= 2^26 / (delta + 1/2) - 1/2. g_firstIdx[h]: the first index with
	// g_q[index] >= 2 h. (A binary search over the T(q, 1) was 5% of k9.)
	FORCEINLINE unsigned int FirstIndexT1AtMost(const int delta, const unsigned int numQ)
	{
		const double x = static_cast<double>(FX) / (static_cast<double>(delta) + 0.5) - 0.5 - 1e-3;
		if (x >= 65536.0)
		{
			return numQ;
		}
		const unsigned int idx = (x > 0.0) ? g_firstIdx[static_cast<unsigned int>(x) >> 1] : 0U;
		return (idx < numQ) ? idx : numQ;
	}

	// Exact check of the sieve survivor p (prime) with the sieve sum S: the same result as CheckCandidate. The sum is exactly
	// T2(v_2(N)) + the sum of T(q, v_q(N)) over the odd primes q <= Q (the first numQ primes of g_q) that divide N = A * p + B, so the
	// small factors are found without trial division by all of them: while delta (the part of S not found yet) is > 0, every prime
	// left has T(q, 1) <= T(q, e) <= delta, the next one can't be below the first prime with T(q, 1) <= delta. N without its factors
	// <= Q goes to CheckCofactor. (Sums that don't fit are checked by CheckCandidate: g_RangeSieveStats[4], never seen.)
	NOINLINE void CheckSurvivor(const SieveRange& R, const num64 p, const int S, const unsigned int numQ, const CofactorBand* band)
	{
		if ((CandidatesDataMask[Mod385(p + 1)] & R.mask) != 0)
		{
			return;
		}

		const num128 n1 = R.M0 * p;
		num128 t = R.sumM0 * (p + 1);
		num128 n = t - n1;

		// powers of 2 (as in InitialCheck128)
		unsigned long v;
		if (LowWord(n))
		{
			_BitScanForward64(&v, LowWord(n));
			n >>= v;
		}
		else
		{
			_BitScanForward64(&v, HighWord(n));
			n = HighWord(n) >> v;
			v += 64;
		}
		if (v > 0)
		{
			t *= PowersOf2_128DivisibilityData[v].first;
			if (t > PowersOf2_128DivisibilityData[v].second)
			{
				return;
			}
		}
		if (n >= t)
		{
			return;
		}

		int delta = S - g_T2[v];
		unsigned int qi = (delta > 0) ? FirstIndexT1AtMost(delta, numQ) : 0;
		while (delta > 0)
		{
			if (qi >= numQ)
			{
				break;
			}

			// q = g_q[qi] (PrimeInverses128 has the same index: 0 is 3); the tests are exact for n < 2^100 (see InitialCheck128)
			const num128 inv = PrimeInverses128[qi];
			num128 q = n * inv;
			if (q <= n)
			{
				const InverseData128* data = PowersOfP_128DivisibilityData[qi];
				int e = 1;
				for (;;)
				{
					n = q;
					q *= inv;
					if (HighWord(q) > HighWord(n))
					{
						break;
					}
					++data;
					++e;
				}

				// sigma(q^e) must divide t
				if (data->shift)
				{
					if (LowWord(t) & data->shift_bits)
					{
						return;
					}
					t >>= data->shift;
				}
				t *= data->inverse;
				if (t > data->max_value)
				{
					return;
				}
				if ((n >= t) && (n != 1))
				{
					return;
				}
				delta -= T(qi, e);
				++qi;
				if (delta > 0)
				{
					// (only after a factor: the bound changes with delta)
					const unsigned int first = FirstIndexT1AtMost(delta, numQ);
					if (first > qi)
					{
						qi = first;
					}
				}
				continue;
			}
			++qi;
		}

		if (delta != 0)
		{
			g_RangeSieveStats[4] += 1;
			CheckCandidate(R, p);
			return;
		}

		CheckCofactor(n1, t, n, numQ, band, p, R.sumM0 * (p + 1));
	}

	// DivStep: divide by the layout step with a compile-time divisor (a runtime divisor emits a hardware division; the setup is a
	// significant part of the time of the short ranges). The quotient is identical for both layouts.
	FORCEINLINE num64 DivStepConst(const num64 a, const unsigned int is210)
	{
		return is210 ? (a / 210) : (a / 30);
	}

	// Registers the modulus e for the layout s7 (cls: the constants of the rows)
	template <unsigned int SEG> FORCEINLINE void AddModulusLayout(SieveState<SEG>& st, int (&cls)[8], const ModRoot& e, const num64 P0, const unsigned int s7)
	{
		enum : unsigned { SEG_STRIDE = SieveState<SEG>::SEG_STRIDE };
		const unsigned int* w = W210[s7];
		const num64 m = e.m;
		const num64 r = e.r;
		const unsigned int q = e.q;
		const int inc = e.inc;

		if ((q == 3) || (q == 5) || ((q == 7) && s7))
		{
			if (q == 7)
			{
				// (210-wheel) only the sub-sieve p == r (mod 7) has hits of 7
				if ((r % 7) != s7)
				{
					return;
				}
				if (e.k == 1)
				{
					for (unsigned int c = 0; c < 8; ++c)
					{
						cls[c] += inc;
					}
					return;
				}
			}

			// q | step: p = P0 + step j + w[c] == r (mod q^k)  <=>  (step / q) j == (r - P0 - w[c]) / q (mod q^(k-1))
			const num64 md = m / q;
			const num64 inv = (q == 7) ? g_inv7pow[e.k] : g_inv35pow[(q == 5) ? 1 : 0][s7 ? 1 : 0][e.k];
			for (unsigned int c = 0; c < 8; ++c)
			{
				num64 t = e.P0modm + w[c];
				while (t >= m)
				{
					t -= m;
				}
				const num64 rhs = (r >= t) ? (r - t) : (r + m - t);
				if (rhs % q)
				{
					continue;
				}
				st.rows[c].Add(MulMod64(rhs / q, inv, md), md, inc);
			}
			return;
		}

		if (m <= M_SMALL)
		{
			// first position of row c: (r - P0 - w[c]) * step^-1 mod m
			const RowMod* rm = e.rm;
			const num64 d = (r >= e.P0modm) ? (r - e.P0modm) : (r + m - e.P0modm);
			const num64 jb = FastMod(d * (s7 ? rm->inv210 : rm->inv30), m, rm->R);
			const unsigned short* off = s7 ? rm->off210[s7 - 1] : rm->off;
			for (unsigned int c = 0; c < 8; ++c)
			{
				st.rows[c].Add((jb >= off[c]) ? (jb - off[c]) : (jb + m - off[c]), m, inc);
			}
			return;
		}

		// wheel-pattern stepping of M = m (30-wheel) or 7 m (210-wheel): the first p >= P0 with p == r (mod m) (and p == s7 (mod 7)),
		// then the first one coprime to 30
		num64 x = r + m - e.P0modm;
		if (x >= m)
		{
			x -= m;
		}
		x += P0;
		num64 M = m;
		if (s7)
		{
			x += ((s7 + 7 - static_cast<unsigned int>(x % 7)) * INV7[m % 7] % 7) * m;
			M = 7 * m;
		}
		const unsigned int u = static_cast<unsigned int>(CLS30[M % 30]);
		const unsigned int s = static_cast<unsigned int>(x % 30);
		x += T0[u][s] * M;
		unsigned int c = T0C[u][s];
		const num64 j = DivStepConst(x - P0 - w[c], s7);
		if (m < WHEEL_MOD_MAX)
		{
			// (16-bit steps: (6 M + 209) / step < 2^16)
			WheelMod wm;
			wm.j = static_cast<unsigned int>(j);
			for (unsigned int i = 0; i < 8; ++i)
			{
				const unsigned int cn = CN[u][c];
				wm.row[i] = static_cast<unsigned short>(c * SEG_STRIDE);
				wm.step[i] = static_cast<unsigned short>(DivStepConst(DK[u][c] * M + w[c] - w[cn], s7));
				c = cn;
			}
			wm.inc = inc;
			wm.k = 0;
			st.wheel.push_back(wm);
		}
		else
		{
			BigWheelMod bm;
			bm.j = j;
			for (unsigned int i = 0; i < 8; ++i)
			{
				const unsigned int cn = CN[u][c];
				bm.row[i] = c * SEG_STRIDE;
				bm.step[i] = DivStepConst(DK[u][c] * M + w[c] - w[cn], s7);
				c = cn;
			}
			bm.inc = inc;
			bm.k = 0;
			st.big.push_back(bm);
		}
	}

	// A range, set up for the layouts
	struct RangeSetup
	{
		const SieveRange* R;
		const Tier* tier;
		num64 p_lo, p_hi, P0;
		unsigned int numQ;
		int base;      // constant part of every sum
		int clsAdd[8]; // first powers of 3 and 5 (W210[s7][c] == W30[c] (mod 30): the same in all layouts)
		num64 numSurvivors, numChecked;
		num64 checkCycles; // (ReadCycleCounter) spent on the survivors
		const CofactorBand* band; // band sieve of the range, or nullptr
	};

	// Sieves the range in the layout s7 (0: the 30-wheel, 1..6: the sub-sieve p == s7 (mod 7) of the 210-wheel) and checks the
	// survivors
	template <unsigned int SEG> void SieveLayout(SieveState<SEG>& st, RangeSetup& rs, const unsigned int s7)
	{
		enum : unsigned { SEG_STRIDE = SieveState<SEG>::SEG_STRIDE };
		const SieveRange& R = *rs.R;
		const Tier& tier = *rs.tier;
		const unsigned int* w = W210[s7];
		const num64 step = s7 ? 210 : 30;
		const num64 P0 = rs.P0;
		const num64 p_lo = rs.p_lo;
		const num64 p_hi = rs.p_hi;
		const unsigned int numQ = rs.numQ;

		for (unsigned int c = 0; c < 8; ++c)
		{
			st.rows[c].count = 0;
		}
		st.wheel.clear();
		st.big.clear();
		int cls[8];
		for (unsigned int c = 0; c < 8; ++c)
		{
			cls[c] = rs.base + rs.clsAdd[c];
		}
		for (unsigned int i = 0; i < 8 * PRE2_PERIOD; ++i)
		{
			st.pre2[i] = 0;
		}

		// powers of 2: p = P0 + step j + w[c] == r (mod 2^k)  <=>  (step / 2) j == (r - P0 - w[c]) / 2 (mod 2^(k-1))
		const num64 invHalf = s7 ? g_inv105 : g_inv15;
		for (const TwoRoot& e : st.two)
		{
			const num64 m = e.m;
			const num64 stride = m >> 1;
			for (unsigned int c = 0; c < 8; ++c)
			{
				const num64 j0 = ((((e.r - P0 - w[c]) & (m - 1)) >> 1) * invHalf) & (stride - 1);
				if (stride <= PRE2_PERIOD)
				{
					int* pat = st.pre2 + c * PRE2_PERIOD;
					for (num64 j = j0; j < PRE2_PERIOD; j += stride)
					{
						pat[j] += e.inc;
					}
				}
				else
				{
					st.rows[c].Add(j0, stride, e.inc);
				}
			}
		}

		for (const ModRoot& e : st.mods)
		{
			AddModulusLayout(st, cls, e, P0, s7);
		}

		// the constants, folded into the 2-adic pattern
		for (unsigned int c = 0; c < 8; ++c)
		{
			const int add = cls[c];
			int* pat = st.pre2 + c * PRE2_PERIOD;
			for (unsigned int j = 0; j < PRE2_PERIOD; ++j)
			{
				pat[j] += add;
			}
		}

		// ---- segments ----
		size_t sp = 0;
		for (num64 segStart = P0; segStart <= p_hi; segStart += step * SEG)
		{
			const num64 remaining = (p_hi - segStart) / step + 1;
			const unsigned int segLen = (remaining < SEG) ? static_cast<unsigned int>(remaining) : static_cast<unsigned int>(SEG);
			const unsigned int scanLen = (segLen + 31) & ~31U;

			// (the rows are 0 here; the scan adds the 2-adic pattern, which also contains the constant terms)

			// per-row moduli, row by row (the row stays in L1 cache)
			for (unsigned int c = 0; c < 8; ++c)
			{
				int* row = st.S + c * SEG_STRIDE;
				RowList& L = st.rows[c];
				const size_t cnt = L.count;
				num64* next = L.next;
				const num64* stride = L.stride;
				const int* inc = L.inc;
				for (size_t i = 0; i < cnt; ++i)
				{
					num64 j = next[i];
					if (j < segLen)
					{
						const num64 s = stride[i];
						const int v = inc[i];
						const num64 s4 = s * 4;
						while (j + s * 3 < segLen)
						{
							row[j] += v;
							row[j + s] += v;
							row[j + s * 2] += v;
							row[j + s * 3] += v;
							j += s4;
						}
						while (j < segLen)
						{
							row[j] += v;
							j += s;
						}
					}
					next[i] = j - segLen;
				}
			}

			// wheel-pattern moduli
			{
				WheelMod* const wm = st.wheel.data();
				const size_t cnt = st.wheel.size();
				int* const Sbase = st.S;
				const unsigned int sl = segLen;
				for (size_t i = 0; i < cnt; ++i)
				{
					WheelMod& wh = wm[i];
					unsigned int j = wh.j;
					if (j < sl)
					{
						unsigned int k = wh.k;
						const int v = wh.inc;
						for (;;)
						{
							Sbase[wh.row[k] + j] += v;
							j += wh.step[k];
							if (j >= sl)
							{
								k = (k + 1) & 7;
								break;
							}
							const unsigned int k1 = (k + 1) & 7;
							Sbase[wh.row[k1] + j] += v;
							j += wh.step[k1];
							k = (k + 2) & 7;
							if (j >= sl)
							{
								break;
							}
						}
						wh.k = k;
					}
					wh.j = j - sl;
				}

				BigWheelMod* const bm = st.big.data();
				const size_t numBig = st.big.size();
				for (size_t i = 0; i < numBig; ++i)
				{
					BigWheelMod& b = bm[i];
					num64 j = b.j;
					if (j < segLen)
					{
						unsigned int k = b.k;
						const int v = b.inc;
						do
						{
							Sbase[b.row[k] + j] += v;
							j += b.step[k];
							k = (k + 1) & 7;
						} while (j < segLen);
						b.k = k;
					}
					b.j = j - segLen;
				}
			}

			// sparse hits (of this layout)
			const num64 segEnd = segStart + step * segLen;
			while ((sp < st.sparse.size()) && (st.sparse[sp].p < segEnd))
			{
				const num64 p = st.sparse[sp].p;
				if ((s7 == 0) || ((p % 7) == s7))
				{
					const unsigned int c = static_cast<unsigned int>(CLS30[p % 30]);
					st.S[c * SEG_STRIDE + (p - segStart - w[c]) / step] += st.sparse[sp].inc;
				}
				++sp;
			}

#ifdef RANGE_SIEVE_VERIFY
			// debug: compare every sieved sum with trial division
			for (PrimeIterator it(segStart); it.Get() < segEnd; ++it)
			{
				const num64 p = it.Get();
				if ((p < 7) || (p < p_lo) || (p > p_hi) || (s7 && ((p % 7) != s7)))
				{
					continue;
				}
				const unsigned int c = static_cast<unsigned int>(CLS30[p % 30]);
				const num64 j = (p - segStart - w[c]) / step;
				++g_RangeSieveVerifyCount;
				if (st.S[c * SEG_STRIDE + j] + st.pre2[c * PRE2_PERIOD + (j & (PRE2_PERIOD - 1))] != DirectSum(R.A * p + R.B, numQ))
				{
					++g_RangeSieveVerifyErrors;
				}
			}
#endif

			// window for this segment: S(p) must be in [log(T/N) - log(rho), log(T/N)]
			const num64 lo_p = (segStart > p_lo) ? segStart : p_lo;
			const num64 hi_p = ((segEnd - 1) < p_hi) ? (segEnd - 1) : p_hi;
			int lo_fx = 1;
			int hi_fx = 0;
			if (lo_p <= hi_p)
			{
				const num128 Nlo = R.A * lo_p + R.B;
				const num128 Nhi = R.A * hi_p + R.B;
				const double tmin = Num128ToDouble(R.B * (lo_p + 1)) / Num128ToDouble(Nlo);
				const double tmax = Num128ToDouble(R.B * (hi_p + 1)) / Num128ToDouble(Nhi);
				unsigned int L = 0;
				{
					num128 t = Nhi;
					while (t > 1)
					{
						t >>= 1;
						++L;
					}
				}
				const double rho = tier.rho[(L + 1 < 100) ? (L + 1) : 99];
				lo_fx = static_cast<int>(floor((log(tmin) - log(rho)) * FX)) - MARGIN;
				hi_fx = static_cast<int>(ceil(log(tmax) * FX)) + MARGIN;
			}

			// scan for positions inside the window (rare)
			for (unsigned int c = 0; c < 8; ++c)
			{
				int* row = st.S + c * SEG_STRIDE;
				const unsigned int numInWindow = g_scanRow(row, st.pre2 + c * PRE2_PERIOD, scanLen, lo_fx, hi_fx, st.cand, st.candVal);
				const num64 c0 = numInWindow ? ReadCycleCounter() : 0;
				for (unsigned int i = 0; i < numInWindow; ++i)
				{
					const unsigned int t = st.cand[i];
					const int v = st.candVal[i];
					const num64 p = segStart + step * t + w[c];
					if ((lo_p <= p) && (p <= hi_p))
					{
						++rs.numSurvivors;
						if (IsPrime(p))
						{
							++rs.numChecked;
#ifdef RANGE_SIEVE_CHECK_COMPARE
							const unsigned int f0 = GetNumFoundPairsInThisThread();
							CheckCandidate(R, p);
							const unsigned int f1 = GetNumFoundPairsInThisThread();
							CheckSurvivor(R, p, v, numQ, rs.band);
							const unsigned int f2 = GetNumFoundPairsInThisThread();
							if ((f1 - f0) != (f2 - f1))
							{
								g_RangeSieveStats[5] += 1;
								std::cerr << "CheckSurvivor differs for p = " << p << ", M0 = " << R.M0 << " (old " << (f1 - f0) << ", new " << (f2 - f1) << ")" << std::endl;
							}
#else
							CheckSurvivor(R, p, v, numQ, rs.band);
#endif
						}
					}
				}
				if (numInWindow)
				{
					rs.checkCycles += ReadCycleCounter() - c0;
				}
			}
		}
	}
}

static unsigned int g_l1DataCache = 0;

void RangeSieveInit()
{
	if (g_initialized)
	{
		return;
	}

	{
		const int detected = DetectScanLevel();
		const int level = ((g_RangeSieveScanLevel >= 0) && (g_RangeSieveScanLevel < detected)) ? g_RangeSieveScanLevel : detected;
#if AMICABLE_X64
		g_scanRow = (level == 2) ? ScanRowAVX512 : ((level == 1) ? ScanRowAVX2 : ScanRowSSE2);
#elif AMICABLE_NEON
		g_scanRow = (level == 1) ? ScanRowNEON : ScanRowSSE2;
#elif AMICABLE_RVV
		g_rvv = (level == 1);
		g_scanRow = g_rvv ? ScanRowRVV : ScanRowSSE2;
#else
		g_scanRow = ScanRowSSE2;
#endif
		g_RangeSieveScanLevel = level;
		CheckCofactorInit(level);
	}

	// Rows of 8192 entries (32 KB) are the fastest with an L1 data cache of 48 KB (Zen 5: 6144 entries are 2.5% slower); with
	// 32 KB of cache the smaller rows are faster (SpacemiT X60: by 6.5%)
	g_l1DataCache = L1DataCacheSize();
	if ((g_RangeSieveRow != SEG_SMALL) && (g_RangeSieveRow != SEG_LARGE))
	{
		g_RangeSieveRow = (g_l1DataCache && (g_l1DataCache <= 32768)) ? SEG_SMALL : SEG_LARGE;
	}

	for (int i = 0; i < 30; ++i)
	{
		CLS30[i] = -1;
	}
	for (unsigned int c = 0; c < 8; ++c)
	{
		CLS30[W30[c]] = static_cast<signed char>(c);
	}

	// 210-wheel: W210[s7][c] = W30[c] + 30 tau == s7 (mod 7) (30^-1 == 4 (mod 7))
	for (unsigned int s7 = 0; s7 < 7; ++s7)
	{
		for (unsigned int c = 0; c < 8; ++c)
		{
			W210[s7][c] = s7 ? (W30[c] + 30 * (((s7 + 7 - W30[c] % 7) * 4) % 7)) : W30[c];
		}
	}
	{
		const unsigned int qs[2] = { 3, 5 };
		const num64 steps[2] = { 30, 210 };
		for (unsigned int qi = 0; qi < 2; ++qi)
		{
			for (unsigned int li = 0; li < 2; ++li)
			{
				num64 md = 1;
				for (unsigned int k = 0; k < 48; ++k)
				{
					g_inv35pow[qi][li][k] = 0;
				}
				for (unsigned int k = 2; k < 48; ++k)
				{
					if (md > num64(-1) / 8 / qs[qi])
					{
						break;
					}
					md *= qs[qi];
					g_inv35pow[qi][li][k] = InvMod64((steps[li] / qs[qi]) % md, md);
				}
			}
		}
		num64 md = 1;
		for (unsigned int k = 0; k < 24; ++k)
		{
			g_inv7pow[k] = 0;
		}
		for (unsigned int k = 2; k < 24; ++k)
		{
			md *= 7;
			g_inv7pow[k] = InvMod64(30 % md, md);
		}
		g_inv105 = 105;
		for (int i = 0; i < 6; ++i)
		{
			g_inv105 *= 2 - 105 * g_inv105;
		}
	}

	for (unsigned int u = 0; u < 8; ++u)
	{
		const unsigned int w = W30[u];
		for (unsigned int c = 0; c < 8; ++c)
		{
			unsigned int dk = 1;
			while (CLS30[(W30[c] + dk * w) % 30] < 0)
			{
				++dk;
			}
			const unsigned int cn = static_cast<unsigned int>(CLS30[(W30[c] + dk * w) % 30]);
			DK[u][c] = static_cast<unsigned char>(dk);
			CN[u][c] = static_cast<unsigned char>(cn);
			E30[u][c] = static_cast<unsigned char>((dk * w + W30[c] - W30[cn]) / 30);
		}
		for (unsigned int s = 0; s < 30; ++s)
		{
			unsigned int t = 0;
			while (CLS30[(s + t * w) % 30] < 0)
			{
				++t;
			}
			T0[u][s] = static_cast<unsigned char>(t);
			T0C[u][s] = static_cast<unsigned char>(CLS30[(s + t * w) % 30]);
		}
	}

	g_q.clear();
	for (PrimeIterator it(3); it.Get() <= MAX_Q; ++it)
	{
		g_q.push_back(static_cast<unsigned int>(it.Get()));
	}

	const size_t n = g_q.size();
	g_c64.resize(n);
	g_c64sq.resize(n);
	g_R.resize(n);
	g_Rsq.resize(n);
	for (unsigned int e = 0; e <= T_MAX_E; ++e)
	{
		g_T[e].resize(n);
	}
	for (size_t i = 0; i < n; ++i)
	{
		const num64 q = g_q[i];
		const num64 q2 = q * q;
		g_c64[i] = (num64(-1) % q + 1) % q;
		g_c64sq[i] = (num64(-1) % q2 + 1) % q2;
		g_R[i] = num64(-1) / q;
		g_Rsq[i] = num64(-1) / q2;
		for (unsigned int e = 0; e <= T_MAX_E; ++e)
		{
			g_T[e][i] = FixedPoint(LogSigmaRatio(static_cast<double>(q), static_cast<int>(e)));
		}
	}
	for (int v = 0; v < 128; ++v)
	{
		g_T2[v] = FixedPoint(LogSigmaRatio(2.0, v));
	}

	g_inv15 = 15;
	for (int i = 0; i < 6; ++i)
	{
		g_inv15 *= 2 - 15 * g_inv15;
	}

	// FirstIndexT1AtMost
	{
		unsigned int qi = 0;
		for (unsigned int h = 0; h < 32768; ++h)
		{
			while ((qi < n) && (g_q[qi] < 2 * h))
			{
				++qi;
			}
			g_firstIdx[h] = static_cast<unsigned short>(qi);
		}
	}

	// Montgomery tables of BatchInverse (padding: q = 3)
	for (unsigned int i = 0; i < MAX_TIER_PRIMES; ++i)
	{
		const unsigned int q = ((i < n) && (g_q[i] < 32768)) ? g_q[i] : 3;
		unsigned int qinv = q;
		for (int j = 0; j < 4; ++j)
		{
			qinv *= 2 - q * qinv;
		}
		g_mq[i] = static_cast<uint16_t>(q);
		g_mqn[i] = static_cast<uint16_t>(0U - qinv);
		g_mone[i] = static_cast<uint16_t>(65536U % q);
		g_mr2[i] = static_cast<uint16_t>((num64(1) << 32) % q);
		g_mexp[i] = static_cast<uint16_t>(q - 2);
	}
	for (unsigned int g = 0; g < MAX_TIER_PRIMES / MONT_GROUP; ++g)
	{
		unsigned int e = 0;
		for (unsigned int i = g * MONT_GROUP; i < (g + 1) * MONT_GROUP; ++i)
		{
			e |= g_mexp[i];
		}
		unsigned int top = 0;
		while ((e >> top) > 1)
		{
			++top;
		}
		g_mtop[g] = static_cast<unsigned char>(top);
	}

	// moduli of the rows
	g_rowMod.clear();
	g_rowModIdx.assign(n, -1);
	for (size_t i = 0; (i < n) && (g_q[i] <= M_SMALL); ++i)
	{
		const unsigned int q = g_q[i];
		if ((q == 3) || (q == 5))
		{
			continue;
		}
		g_rowModIdx[i] = static_cast<int>(g_rowMod.size());
		for (num64 m = q; m <= M_SMALL; m *= q)
		{
			RowMod rm;
			rm.R = num64(-1) / m;
			rm.m = static_cast<unsigned int>(m);
			rm.inv30 = static_cast<unsigned int>(InvMod32(30 % m, m));
			for (unsigned int c = 0; c < 8; ++c)
			{
				rm.off[c] = static_cast<unsigned short>((W30[c] * rm.inv30) % m);
			}
			rm.inv210 = 0;
			for (unsigned int s7 = 1; s7 < 7; ++s7)
			{
				for (unsigned int c = 0; c < 8; ++c)
				{
					rm.off210[s7 - 1][c] = 0;
				}
			}
			if (q != 7)
			{
				rm.inv210 = static_cast<unsigned int>(InvMod32(210 % m, m));
				for (unsigned int s7 = 1; s7 < 7; ++s7)
				{
					for (unsigned int c = 0; c < 8; ++c)
					{
						rm.off210[s7 - 1][c] = static_cast<unsigned short>((W210[s7][c] * rm.inv210) % m);
					}
				}
			}
			g_rowMod.push_back(rm);
		}
	}
	if (g_rowMod.size() + 128 > ROW_CAP)
	{
		std::cerr << "RangeSieveInit: ROW_CAP is too small" << std::endl;
		abort();
	}

	const unsigned int tierQ[NUM_TIERS] = { 1021, 2039, 4093, 8191, 16381, 32749 };
	for (unsigned int t = 0; t < NUM_TIERS; ++t)
	{
		Tier& tier = g_tiers[t];
		tier.Q = tierQ[t];
		tier.numPrimes = 0;
		while ((tier.numPrimes < n) && (g_q[tier.numPrimes] <= tier.Q))
		{
			++tier.numPrimes;
		}
		for (unsigned int k = 0; k < 100; ++k)
		{
			double best = 1.0;
			if (k > 0)
			{
				NumberAndSum cur;
				cur.N = 1;
				cur.S = 1;
				MaxSumRatio(PrimeIterator(tier.Q), num64(-1), num128(1) << k, cur, best);
			}
			tier.rho[k] = best * (1.0 + 1e-12);
		}
		// (BatchInverse: 16-bit Montgomery lanes, q < 2^15)
		if ((((tier.numPrimes + MONT_GROUP - 1) & ~(MONT_GROUP - 1)) > MAX_TIER_PRIMES) || (g_q[tier.numPrimes - 1] >= 32768))
		{
			std::cerr << "RangeSieveInit: tier " << t << " has too many or too large primes for BatchInverse" << std::endl;
			abort();
		}
	}

	// MODEL TIER: hits per number of each tier: H(t) = sum 1/(q-1) over the odd sieving primes q <= Q(t), a proxy for the number of
	// sieve hits of a position at that depth. It is computed here, after g_q and the tier table are built, on every platform: the
	// published v1.0.0 of this change had the block inside the AMICABLE_NEON branch before g_q was filled (it could not compile there
	// and never ran in the x64 builds), so the online model was inert.
	{
		double h = 0.0;
		unsigned int qi = 0;
		for (unsigned int t = 0; t < NUM_TIERS; ++t)
		{
			while ((qi < n) && (g_q[qi] <= g_tiers[t].Q))
			{
				h += 1.0 / (static_cast<double>(g_q[qi]) - 1.0);
				++qi;
			}
			g_tierHits[t] = h;
			g_tierSieveCost[t] = (0.07148 * h) + (4.876e-5 * static_cast<double>(g_tiers[t].numPrimes)) + 0.01055;
		}
	}

	g_initialized = true;
}

num64 RangeSieveCountPrimes(num64 lo, num64 hi)
{
	if (hi < lo)
	{
		return 0;
	}

	num64 count = 0;
	// ("small" is a macro in the Windows headers)
	const num64 smallPrimes[4] = { 2, 3, 5, 7 };
	for (unsigned int i = 0; i < 4; ++i)
	{
		if ((lo <= smallPrimes[i]) && (smallPrimes[i] <= hi))
		{
			++count;
		}
	}
	if (hi < 11)
	{
		return count;
	}
	if (lo < 11)
	{
		lo = 11;
	}

	while (bitOffset[lo % PrimeTableParameters::Modulo] >= PrimeTableParameters::NumOffsets)
	{
		++lo;
	}
	while (bitOffset[hi % PrimeTableParameters::Modulo] >= PrimeTableParameters::NumOffsets)
	{
		--hi;
	}
	if (hi < lo)
	{
		return count;
	}

	const num64 b0 = (lo / PrimeTableParameters::Modulo) * PrimeTableParameters::NumOffsets + bitOffset[lo % PrimeTableParameters::Modulo];
	const num64 b1 = (hi / PrimeTableParameters::Modulo) * PrimeTableParameters::NumOffsets + bitOffset[hi % PrimeTableParameters::Modulo];
	const num64* words = reinterpret_cast<const num64*>(MainPrimeTable);
	const num64 w0 = b0 / 64;
	const num64 w1 = b1 / 64;
	if (w0 == w1)
	{
		return count + PopCount64((words[w0] >> (b0 % 64)) & (num64(-1) >> (63 - (b1 - b0))));
	}
	count += PopCount64(words[w0] >> (b0 % 64));
	for (num64 w = w0 + 1; w < w1; ++w)
	{
		count += PopCount64(words[w]);
	}
	count += PopCount64(words[w1] & (num64(-1) >> (63 - (b1 % 64))));
	return count;
}

namespace
{
	// (SieveLayout for the row size of the state)
	FORCEINLINE void SieveLayoutRows(SieveStateBase& st, RangeSetup& rs, const unsigned int s7)
	{
		if (st.seg == SEG_SMALL)
		{
			SieveLayout(static_cast<SieveState<SEG_SMALL>&>(st), rs, s7);
		}
		else
		{
			SieveLayout(static_cast<SieveState<SEG_LARGE>&>(st), rs, s7);
		}
	}
}

void SearchRangeSieve(const RangeData& r, num64 p_lo, num64 p_hi, unsigned int is_over_abundant_mask, num64 num_primes, int tierHint)
{
	num64 primes[MaxPrimeFactors];
	unsigned int exponents[MaxPrimeFactors];
	const unsigned int n = static_cast<unsigned int>(r.last_factor_index + 1);
	for (unsigned int i = 0; i < n; ++i)
	{
		primes[i] = r.factors[i].p.Get();
		exponents[i] = r.factors[i].k;
	}
	SearchRangeSieve(r.value, r.sum, primes, exponents, n, p_lo, p_hi, is_over_abundant_mask, num_primes, tierHint);
}

void SearchRangeSieve(num128 M0, num128 sumM0, const num64* M0_primes, const unsigned int* M0_exponents, unsigned int M0_num_factors, num64 p_lo, num64 p_hi, unsigned int is_over_abundant_mask, num64 num_primes, int tierHint)
{
	(void)M0_exponents;
	t_lastTier = -1;

	if (p_hi < p_lo)
	{
		return;
	}

	if (!t_state)
	{
		if (g_RangeSieveRow == SEG_SMALL)
		{
			t_state = new SieveState<SEG_SMALL>();
			t_state->seg = SEG_SMALL;
		}
		else
		{
			t_state = new SieveState<SEG_LARGE>();
			t_state->seg = SEG_LARGE;
		}
	}
	SieveStateBase& st = *t_state;
	const auto startTime = std::chrono::steady_clock::now();

	SieveRange R;
	R.M0 = M0;
	R.sumM0 = sumM0;
	R.A = sumM0 - M0;
	R.B = sumM0;
	R.mask = is_over_abundant_mask;

	// Primes below 7 are not in the wheel
	const num64 wheelPrimes[3] = { 2, 3, 5 };
	for (const num64 p : wheelPrimes)
	{
		if ((p_lo <= p) && (p <= p_hi))
		{
			CheckCandidate(R, p);
		}
	}

	// N(p) = A * p + B = g * (A1 * p + B1), gcd(A1, B1) = 1
	num128 g;
	{
		num128 a = R.A;
		num128 b = R.B;
		while (b != 0)
		{
			const num128 t = a % b;
			a = b;
			b = t;
		}
		g = a;
	}
	const num128 A1 = R.A / g;
	const num128 B1 = R.B / g;

	// The window height W above the known part K of N (as in the GPU version): K = the prime powers of g, times 2 if A1 * p + B1 is
	// always even. sigma(N) / N >= sigma(K) / K, and T / N grows with p: if log(T / N) at p_hi is below log(sigma(K) / K), no p of
	// the range gives an amicable number. With a large W the survivors hardly depend on the sieve depth (a smaller Q is faster).
	// exponents of the odd prime factors of M0 in g
	int gExp[MaxPrimeFactors];
	for (unsigned int i = 0; i < M0_num_factors; ++i)
	{
		const num64 q = M0_primes[i];
		gExp[i] = 0;
		if (q & 1)
		{
			// x / q exactly if q | x (x * q^-1 mod 2^128 <= x), see InitialCheck128
			num128 qinv = q;
			for (int k = 0; k < 7; ++k)
			{
				qinv *= num128(2) - qinv * q;
			}
			num128 x = g;
			for (;;)
			{
				const num128 y = x * qinv;
				if ((y > x) || (y * q != x))
				{
					break;
				}
				x = y;
				++gExp[i];
			}
		}
	}

	unsigned int wClass;
	double logHi;
	double logK2;
	unsigned int v2K;
	{
		// (on the 128-bit number, as below: a shift of the low word alone by 64 or more would be undefined if g were a multiple of 2^64)
		unsigned int v2g = 0;
		for (num128 x = g; (LowWord(x) & 1) == 0; x >>= 1)
		{
			++v2g;
		}
		v2K = v2g + (((LowWord(A1) & 1) && (LowWord(B1) & 1)) ? 1 : 0);
		logK2 = LogSigmaRatio(2.0, static_cast<int>(v2K));
		double logK = logK2;
		for (unsigned int i = 0; i < M0_num_factors; ++i)
		{
			logK += LogSigmaRatio(static_cast<double>(M0_primes[i]), gExp[i]);
		}
		logHi = log(Num128ToDouble(R.B * (p_hi + 1))) - log(Num128ToDouble(R.A * p_hi + R.B));
		const double W = logHi - logK;
		if (g_testW)
		{
			*g_testW = W;
			return;
		}
		if (W < W_SKIP)
		{
			g_RangeSieveStats[6] += 1;
			return;
		}
		const double wb[NUM_W_CLASSES - 1] = { 1e-4, 1e-3, 1e-2, 0.03, 0.1, 0.3, 1.0 };
		wClass = 0;
		while ((wClass < NUM_W_CLASSES - 1) && (W >= wb[wClass]))
		{
			++wClass;
		}
	}

	// Sieve depth: fewer primes for short ranges (cheaper setup), more for long ranges (fewer exact checks), at most
	// g_RangeSieveMaxTierByW[wClass]
	// MODEL TIER: the first chunk of a range starts at a tier predicted from the window height W and the range length.
	// Wide windows (classes 5..7) can start shallower than the reference's tier 5 (the study's initial rule: tier 0/1/2).
	// Narrow windows (classes 0..4, W < 0.1) keep the reference's deep start: the W-class cap g_RangeSieveMaxTierByW is the depth
	// that was measured to pay off there, and starting shallower made these ranges 30-40% slower (found on the range
	// /from 2*5*11*53*61*509*18773 /to 2*5*11*53*61*509*18869, where the narrow classes dominate: 0.11e9 numbers started at
	// tier 4 and 17.6e9 at tier 2, against 5/4/3 for the reference).
	unsigned int tierIndex;
	const unsigned int maxTierByW = static_cast<unsigned int>(g_RangeSieveMaxTierByW[wClass]);
	if (wClass <= 4)
	{
		// Narrow classes: the study's tier 1 for medium ranges (where the need for many survivors checks is still moderate),
		// the reference's W-class cap for long ranges (the cap is the depth measured to pay off there; starting them shallower
		// made the range 2*5*11*53*61*509*18773..18869 30-40% slower), tier 0 for short ranges.
		tierIndex = (num_primes < TIER0_MAX_PRIMES) ? 0U : ((num_primes < TIER1_MAX_PRIMES) ? 1U : maxTierByW);
	}
	else
	{
		tierIndex = (num_primes < TIER0_MAX_PRIMES) ? 0U : ((num_primes < TIER1_MAX_PRIMES) ? 1U : 2U);
	}
	if (tierIndex > maxTierByW)
	{
		tierIndex = maxTierByW;
	}
	if (tierHint >= 0)
	{
		tierIndex = (tierHint < static_cast<int>(NUM_TIERS)) ? static_cast<unsigned int>(tierHint) : (NUM_TIERS - 1);
	}
	if ((g_RangeSieveTierOverride >= 0) && (g_RangeSieveTierOverride < static_cast<int>(NUM_TIERS)))
	{
		tierIndex = static_cast<unsigned int>(g_RangeSieveTierOverride);
	}
	const Tier& tier = g_tiers[tierIndex];

	// (a multiple of 210 for both layouts)
	const num64 P0 = (p_lo / 210) * 210;
	const num64 span = p_hi - P0 + 1;
	const num128 Nmax1 = A1 * p_hi + B1;

	st.sparse.clear();
	st.mods.clear();
	st.two.clear();

	RangeSetup rs;
	rs.R = &R;
	rs.tier = &tier;
	rs.p_lo = p_lo;
	rs.p_hi = p_hi;
	rs.P0 = P0;
	rs.numQ = tier.numPrimes;
	rs.numSurvivors = 0;
	rs.numChecked = 0;
	rs.checkCycles = 0;
	const num64 startCycles = ReadCycleCounter();
	int (&clsAdd)[8] = rs.clsAdd;
	for (unsigned int c = 0; c < 8; ++c)
	{
		clsAdd[c] = 0;
	}
	int base = 0;

	// ---- 2-adic part ----
	int v2g = 0;
	{
		num128 x = g;
		while ((LowWord(x) & 1) == 0)
		{
			x >>= 1;
			++v2g;
		}
	}
	if ((LowWord(A1) & 1) && (LowWord(B1) & 1))
	{
		// every odd p makes A1 * p + B1 even
		base += g_T2[v2g + 1];

		num64 inv = LowWord(A1);
		for (int i = 0; i < 6; ++i)
		{
			inv *= 2 - LowWord(A1) * inv;
		}
		const num64 r64 = num64(0) - LowWord(B1) * inv; // -B1 / A1 mod 2^64

		for (int k = 2; k < 64; ++k)
		{
			const num64 m = num64(1) << k;
			const num64 r = r64 & (m - 1);
			const int inc = g_T2[v2g + k] - g_T2[v2g + k - 1];
			if (m > span)
			{
				const num64 x = P0 + ((r - P0) & (m - 1));
				if ((p_lo <= x) && (x <= p_hi) && (CLS30[x % 30] >= 0))
				{
					num128 Nx = A1 * x + B1;
					int v = 0;
					while ((LowWord(Nx) & 1) == 0)
					{
						Nx >>= 1;
						++v;
					}
					SparseHit h;
					h.p = x;
					h.inc = g_T2[v2g + v] - g_T2[v2g + k - 1];
					st.sparse.push_back(h);
				}
				break;
			}
			TwoRoot e;
			e.m = m;
			e.r = r;
			e.inc = inc;
			st.two.push_back(e);
			if (num128(m) * 2 > Nmax1)
			{
				break;
			}
		}
	}
	else
	{
		base += g_T2[v2g];
	}

	// ---- odd primes ----
	// odd prime factors of g (they are among the prime factors of M0)
	num64 gp[MaxPrimeFactors];
	int ge[MaxPrimeFactors];
	unsigned int ng = 0;
	for (unsigned int i = 0; i < M0_num_factors; ++i)
	{
		const num64 q = M0_primes[i];
		if ((q & 1) && (q <= tier.Q))
		{
			const int e = gExp[i];
			if (e > 0)
			{
				// insertion sort: the factorization of M0 doesn't have to be in increasing order
				unsigned int pos = ng;
				while ((pos > 0) && (gp[pos - 1] > q))
				{
					gp[pos] = gp[pos - 1];
					ge[pos] = ge[pos - 1];
					--pos;
				}
				gp[pos] = q;
				ge[pos] = e;
				++ng;
			}
		}
	}

	unsigned int gi = 0;
	const unsigned int numQ = tier.numPrimes;

	// A1^-1 and the roots -B1 / A1 mod q of all primes at once
	{
		const unsigned int numQv = (numQ + MONT_GROUP - 1) & ~(MONT_GROUP - 1);
		for (unsigned int qi = 0; qi < numQ; ++qi)
		{
			const num64 q = g_q[qi];
			const num64 Rq = g_R[qi];
			const num64 b1 = Mod128(B1, q, g_c64[qi], Rq);
			st.a1[qi] = static_cast<uint16_t>(Mod128(A1, q, g_c64[qi], Rq));
			st.nb1[qi] = static_cast<uint16_t>(b1 ? (q - b1) : 0);
		}
		for (unsigned int qi = numQ; qi < numQv; ++qi)
		{
			st.a1[qi] = 1;
			st.nb1[qi] = 0;
		}
		BatchInverse(st.a1, st.nb1, st.inv, st.root, numQv);
	}

	for (unsigned int qi = 0; qi < numQ; ++qi)
	{
		const unsigned int q = g_q[qi];
		int eg = 0;
		if ((gi < ng) && (gp[gi] == q))
		{
			eg = ge[gi];
			++gi;
			base += T(qi, eg);
		}

		const num64 Rq = g_R[qi];
		if (st.a1[qi] == 0)
		{
			continue; // q divides A1 but not B1, so it never divides A1 * p + B1
		}
		const num64 inv = st.inv[qi];
		num64 r = st.root[qi];
		num64 m = q;
		num64 P0modm = FastMod(P0, q, Rq);
		const RowMod* rm = ((q <= M_SMALL) && (g_rowModIdx[qi] >= 0)) ? &g_rowMod[static_cast<size_t>(g_rowModIdx[qi])] : nullptr;

		for (int k = 1;; ++k)
		{
			const int inc = T(qi, eg + k) - T(qi, eg + k - 1);
			if (m > span)
			{
				// at most one p in the range: find it and use the exact exponent of q
				num64 x = r + m - P0modm;
				if (x >= m)
				{
					x -= m;
				}
				x += P0;
				if ((p_lo <= x) && (x <= p_hi) && (CLS30[x % 30] >= 0))
				{
					num128 Nx = A1 * x + B1;
					int e = 0;
					while ((Nx % static_cast<num64>(q)) == 0)
					{
						Nx /= q;
						++e;
					}
					SparseHit h;
					h.p = x;
					h.inc = T(qi, eg + e) - T(qi, eg + k - 1);
					st.sparse.push_back(h);
				}
				break;
			}

			if (((q == 3) || (q == 5)) && (k == 1))
			{
				// constant on each residue class mod 30
				for (unsigned int c = 0; c < 8; ++c)
				{
					if (W30[c] % q == r)
					{
						clsAdd[c] += inc;
					}
				}
			}
			else
			{
				ModRoot e;
				e.m = m;
				e.r = r;
				e.P0modm = P0modm;
				e.rm = rm;
				e.inc = inc;
				e.q = q;
				e.k = k;
				st.mods.push_back(e);
			}
			if (rm)
			{
				// (the entry of the next power of q, if it is <= M_SMALL)
				rm = (m * q <= M_SMALL) ? (rm + 1) : nullptr;
			}

			if (num128(m) * q > Nmax1)
			{
				break;
			}

			// lift r to the next power of q: A1 * (r + t * m) + B1 == 0 (mod m * q)
			const num64 mq = m * q;
			num64 digit; // (A1 * r + B1) / m mod q
			if (k == 1)
			{
				const num64 Rsq = g_Rsq[qi];
				const num64 A1m = Mod128(A1, mq, g_c64sq[qi], Rsq);
				const num64 B1m = Mod128(B1, mq, g_c64sq[qi], Rsq);
				const num64 val = FastMod(A1m * r + B1m, mq, Rsq); // divisible by q
				_umul128(val, Rq, &digit);
				if (val - digit * q >= q)
				{
					++digit;
				}
				P0modm = FastMod(P0, mq, Rsq);
			}
			else
			{
				const num64 A1m = LowWord(A1 % num128(mq));
				const num64 B1m = LowWord(B1 % num128(mq));
				const num64 val = (MulMod64(A1m, r, mq) + B1m) % mq;
				digit = (val / m) % q;
				P0modm = P0 % mq;
			}
			const num64 t = FastMod((digit ? (q - digit) : 0) * inv, q, Rq);
			r += t * m;
			m = mq;
		}
	}

	std::sort(st.sparse.begin(), st.sparse.end());
	rs.base = base;

	// Band sieve (GPU version: SieveBand, DecideByBand) for the near-degenerate ranges: every number of the range has
	// T'/n2 <= e^W_Q for the part n2 of N without its prime factors <= Q (W_Q = log of the largest T/N minus the log of the abundancy of
	// the part of the known part K with primes <= Q: they divide the part of N that the survivor check removes), so D = T' - n2 - 1 gives
	// L = n2 / D > L0 = 0.999 / (e^W_Q - 1). With W_Q < 1e-4 the primes of (max(L0, Q), hi] are sieved over the range: a survivor whose
	// smallest prime factor would have to be in (L, K L + K + 2] within that band and whose bit is 0 is not amicable. (A prime of g in
	// the band divides every N: no band then.) hi: 4 L0 (the numbers of t1 have L ~ L0 and K = 3), at most 1.7 N^(1/3) + 8 (smaller D
	// is decided by DecideAtMost2Factors) and within the tables of CheckCofactor.
	rs.band = nullptr;
	if (g_RangeSieveBand)
	{
		double L0 = 0.0;
		double hi = 0.0;
		bool allDecidable = false;
		if (g_RangeSieveTestBandHi > 0.0)
		{
			L0 = g_RangeSieveTestBandL0;
			hi = g_RangeSieveTestBandHi;
		}
		else
		{
			// (KQ: the part of K with the primes <= Q, a divisor of every N of the range that CheckSurvivor removes)
			double logKQ = logK2;
			double KQ = ldexp(1.0, static_cast<int>(v2K));
			for (unsigned int i = 0; i < M0_num_factors; ++i)
			{
				if ((M0_primes[i] & 1) && (M0_primes[i] <= tier.Q))
				{
					logKQ += LogSigmaRatio(static_cast<double>(M0_primes[i]), gExp[i]);
					KQ *= pow(static_cast<double>(M0_primes[i]), gExp[i]);
				}
			}
			const double WQ = logHi - logKQ;
			const double Nmax = Num128ToDouble(R.A * p_hi + R.B);
			// (WQ > 1e-15: L0 stays below 2^53. Rounding can leave a far smaller WQ, and L0 is converted to an integer and its
			// bit length used as a divisor below; a range that close to W = 0 has no band then, which only costs time)
			if ((WQ > 1e-15) && (WQ < 1e-4))
			{
				L0 = 0.999 / expm1(WQ);
				// L > n2^(1/3) / 3 means D < 3 n2^(2/3): DecideAtMost2Factors decides those numbers without trial division (n2 <= Nmax / KQ)
				const double Lthr = cbrt(Nmax / KQ) * (1.01 / 3.0);
				allDecidable = (L0 > Lthr);
				// K for L >= L0 (K L + K + 2 bounds E for all numbers of the range)
				const num128 NmaxI = R.A * p_hi + R.B;
				unsigned long t;
				unsigned int bitsN;
				if (HighWord(NmaxI))
				{
					_BitScanReverse64(&t, HighWord(NmaxI));
					bitsN = static_cast<unsigned int>(t) + 65;
				}
				else
				{
					_BitScanReverse64(&t, LowWord(NmaxI));
					bitsN = static_cast<unsigned int>(t) + 1;
				}
				_BitScanReverse64(&t, static_cast<num64>(L0));
				double K = static_cast<double>(bitsN / static_cast<unsigned int>(t));
				if (K < 2.0)
				{
					K = 2.0;
				}
				// The numbers whose prime factors <= Q are those of K have L <= L1 = 1 / (e^W_Q(p_lo) - 1 - 1 / n2) (T / N grows with p;
				// n2 >= (A1 p_lo + B1) / 2). Any other prime power <= Q (q^2 for a prime q of K, a new prime) changes W by much more and
				// gives a larger L. Where W crosses 0 in the range (W_Q(p_lo) <= 0), L has no bound near that point.
				const double logLo = log(Num128ToDouble(R.B * (p_lo + 1))) - log(Num128ToDouble(R.A * p_lo + R.B));
				const double WQlo = logLo - logKQ;
				const double den = expm1(WQlo) - 2.0 / Num128ToDouble(A1 * p_lo + B1);
				const double L1 = ((WQlo > 1e-9) && (den > 0.5 * expm1(WQlo))) ? (1.001 / den) : std::numeric_limits<double>::infinity();
				if (allDecidable)
				{
					// the band is only a faster test than DecideAtMost2Factors (see the cost check below): up to E of L1, at most 4 L0 (t1:
					// L ~ L0, K = 3)
					hi = std::min(4.0 * L0, (K * L1 + K + 2.0) * 1.0001 + 10.0);
				}
				else
				{
					// the band covers every number that DecideAtMost2Factors can't decide: L <= min(L1, Lthr). (Up to 4 L0 only, the ranges of
					// t1 where W crosses 0 left 43M numbers to a trial division up to E ~ 10^7 (t1b2: 224 s).)
					hi = (K * std::min(L1, Lthr) + K + 2.0) * 1.0001 + 10.0;
				}
			}
		}
		const double lo = std::max(L0, static_cast<double>(tier.Q));
		hi = std::min(hi, CofactorTableMaxPrime() * 0.999);
		// (shortest ranges with a band: 2^20 numbers where DecideAtMost2Factors decides all numbers (the cost check below decides there),
		// 2^14 where it can't (each number it can't decide would scan the primes up to E: 2^20 left t1b4, the end of the family
		// 2*5*7*11*23*41*2083*m, at 272.7 s, 2^18 24.1 s, 2^14 4.2 s; k4s9 2.58 -> 2.27 s; 2^0 .. 2^14 the same))
		// (at most 2^27 numbers: the band holds a byte per number prime to 30 of the range; shared ranges come in chunks of 34.4M, a range up to
		// twice that is checked whole, a longer one only when all slots for shared ranges are taken)
		const num64 minSpan = num64(1) << (allDecidable ? 20 : g_RangeSieveBandMinSpanLog2);
		bool useBand = (L0 > 0.0) && (hi > lo * 1.5) && ((span >= minSpan) || (g_RangeSieveTestBandHi > 0.0)) && (span <= (num64(1) << 27));
		for (unsigned int i = 0; useBand && (i < M0_num_factors); ++i)
		{
			const double q = static_cast<double>(M0_primes[i]);
			if ((gExp[i] > 0) && (q > lo) && (q <= hi))
			{
				useBand = false;
			}
		}
		if (useBand && allDecidable)
		{
			// Without the band, DecideAtMost2Factors decides each number (~250 cycles); the band costs ~32 cycles per prime (its root
			// and offset) and per hit, and rejects most numbers right away. With ~0.006 numbers to check per number of the range (t1):
			// the band only if (primes + hits) < 0.046 span. (Measured on t1: its chunks of M0 = 1512487130 have 0.019 (the band saves
			// ~150 cycles per number checked), the ranges of M0 ~ 7.5e14 0.081 (it costs ~680 more).)
			const double hits = static_cast<double>(span) * (8.0 / 30.0) * log(log(hi) / log(lo));
			useBand = (CofactorTablePrimeCount(lo, hi) + hits < 0.046 * static_cast<double>(span));
		}
		if (useBand)
		{
			st.bandBytes.assign(static_cast<size_t>(((p_hi - P0) / 30 + 1) * 8), 0);
			st.band.P0 = P0;
			st.band.L0 = L0;
			st.band.lo = lo;
			st.band.hi = hi;
			const unsigned int numBandPrimes = BandSieve(A1, B1, P0, p_hi, st.band, st.bandBytes.data());
			if (numBandPrimes > 0)
			{
				st.band.subBands = st.bandBytes.data();
				rs.band = &st.band;
				g_RangeSieveStats[7] += 1;
				g_RangeSieveStats[8] += numBandPrimes;
			}
		}
	}

	// the 210-wheel for long ranges (6 setups of the moduli instead of one); p = 7 is not in its layout
	const bool use210 = (g_RangeSieveLayout == 210) || ((g_RangeSieveLayout != 30) && (span >= LAYOUT210_MIN_SPAN));
	if (use210)
	{
		if ((p_lo <= 7) && (7 <= p_hi))
		{
			CheckCandidate(R, 7);
		}
		for (unsigned int s7 = 1; s7 < 7; ++s7)
		{
			SieveLayoutRows(st, rs, s7);
		}
	}
	else
	{
		SieveLayoutRows(st, rs, 0);
	}
	const num64 numSurvivors = rs.numSurvivors;
	const num64 numChecked = rs.numChecked;
	{
		num64 bs[3];
		CofactorBandStats(bs);
		g_RangeSieveStats[9] += bs[0];
		g_RangeSieveStats[10] += bs[1];
		g_RangeSieveStats[11] += bs[2];
	}
	{
		const num64 totalCycles = ReadCycleCounter() - startCycles;
		t_lastTier = static_cast<int>(tierIndex);
		t_lastCycles = totalCycles;
		t_lastCheckCycles = rs.checkCycles;
		t_lastSurvivors = numSurvivors;
		t_lastNumbers = p_hi - p_lo + 1;
		t_lastWClass = static_cast<int>(wClass);
		t_lastCheckShare = (totalCycles > 0) ? (static_cast<double>(rs.checkCycles) / static_cast<double>(totalCycles)) : 0.0;
	}

	g_RangeSieveStats[0] += 1;
	g_RangeSieveStats[1] += p_hi - p_lo + 1;
	g_RangeSieveStats[2] += numSurvivors;
	g_RangeSieveStats[3] += numChecked;
	// MODEL TIER: the usage of every tier (RangeSievePrintStats)
	g_tierUsedCount[tierIndex] += 1;
	g_tierUsedNumbers[tierIndex] += (p_hi - p_lo + 1);

	const num64 ns = static_cast<num64>(std::chrono::duration_cast<std::chrono::nanoseconds>(std::chrono::steady_clock::now() - startTime).count());
	g_RangeSieveTimeNs += ns;
	g_RangeSieveNumbersByW[wClass] += p_hi - p_lo + 1;
	g_RangeSieveTimeByW[wClass] += ns;
	if (ns > g_slowRangeMin)
	{
		std::lock_guard<std::mutex> lock(g_slowRangeLock);
		unsigned int k = 0;
		for (unsigned int i = 1; i < NUM_SLOW_RANGES; ++i)
		{
			if (g_slowRanges[i].ns < g_slowRanges[k].ns)
			{
				k = i;
			}
		}
		if (ns > g_slowRanges[k].ns)
		{
			g_slowRanges[k].ns = ns;
			g_slowRanges[k].M0 = M0;
			g_slowRanges[k].p_lo = p_lo;
			g_slowRanges[k].p_hi = p_hi;
			g_slowRanges[k].survivors = numChecked;
			num64 m = g_slowRanges[0].ns;
			for (unsigned int i = 1; i < NUM_SLOW_RANGES; ++i)
			{
				m = std::min(m, g_slowRanges[i].ns);
			}
			g_slowRangeMin = m;
		}
	}
}

// MODEL TIER: the sieve depth for the next chunk of the same range, from the costs measured on the last chunk.
// cost(t) = c_sieve * S(t) + check cycles * (Q(t0) / Q(t))^1.6, where S(t) is the measured sieve cost per number of the tier
// (g_tierSieveCost: hits H(t) plus the modulus registration of the tier's primes) and the survivor count of a tier grows like
// Q^-1.6 (measured on the tiers 0..5 of the 10^22 search). Returns -1 to keep the current tier (jumps of up to 3 tiers are allowed, so
// a range reaches its best depth after one chunk).
int RangeSieveChooseNextTier()
{
	if ((t_lastTier < 0) || (t_lastSurvivors == 0) || (t_lastNumbers == 0))
	{
		return -1;
	}
	const int t0 = t_lastTier;
	const double sieve0 = g_tierSieveCost[t0];
	const double sieveCycles = static_cast<double>(t_lastCycles - t_lastCheckCycles);
	const double checkCycles = static_cast<double>(t_lastCheckCycles);
	if ((sieveCycles <= 0.0) || (sieve0 <= 0.0))
	{
		return -1;
	}
	const double cSieve = sieveCycles / sieve0;
	const double q0 = static_cast<double>(g_tiers[t0].Q);
	int best = t0;
	double bestCost = 0.0;
	// The W-class cap g_RangeSieveMaxTierByW is the initial depth, not a limit for the model: the reference's one-step rule
	// also raised narrow-window ranges above the cap when the measured check share was above 40%, and those are the ranges where
	// the deeper tiers pay off most. The measured cost decides here for all six tiers.
	for (int t = 0; t < static_cast<int>(NUM_TIERS); ++t)
	{
		const double q = static_cast<double>(g_tiers[t].Q);
		// The survivor law: the study's measured survivor counts per tier are 0.10% / 0.042% / 0.020% / 0.011% for tiers 2..5,
		// i.e. a ratio of about (Q0/Q)^1.1, not the (Q0/Q)^1.6 fitted by the study on a different block. The 1.6 exponent assumes
		// more survivors removed per tier than the measured table shows, which makes the deep tiers look cheaper than they are.
		const double cost = cSieve * g_tierSieveCost[t] + checkCycles * pow(q0 / q, 1.1);
		if ((t == 0) || (cost < bestCost))
		{
			bestCost = cost;
			best = t;
		}
	}
	// hysteresis: only move when the model predicts a clear gain
	const double cost0 = cSieve * sieve0 + checkCycles;
	if ((best == t0) || (bestCost > cost0 * 0.97))
	{
		return -1;
	}
	return best;
}

void RangeSieveLastCall(int& tier, double& checkShare)
{
	tier = t_lastTier;
	checkShare = t_lastCheckShare;
}

void RangeSievePrintStats()
{
#ifdef AMICABLE_RISCV_BITSCAN
	std::cerr << "Bit scans: " << (g_riscvZbb ? "Zbb instructions" : "portable code") << std::endl;
#endif
#if AMICABLE_RVV
	if (g_rvv)
	{
		std::cerr << "Range sieve: RISC-V vector code, " << VectorBitsRVV() << "-bit vectors" << std::endl;
	}
#endif
	std::cerr << "Range sieve: rows of " << g_RangeSieveRow << " entries, L1 data cache ";
	if (g_l1DataCache)
	{
		std::cerr << (g_l1DataCache / 1024) << " KB" << std::endl;
	}
	else
	{
		std::cerr << "unknown" << std::endl;
	}
	std::cerr << "Range sieve: " << g_RangeSieveStats[0] << " ranges, " << g_RangeSieveStats[1] << " numbers, " << g_RangeSieveStats[2] << " survivors, " << g_RangeSieveStats[3] << " with a prime p, " << g_RangeSieveStats[4] << " inconsistent sums";
#ifdef RANGE_SIEVE_CHECK_COMPARE
	std::cerr << ", " << g_RangeSieveStats[5] << " different results of the old and new checks";
#endif
	std::cerr << std::endl;
	std::cerr << "Range sieve: band sieve in " << g_RangeSieveStats[7] << " ranges (" << g_RangeSieveStats[8] << " band primes), survivors rejected by the band " << g_RangeSieveStats[9] << ", with a band prime " << g_RangeSieveStats[10] << ", band not covered " << g_RangeSieveStats[11] << std::endl;
#ifdef RANGE_SIEVE_VERIFY_BAND
	std::cerr << "Band verification: " << g_bandVerifyCount << " lookups checked (every 1024th), " << g_bandVerifyErrors << " mismatches" << std::endl;
#endif
	std::cerr << "Range sieve: " << g_RangeSieveStats[6] << " ranges skipped (no amicable numbers possible); by W (below 1e-4, 1e-3, 1e-2, 0.03, 0.1, 0.3, 1, more): numbers";
	for (unsigned int i = 0; i < NUM_W_CLASSES; ++i)
	{
		std::cerr << " " << static_cast<double>(g_RangeSieveNumbersByW[i]);
	}
	std::cerr << ", seconds";
	for (unsigned int i = 0; i < NUM_W_CLASSES; ++i)
	{
		std::cerr << " " << (static_cast<double>(g_RangeSieveTimeByW[i]) * 1e-9);
	}
	std::cerr << std::endl;
	std::cerr << "Range sieve: " << (static_cast<double>(g_RangeSieveTimeNs) * 1e-9) << " s in SearchRangeSieve (all threads), slowest ranges:";
	std::sort(g_slowRanges, g_slowRanges + NUM_SLOW_RANGES, [](const SlowRange& a, const SlowRange& b) { return a.ns > b.ns; });
	for (unsigned int i = 0; (i < NUM_SLOW_RANGES) && (g_slowRanges[i].ns > 0); ++i)
	{
		std::cerr << " " << (static_cast<double>(g_slowRanges[i].ns) * 1e-9) << " s (M0 " << g_slowRanges[i].M0 << ", p " << g_slowRanges[i].p_lo << " - " << g_slowRanges[i].p_hi << ", " << g_slowRanges[i].survivors << " checked)";
	}
	std::cerr << std::endl;
	std::cerr << "MODEL TIER usage (tier: calls, numbers):";
	for (unsigned int i = 0; i < NUM_TIERS; ++i)
	{
		std::cerr << " " << i << ": " << g_tierUsedCount[i].load() << ", " << g_tierUsedNumbers[i].load();
	}
	std::cerr << std::endl;
}

// ------------------------------------------------------------------------------------------------------------------------------
// Self-tests
// ------------------------------------------------------------------------------------------------------------------------------

namespace
{
	// Direct value of the sieve sum S(p) (natural log of sigma(F)/F for the part F of N(p) with prime factors <= Q), in fixed point
	// If sums != nullptr, sums[t] receives the value for tier t (numQ is ignored then)
	int DirectSum(num128 N, unsigned int numQ, int* sums)
	{
		if (sums)
		{
			numQ = g_tiers[NUM_TIERS - 1].numPrimes;
		}
		unsigned int nextTier = 0;
		int s = 0;
		int v = 0;
		while ((LowWord(N) & 1) == 0)
		{
			N >>= 1;
			++v;
		}
		s += g_T2[v];
		for (unsigned int qi = 0; qi < numQ; ++qi)
		{
			if (sums)
			{
				while ((nextTier < NUM_TIERS) && (g_tiers[nextTier].numPrimes == qi))
				{
					sums[nextTier++] = s;
				}
			}
			const num64 q = g_q[qi];
			if (Mod128(N, q, g_c64[qi], g_R[qi]) == 0)
			{
				int e = 0;
				do
				{
					N /= q;
					++e;
				} while (Mod128(N, q, g_c64[qi], g_R[qi]) == 0);
				s += T(qi, e);
			}
		}
		if (sums)
		{
			while (nextTier < NUM_TIERS)
			{
				sums[nextTier++] = s;
			}
		}
		return s;
	}
}

bool TestRangeSieve()
{
	RangeSieveInit();

	// For every known pair m = M0 * p below the search limit whose largest prime factor p has exponent 1 and is <= the main prime table
	// bound (and 6 doesn't divide m: RangeGen never generates such M0) - the pairs of the first stage:
	// 1) The window never rejects it: sigma(F)/F of the small-prime part F of n satisfies the window of every sieve depth.
	// 2) CheckSurvivor, the check of a sieve survivor, reports it at every sieve depth (with the exact sieve sum of n): without a band,
	//    with the over-abundance mask of the range (as SearchRange computes it), and with four bands around the bounds L and E of the
	//    cofactor of n (one that covers it, a tight one, one that doesn't reach E, one above L), the band byte of p set from the
	//    factorization of n (BandSieve itself is checked by the sieve runs of 3) and by RANGE_SIEVE_VERIFY_BAND).
	// 3) Full sieve runs on a short interval around p find it (sampled: each run has a setup cost), also with a band forced around L and
	//    E (tier 2). Every number they find that is not in the c2 files is printed: a new pair (to be verified) or a false report.
	// 4) The range skip: W as SearchRangeSieve computes it for a range that ends at p_hi is within 1e-12 of its exact value,
	//    log(T / (n2 sigma(K))) with N = K n2 in integers. At p_hi = p, the last range that has the pair (W >= 0 there), and for
	//    every 16th pair at the two odd p_hi around W = W_SKIP, where the range below it must be skipped.
	const char* files[] = { "c2_3.txt", "c2_4.txt", "c2_5.txt", "c2_6.txt", "c2_7.txt", "c2_8.txt", "c2_9.txt", "c2_10.txt", "c2_11.txt", "c2_12.txt", "c2_13.txt", "c2_14.txt", "c2_15.txt", "c2_16.txt", "c2_17.txt", "c2_18.txt", "c2_19.txt", "c2_20.txt", "c2_20_1.txt", "c2_20_2.txt", "c2_21.txt", "c2_21_1.txt", "c2_21_2.txt", "c2_21_3.txt", "c2_21_4.txt", "c2_22.txt" };

	// factorization "x=p1^e1*p2*..." of a line of the c2 files, sorted (the files don't always sort them); false if malformed
	auto parseFactorization = [](const std::string& line, num64* primes, unsigned int* exps, unsigned int& nf) -> bool
	{
		nf = 0;
		const char* s = strchr(line.c_str(), '=');
		if (!s)
		{
			return false;
		}
		++s;
		while ((*s >= '0') && (*s <= '9'))
		{
			if (nf >= 64)
			{
				return false;
			}
			num64 q = 0;
			while ((*s >= '0') && (*s <= '9'))
			{
				q = q * 10 + static_cast<num64>(*s - '0');
				++s;
			}
			unsigned int e = 1;
			if (*s == '^')
			{
				++s;
				e = 0;
				while ((*s >= '0') && (*s <= '9'))
				{
					e = e * 10 + static_cast<unsigned int>(*s - '0');
					++s;
				}
			}
			primes[nf] = q;
			exps[nf] = e;
			++nf;
			if (*s == '*')
			{
				++s;
			}
			else
			{
				break;
			}
		}
		for (unsigned int i = 1; i < nf; ++i)
		{
			for (unsigned int j = i; (j > 0) && (primes[j - 1] > primes[j]); --j)
			{
				std::swap(primes[j - 1], primes[j]);
				std::swap(exps[j - 1], exps[j]);
			}
		}
		return nf > 0;
	};

	// all members of all known pairs (for the numbers found by the sieve runs)
	std::vector<num128> known;
	for (const char* name : files)
	{
		std::ifstream f(name);
		std::string line;
		while (std::getline(f, line))
		{
			const char* eq = strchr(line.c_str(), '=');
			if (eq && (line[0] >= '0') && (line[0] <= '9'))
			{
				known.push_back(atoi128(line.c_str()));
			}
		}
	}
	std::sort(known.begin(), known.end());

	num64 numFiles = 0;
	num64 numAll = 0;
	num64 numPairs = 0;
	num64 numWindowChecks = 0;
	num64 numSurvivorChecks = 0;
	num64 numMaskChecks = 0;
	num64 numMaskSkipped = 0;
	num64 numBandChecks = 0;
	num64 numSieveRuns = 0;
	num64 numBandRuns = 0;
	num64 numUnknown = 0;
	num64 numWChecks = 0;
	num64 numSkippedRanges = 0;
	double maxWError = 0.0;
	double minPairW = 1.0;
	std::vector<num128> found;
	for (const char* name : files)
	{
		std::ifstream f(name);
		if (!f)
		{
			continue; // (c2_20.txt and c2_21.txt are split into parts)
		}
		++numFiles;
		std::string line1, line2, line3, line4;
		while (std::getline(f, line1))
		{
			if (line1.empty())
			{
				continue; // (extra empty lines between the records)
			}
			if (!std::getline(f, line2) || !std::getline(f, line3))
			{
				std::cerr << "TestRangeSieve: incomplete record in " << name << ": " << line1 << std::endl;
				return false;
			}
			std::getline(f, line4);

			num64 primes[64];
			unsigned int exps[64];
			unsigned int nf = 0;
			num64 nprimes[64];
			unsigned int nexps[64];
			unsigned int nnf = 0;
			if (!parseFactorization(line2, primes, exps, nf) || !parseFactorization(line3, nprimes, nexps, nnf))
			{
				std::cerr << "TestRangeSieve: bad record in " << name << ": " << line1 << " / " << line2 << " / " << line3 << std::endl;
				return false;
			}
			num128 m = atoi128(line2.c_str());
			num128 n = atoi128(line3.c_str());
			if (n < m)
			{
				std::swap(m, n);
				std::swap(primes, nprimes);
				std::swap(exps, nexps);
				std::swap(nf, nnf);
			}
			if (m >= SearchLimit::value)
			{
				continue;
			}
			++numAll;
			if ((nf < 2) || (exps[nf - 1] != 1) || (primes[nf - 1] > SearchLimit::MainPrimeTableBound) || ((m % 6) == 0))
			{
				continue; // not a first-stage pair
			}
			++numPairs;

			const num64 p = primes[nf - 1];
			num128 M0 = 1;
			num128 sumM0 = 1;
			for (unsigned int i = 0; i + 1 < nf; ++i)
			{
				num128 pk = 1;
				num128 sp = 1;
				for (unsigned int k = 0; k < exps[i]; ++k)
				{
					pk *= primes[i];
					sp += pk;
				}
				M0 *= pk;
				sumM0 *= sp;
			}
			if ((M0 * p != m) || (sumM0 * (p + 1) != m + n))
			{
				std::cerr << "TestRangeSieve: bad input for " << m << std::endl;
				return false;
			}

			// 1) window check at every tier
			++numWindowChecks;
			int sums[NUM_TIERS];
			DirectSum(n, 0, sums);
			for (unsigned int t = 0; t < NUM_TIERS; ++t)
			{
				const int S = sums[t];
				const num128 T = m + n;
				const double tn = Num128ToDouble(T) / Num128ToDouble(n);
				unsigned int L = 0;
				{
					num128 x = n;
					while (x > 1)
					{
						x >>= 1;
						++L;
					}
				}
				const int lo_fx = static_cast<int>(floor((log(tn) - log(g_tiers[t].rho[L + 1])) * FX)) - MARGIN;
				const int hi_fx = static_cast<int>(ceil(log(tn) * FX)) + MARGIN;
				if ((S < lo_fx) || (S > hi_fx))
				{
					std::cerr << "TestRangeSieve: window rejects " << m << " (tier " << t << ")" << std::endl;
					return false;
				}
			}

			// 2) CheckSurvivor at every tier (p >= 7: 2, 3 and 5 are checked by CheckCandidate)
			if (p >= 7)
			{
				SieveRange R;
				R.M0 = M0;
				R.sumM0 = sumM0;
				R.A = sumM0 - M0;
				R.B = sumM0;
				R.mask = 0;

				// the mask of the range, from the factors of M0 as RangeGen sets them up (PrimeIterator needs the primes in the table)
				bool haveMask = (primes[nf - 2] < (num64(1) << 34));
				unsigned int rangeMask = 0;
				if (haveMask)
				{
					RangeData r;
					r.value = M0;
					r.sum = sumM0;
					r.last_factor_index = static_cast<int>(nf) - 2;
					r.start_prime = 0;
					r.index_start_prime = 0;
					const num64 smallPrimes[5] = { 2, 3, 5, 7, 11 };
					for (unsigned int i = 0; i + 1 < nf; ++i)
					{
						Factor& fa = r.factors[i];
						fa.p = PrimeIterator(primes[i]);
						fa.k = exps[i];
						fa.index = 1000000;
						for (int s = 0; s < 5; ++s)
						{
							if (primes[i] == smallPrimes[s])
							{
								fa.index = s;
							}
						}
						fa.p_inv = 0;
						fa.p_inv128 = -modular_inverse128(primes[i]);
					}
					rangeMask = RangeOverAbundantMask(r);
				}

				// cofactor of n and its target for each tier (the part with prime factors <= Q removed), for the bands
				num64 gPrimes[64];
				unsigned int gCount = 0;
				{
					num128 a = R.A;
					num128 b = R.B;
					while (b != 0)
					{
						const num128 tt = a % b;
						a = b;
						b = tt;
					}
					for (unsigned int i = 0; i < nnf; ++i)
					{
						if ((a % num128(nprimes[i])) == 0)
						{
							gPrimes[gCount++] = nprimes[i];
						}
					}
				}

				for (unsigned int t = 0; t < NUM_TIERS; ++t)
				{
					const unsigned int numQ = g_tiers[t].numPrimes;
					auto expectFound = [&](const char* what, const CofactorBand* band) -> bool
					{
						const unsigned int found0 = GetNumFoundPairsInThisThread();
						CheckSurvivor(R, p, sums[t], numQ, band);
						if (GetNumFoundPairsInThisThread() != found0 + 1)
						{
							std::cerr << "TestRangeSieve: CheckSurvivor missed " << m << " (tier " << t << ", " << what << ")" << std::endl;
							return false;
						}
						return true;
					};

					R.mask = 0;
					if (!expectFound("no band", nullptr))
					{
						return false;
					}
					++numSurvivorChecks;
					if (haveMask)
					{
						R.mask = rangeMask;
						if (!expectFound("mask of the range", nullptr))
						{
							return false;
						}
						R.mask = 0;
						++numMaskChecks;
					}
					else if (t == 0)
					{
						++numMaskSkipped;
					}

					// the cofactor n2 of n and its target t2 after the primes <= Q
					const num64 Q = g_tiers[t].Q;
					num128 n2 = 1;
					num128 sigmaSmall = 1;
					for (unsigned int i = 0; i < nnf; ++i)
					{
						num128 pk = 1;
						num128 sp = 1;
						for (unsigned int k = 0; k < nexps[i]; ++k)
						{
							pk *= nprimes[i];
							sp += pk;
						}
						if (nprimes[i] <= Q)
						{
							sigmaSmall *= sp;
						}
						else
						{
							n2 *= pk;
						}
					}
					const num128 t2 = (m + n) / sigmaSmall;
					double L = 0.0;
					double E = 0.0;
					if ((t2 <= n2 + 1) || !CofactorBandBounds(n2, t2, L, E))
					{
						continue; // (D = 0: no band bound)
					}
					const double variants[4][2] = { { 0.5, 1.5 }, { 1.0 - 1e-6, 1.0 + 1e-6 }, { 0.5, -1.0 }, { 1.5, 1.5 } };
					for (unsigned int v = 0; v < 4; ++v)
					{
						CofactorBand band;
						band.P0 = (p / 210) * 210;
						band.L0 = L * variants[v][0];
						band.lo = std::max(band.L0, static_cast<double>(Q));
						band.hi = (variants[v][1] > 0.0) ? (E * variants[v][1]) : ((L + E) * 0.5);
						band.hi = std::min(band.hi, CofactorTableMaxPrime() * 0.999);
						if (!CofactorBandSetup(band) || (band.sub[0] >= band.sub[BAND_SUBBANDS]))
						{
							continue;
						}
						bool gInBand = false;
						for (unsigned int i = 0; i < gCount; ++i)
						{
							if ((static_cast<double>(gPrimes[i]) > band.lo) && (static_cast<double>(gPrimes[i]) <= band.hi))
							{
								gInBand = true;
							}
						}
						if (gInBand)
						{
							continue; // (no band there: the primes of g divide every number of the range)
						}
						// the byte of p: the sub-band of the smallest prime factor of n in the band
						unsigned int sb = 0;
						for (unsigned int i = 0; i < nnf; ++i)
						{
							if ((static_cast<double>(nprimes[i]) > band.lo) && (static_cast<double>(nprimes[i]) <= band.hi))
							{
								sb = CofactorBandSubBandOf(band, nprimes[i]);
								break;
							}
						}
						static const int CLS[30] = { -1, 0, -1, -1, -1, -1, -1, 1, -1, -1, -1, 2, -1, 3, -1, -1, -1, 4, -1, 5, -1, -1, -1, 6, -1, -1, -1, -1, -1, 7 };
						const num64 d = p - band.P0;
						std::vector<unsigned char> bytes(static_cast<size_t>((d / 30 + 1) * 8), 0);
						bytes[static_cast<size_t>((d / 30) * 8 + static_cast<num64>(CLS[d % 30]))] = static_cast<unsigned char>(sb);
						band.subBands = bytes.data();
						if (!expectFound((v == 0) ? "band (L/2, 1.5 E]" : ((v == 1) ? "tight band" : ((v == 2) ? "band below E" : "band above L")), &band))
						{
							std::cerr << "  (L " << L << ", E " << E << ", band " << band.lo << " .. " << band.hi << ", sub-band " << sb << ")" << std::endl;
							return false;
						}
						++numBandChecks;
					}
				}
			}

			// 4) the range skip (p >= 7 as above; an odd p_hi has N = K n2 with K = g, times 2 if A1 p + B1 is even)
			if (p >= 7)
			{
				num128 g = sumM0 - M0;
				{
					num128 b = sumM0;
					while (b != 0)
					{
						const num128 tt = g % b;
						g = b;
						b = tt;
					}
				}
				const num128 A1 = (sumM0 - M0) / g;
				const num128 B1 = sumM0 / g;
				const unsigned int v = ((LowWord(A1) & 1) && (LowWord(B1) & 1)) ? 1 : 0;
				// sigma(K): g divides M0
				num128 sigmaK = 1;
				{
					num128 x = g;
					num128 pk = num128(1) << v;
					num128 sp = (v ? 3 : 1);
					while ((LowWord(x) & 1) == 0)
					{
						x >>= 1;
						pk <<= 1;
						sp += pk;
					}
					sigmaK = sp;
					for (unsigned int i = 0; i + 1 < nf; ++i)
					{
						if (primes[i] == 2)
						{
							continue;
						}
						pk = 1;
						sp = 1;
						while ((x % num128(primes[i])) == 0)
						{
							x /= primes[i];
							pk *= primes[i];
							sp += pk;
						}
						sigmaK *= sp;
					}
					if (x != 1)
					{
						std::cerr << "TestRangeSieve: bad known part for " << m << std::endl;
						return false;
					}
				}
				auto exactW = [&](num64 q) -> double
				{
					const num128 den = ((A1 * q + B1) >> v) * sigmaK;
					const num128 T = sumM0 * (num128(q) + 1);
					return (T >= den) ? log1p(Num128ToDouble(T - den) / Num128ToDouble(den)) : log1p(-(Num128ToDouble(den - T) / Num128ToDouble(den)));
				};
				// W of SearchRangeSieve at p_hi = q, checked against the exact one
				auto checkW = [&](num64 q, double& W) -> bool
				{
					g_testW = &W;
					SearchRangeSieve(M0, sumM0, primes, exps, nf - 1, q, q, 0, 1);
					g_testW = nullptr;
					const double err = fabs(W - exactW(q));
					if (!(err <= 1e-12))
					{
						std::cerr << "TestRangeSieve: W = " << W << " is off by " << err << " for " << m << " at p_hi = " << q << std::endl;
						return false;
					}
					maxWError = std::max(maxWError, err);
					++numWChecks;
					return true;
				};
				double W = 0.0;
				if (!checkW(p, W))
				{
					return false;
				}
				if (!(exactW(p) >= 0.0) || (W < W_SKIP))
				{
					std::cerr << "TestRangeSieve: W = " << W << " (exact: " << exactW(p) << ") for " << m << ", its range would be skipped" << std::endl;
					return false;
				}
				minPairW = std::min(minPairW, W);
				if (((numPairs % 16) == 1) && (exactW(7) < W_SKIP))
				{
					// W grows with p_hi: exactW(2 a + 1) < W_SKIP <= exactW(2 b + 1)
					num64 a = 3;
					num64 b = (p - 1) / 2;
					while (b - a > 1)
					{
						const num64 c = a + (b - a) / 2;
						if (exactW(2 * c + 1) < W_SKIP)
						{
							a = c;
						}
						else
						{
							b = c;
						}
					}
					if (!checkW(2 * a + 1, W) || !checkW(2 * b + 1, W))
					{
						return false;
					}
					if (exactW(2 * a + 1) < W_SKIP - 1e-12)
					{
						// (counted as skipped and not as sieved)
						const num64 skipped0 = g_RangeSieveStats[6];
						const num64 sieved0 = g_RangeSieveStats[0];
						SearchRangeSieve(M0, sumM0, primes, exps, nf - 1, 2 * a + 1, 2 * a + 1, 0, 1);
						if ((g_RangeSieveStats[6] != skipped0 + 1) || (g_RangeSieveStats[0] != sieved0))
						{
							std::cerr << "TestRangeSieve: the range of " << m << " at p_hi = " << (2 * a + 1) << " was not skipped" << std::endl;
							return false;
						}
						++numSkippedRanges;
					}
				}
			}

			// 3) full sieve runs on a short interval around p (every 256th pair; "/test" initializes the prime table up to 2.5e10)
			if (((numPairs % 256) == 1) && (p < (num64(1) << 32) - (num64(1) << 16)))
			{
				const num64 W = 1 << 14;
				num128 limit = (SearchLimit::value - 1) / M0;
				if (limit > SearchLimit::MainPrimeTableBound)
				{
					limit = SearchLimit::MainPrimeTableBound;
				}
				num64 p_lo = (p > W) ? (p - W) : 2;
				if (p_lo <= primes[nf - 2])
				{
					p_lo = primes[nf - 2] + 1;
				}
				num64 p_hi = p + W;
				if (p_hi > LowWord(limit))
				{
					p_hi = LowWord(limit);
				}
				// the numbers a run finds: m, and any other must be a known pair
				auto checkFound = [&](const char* what) -> bool
				{
					bool haveM = false;
					for (const num128& x : found)
					{
						if (x == m)
						{
							haveM = true;
						}
						else if (!std::binary_search(known.begin(), known.end(), x))
						{
							char buf[64];
							std::cerr << "Range sieve test found " << itoa128(x, buf, sizeof(buf)) << " which is not in the known pairs" << std::endl;
							++numUnknown;
						}
					}
					if (!haveM)
					{
						std::cerr << "TestRangeSieve: " << what << " missed " << m << std::endl;
					}
					return haveM;
				};
				found.clear();
				g_FoundNumbersLog = &found;
				SearchRangeSieve(M0, sumM0, primes, exps, nf - 1, p_lo, p_hi, 0, RangeSieveCountPrimes(p_lo, p_hi));
				g_FoundNumbersLog = nullptr;
				if (!checkFound("sieve"))
				{
					return false;
				}
				++numSieveRuns;

				// the same run with tier 2 and a band forced around the bounds L, E of the cofactor of n (n without its prime factors
				// <= Q, as in CheckSurvivor): band primes of (max(L / 2, Q), 1.5 E], so the pair goes through the band check
				{
					const unsigned int tb = 2;
					num128 n2 = n;
					num128 t = m + n;
					while ((LowWord(n2) & 1) == 0)
					{
						n2 >>= 1;
					}
					{
						num128 x = n / n2;
						num128 s2 = 1;
						while (x > 1)
						{
							x >>= 1;
							s2 = s2 * 2 + 1;
						}
						t = t / s2;
					}
					for (unsigned int qi = 0; qi < g_tiers[tb].numPrimes; ++qi)
					{
						const num128 q = static_cast<num64>(g_q[qi]);
						if ((n2 % q) == 0)
						{
							num128 sq = 1;
							num128 pk = 1;
							while ((n2 % q) == 0)
							{
								n2 = n2 / q;
								pk = pk * q;
								sq = sq + pk;
							}
							t = t / sq;
						}
					}
					double L = 0.0;
					double E = 0.0;
					if ((t > n2 + 1) && CofactorBandBounds(n2, t, L, E) && (E * 1.5 < CofactorTableMaxPrime() * 0.99))
					{
						g_RangeSieveTierOverride = static_cast<int>(tb);
						g_RangeSieveTestBandL0 = L * 0.5;
						g_RangeSieveTestBandHi = E * 1.5;
						g_testBandP = p;
						g_testBandPasses = 0;
						const num64 bandRanges0 = g_RangeSieveStats[7];
						found.clear();
						g_FoundNumbersLog = &found;
						SearchRangeSieve(M0, sumM0, primes, exps, nf - 1, p_lo, p_hi, 0, RangeSieveCountPrimes(p_lo, p_hi));
						g_FoundNumbersLog = nullptr;
						const bool used = (g_RangeSieveStats[7] != bandRanges0);
						const num64 passes = g_testBandPasses;
						g_RangeSieveTierOverride = -1;
						g_RangeSieveTestBandL0 = 0.0;
						g_RangeSieveTestBandHi = 0.0;
						g_testBandP = 0;
						if (!checkFound("sieve with the band"))
						{
							std::cerr << "  (L " << L << ", E " << E << ")" << std::endl;
							return false;
						}
						if (used)
						{
							if (passes == 0)
							{
								std::cerr << "TestRangeSieve: " << m << " did not pass the band check (L " << L << ", E " << E << ")" << std::endl;
								return false;
							}
							++numBandRuns;
						}
					}
				}
			}
		}
	}

	// 4) a number that is not amicable must not be reported (2026-11-23): M = 2^4*17*199*431*19973*1004210069 has N = 2^4*1908062567*16348701097
	//    and sigma(M) = sigma(2^4) (n2 + 1) for its cofactor n2 = 1908062567*16348701097 >= 2^64: FinalCheck128Decide took n2 for a prime
	//    without a test, the CPU app reported M and its output differed from the GPU app's. A sieve run around p must report no unknown number.
	{
		const num64 fpPrimes[5] = { 2, 17, 199, 431, 19973 };
		const unsigned int fpExps[5] = { 4, 1, 1, 1, 1 };
		const num64 fpP = 1004210069;
		const num64 W = 1 << 14;
		num128 M0 = 1;
		num128 sumM0 = 1;
		for (unsigned int i = 0; i < 5; ++i)
		{
			num128 pk = 1;
			num128 sp = 1;
			for (unsigned int k = 0; k < fpExps[i]; ++k)
			{
				pk *= fpPrimes[i];
				sp += pk;
			}
			M0 *= pk;
			sumM0 *= sp;
		}
		found.clear();
		g_FoundNumbersLog = &found;
		SearchRangeSieve(M0, sumM0, fpPrimes, fpExps, 5, fpP - W, fpP + W, 0, RangeSieveCountPrimes(fpP - W, fpP + W));
		g_FoundNumbersLog = nullptr;
		for (const num128& x : found)
		{
			if (!std::binary_search(known.begin(), known.end(), x))
			{
				char buf[64];
				std::cerr << "TestRangeSieve: the sieve run around 2^4*17*199*431*19973*1004210069 reported " << itoa128(x, buf, sizeof(buf)) << ", which is not amicable" << std::endl;
				return false;
			}
		}
		++numSieveRuns;
	}

	std::cout << numFiles << " files, " << numAll << " pairs below the search limit, " << numPairs << " first-stage pairs: " << numWindowChecks << " window checks, " << numSurvivorChecks << " survivor checks, " << numMaskChecks << " with the mask of the range (" << numMaskSkipped << " pairs without), " << numBandChecks << " with a band, " << numSieveRuns << " sieve runs (" << numBandRuns << " through the band), " << numUnknown << " unknown numbers found, " << numWChecks << " checks of W (error at most " << maxWError << ", smallest W of a pair " << minPairW << "), " << numSkippedRanges << " skipped ranges...";
	return (numPairs > 0);
}
