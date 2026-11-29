#pragma once

// Also used for Windows with MinGW-w64 (GCC or Clang): the Windows API there, as in Platform_MSVC_Windows.h, and the same GCC
// builtins and __int128 arithmetic as on Linux and macOS
#ifdef _WIN32
#include <windows.h>
#include <intrin.h>
#include <malloc.h>
#include <stdio.h>
#include <string.h>
#undef min
#undef max
#endif

#ifndef NOINLINE
#define NOINLINE __attribute__ ((noinline))
#endif

#ifdef FORCEINLINE
#undef FORCEINLINE
#endif

#define FORCEINLINE __attribute__((always_inline)) inline

#define CACHE_ALIGNED __attribute__((aligned(64)))

#define THREAD_LOCAL thread_local

template <typename T, num64 N> char(*ArraySizeHelper(T(&)[N]))[N];
#undef ARRAYSIZE // (winnt.h has one)
#define ARRAYSIZE(A) (sizeof(*ArraySizeHelper(A)))

#ifndef _WIN32 // (MinGW-w64 has these)
typedef unsigned long DWORD;
typedef long long __int64;

#if defined(__riscv) && (__riscv_xlen == 64) && defined(__linux__)
// The extensions that the CPUs and the kernel have (riscv_hwprobe: bit 2 = V, bit 4 = Zbb); 0 with a kernel before 6.4
unsigned long long RiscvExtensions();
#endif

#if defined(__riscv) && (__riscv_xlen == 64) && defined(__linux__) && !defined(__riscv_zbb)
// A build without Zbb (rv64gc) has no bit scan instructions (the compiler calls a library function). The scans here are inline:
// the Zbb instruction when the CPU has it (g_riscvZbb, set by Platform.cpp at the start), a multiplication and a table
// otherwise. (mask != 0)
#define AMICABLE_RISCV_BITSCAN 1
extern bool g_riscvZbb;
extern const unsigned char g_bitIndex[64]; // the index of a single bit b: g_bitIndex[(b * RISCV_DEBRUIJN) >> 58]
#define RISCV_DEBRUIJN 0x03F79D71B4CB0A89ULL

// (the assembler needs to know ".option arch")
#if defined(__clang__) ? (__clang_major__ >= 18) : (__GNUC__ >= 14)
#define AMICABLE_RISCV_ZBB_CODE 1
#endif

FORCEINLINE unsigned long RiscvBitScanForward(unsigned long long mask)
{
#ifdef AMICABLE_RISCV_ZBB_CODE
	if (g_riscvZbb)
	{
		unsigned long index;
		__asm__(".option push\n.option arch, +zbb\nctz %0, %1\n.option pop" : "=r"(index) : "r"(mask));
		return index;
	}
#endif
	return g_bitIndex[((mask & (0 - mask)) * RISCV_DEBRUIJN) >> 58];
}

FORCEINLINE unsigned long RiscvBitScanReverse(unsigned long long mask)
{
#ifdef AMICABLE_RISCV_ZBB_CODE
	if (g_riscvZbb)
	{
		unsigned long zeros;
		__asm__(".option push\n.option arch, +zbb\nclz %0, %1\n.option pop" : "=r"(zeros) : "r"(mask));
		return 63 - zeros;
	}
#endif
	// every bit below the highest one set, then the highest one alone
	mask |= mask >> 1;
	mask |= mask >> 2;
	mask |= mask >> 4;
	mask |= mask >> 8;
	mask |= mask >> 16;
	mask |= mask >> 32;
	return g_bitIndex[((mask ^ (mask >> 1)) * RISCV_DEBRUIJN) >> 58];
}

FORCEINLINE void _BitScanReverse64(unsigned long* index, unsigned long long mask)
{
	*index = RiscvBitScanReverse(mask);
}

FORCEINLINE void _BitScanForward(unsigned long* index, unsigned int mask)
{
	*index = RiscvBitScanForward(mask);
}

FORCEINLINE void _BitScanReverse(unsigned long* index, unsigned int mask)
{
	*index = RiscvBitScanReverse(mask);
}

FORCEINLINE void _BitScanForward64(unsigned long* index, unsigned long long mask)
{
	*index = RiscvBitScanForward(mask);
}
#else
FORCEINLINE void _BitScanReverse64(unsigned long* index, unsigned long long mask)
{
	*index = static_cast<unsigned long>(63 - __builtin_clzll(mask));
}

// (the 32-bit forms are used by the SIMD loops of Engine.cpp and RangeSieve.cpp)
FORCEINLINE void _BitScanForward(unsigned long* index, unsigned int mask)
{
	*index = static_cast<unsigned long>(__builtin_ctz(mask));
}

FORCEINLINE void _BitScanReverse(unsigned long* index, unsigned int mask)
{
	*index = static_cast<unsigned long>(31 - __builtin_clz(mask));
}

FORCEINLINE void _BitScanForward64(unsigned long* index, unsigned long long mask)
{
	*index = static_cast<unsigned long>(__builtin_ctzll(mask));
}
#endif

#endif

#ifdef _WIN32
// (MinGW-w64 maps _rotr64 to an x86 builtin and has _umul128 only on x86-64: the portable versions below are used instead)
#undef _rotr64
#define _rotr64 AmicableRotr64
#define _umul128 AmicableUmul128
#endif

FORCEINLINE num64 _rotr64(num64 value, int shift)
{
	// (& 63: with shift = 0 the left shift would be by 64, which is undefined)
	return (value >> (shift & 63)) | (value << ((64 - shift) & 63));
}

#ifndef _WIN32
#include <pthread.h>
#endif
#if defined(__x86_64__) || defined(__i386__)
#include <x86intrin.h> // (__rdtsc and the other intrinsics, <intrin.h> on MSVC)
#endif
#include <string.h>
#include <fenv.h>
#include <time.h>
#include <limits.h>
#ifndef _WIN32
#include <sys/mman.h>
#include <sys/resource.h>
#include <unistd.h>
#endif

#ifdef _WIN32
// The Windows critical sections (InitializeCriticalSection is called for them, as with MSVC)
#define CRITICAL_SECTION_INITIALIZER {}
#else
#define CRITICAL_SECTION pthread_mutex_t

#if defined(__FreeBSD__)
// FreeBSD has no static initializer for a recursive mutex: made at startup instead (pthread_mutex_t is a pointer there)
inline pthread_mutex_t MakeRecursiveMutex()
{
	pthread_mutexattr_t attr;
	pthread_mutexattr_init(&attr);
	pthread_mutexattr_settype(&attr, PTHREAD_MUTEX_RECURSIVE);
	pthread_mutex_t m;
	pthread_mutex_init(&m, &attr);
	pthread_mutexattr_destroy(&attr);
	return m;
}
#define CRITICAL_SECTION_INITIALIZER MakeRecursiveMutex()
#elif defined(PTHREAD_RECURSIVE_MUTEX_INITIALIZER_NP)
#define CRITICAL_SECTION_INITIALIZER PTHREAD_RECURSIVE_MUTEX_INITIALIZER_NP
#else
#define CRITICAL_SECTION_INITIALIZER PTHREAD_RECURSIVE_MUTEX_INITIALIZER
#endif

#define InitializeCriticalSection(X) ((void)(X))
#define DeleteCriticalSection(X) ((void)(X))

FORCEINLINE int TryEnterCriticalSection(CRITICAL_SECTION* lock)
{
	return (pthread_mutex_trylock(lock) == 0) ? 1 : 0;
}

FORCEINLINE int EnterCriticalSection(CRITICAL_SECTION* lock)
{
	return (pthread_mutex_lock(lock) == 0) ? 1 : 0;
}

FORCEINLINE int LeaveCriticalSection(CRITICAL_SECTION* lock)
{
	return (pthread_mutex_unlock(lock) == 0) ? 1 : 0;
}
#endif

#define IF_CONSTEXPR(X) \
	static_assert((X) || !(X), "Error: "#X" is not a constexpr"); \
	if (X)

#define __popcnt64 __builtin_popcountll

#define ASSUME(cond) do { if (!(cond)) __builtin_unreachable(); } while (0)
#define UNLIKELY(cond) __builtin_expect(cond, 0)

#define _InterlockedIncrement(X) (__sync_fetch_and_add(X, 1) + 1)

#define sscanf_s sscanf
#define strcpy_s strcpy

#define TRY
#define EXCEPT(X)

#ifdef _WIN32

class Timer
{
public:
	FORCEINLINE explicit Timer()
	{
		QueryPerformanceFrequency(&f);
		QueryPerformanceCounter(&t1);
	}

	FORCEINLINE double getElapsedTime() const
	{
		LARGE_INTEGER t2;
		QueryPerformanceCounter(&t2);
		return static_cast<double>(t2.QuadPart - t1.QuadPart) / f.QuadPart;
	}

private:
	LARGE_INTEGER f, t1;
};

#else

#ifdef __MACH__
#include <mach/clock.h>
#include <mach/mach.h>
#endif

FORCEINLINE void current_utc_time(timespec *ts)
{
#ifdef __MACH__ // OS X does not have clock_gettime, use clock_get_time
	clock_serv_t cclock;
	mach_timespec_t mts;
	host_get_clock_service(mach_host_self(), CALENDAR_CLOCK, &cclock);
	clock_get_time(cclock, &mts);
	mach_port_deallocate(mach_task_self(), cclock);
	ts->tv_sec = mts.tv_sec;
	ts->tv_nsec = mts.tv_nsec;
#else
	clock_gettime(CLOCK_REALTIME, ts);
#endif
}

class Timer
{
public:
	FORCEINLINE explicit Timer()
	{
		current_utc_time(&t1);
	}

	FORCEINLINE double getElapsedTime() const
	{
		timespec t2;
		current_utc_time(&t2);
		return (t2.tv_sec - t1.tv_sec) + (t2.tv_nsec - t1.tv_nsec) * 1e-9;
	}

private:
	timespec t1;
};

FORCEINLINE void Sleep(DWORD ms)
{
	Timer t0;
	for (;;)
	{
		const double sleepTime = ms / 1000.0 - t0.getElapsedTime();
		if (sleepTime <= 0)
		{
			return;
		}

		timespec t;
		t.tv_sec = static_cast<time_t>(sleepTime);
		t.tv_nsec = static_cast<long>((sleepTime - t.tv_sec) * 1e9);
		nanosleep(&t, nullptr);
	}
}

#endif

#ifdef _WIN32

FORCEINLINE void* AllocateSystemMemory(num64 size, bool is_executable)
{
	void* p = VirtualAlloc(nullptr, size, MEM_COMMIT, static_cast<DWORD>(is_executable ? PAGE_EXECUTE_READWRITE : PAGE_READWRITE));
	// (the callers use the memory without a check; some run before main, so no iostream here)
	if (!p)
	{
		fprintf(stderr, "Failed to allocate %llu bytes of memory\n", static_cast<unsigned long long>(size));
		abort();
	}
	return p;
}

FORCEINLINE void DisableAccessToMemory(void* ptr, num64 size)
{
	DWORD oldProtect;
	VirtualProtect(ptr, size, PAGE_NOACCESS, &oldProtect);
}

#else

FORCEINLINE void* AllocateSystemMemory(num64 size, bool is_executable)
{
	if (size & 4095)
	{
		size += 4096 - (size & 4095);
	}
	void* p = mmap(0, size, is_executable ? (PROT_READ | PROT_WRITE | PROT_EXEC) : (PROT_READ | PROT_WRITE), MAP_PRIVATE | MAP_ANONYMOUS, -1, 0);
	// (the callers use the memory without a check; some run before main, so no iostream here)
	if (p == MAP_FAILED)
	{
		fprintf(stderr, "Failed to allocate %llu bytes of memory\n", static_cast<unsigned long long>(size));
		abort();
	}
	return p;
}

FORCEINLINE void DisableAccessToMemory(void* ptr, num64 size)
{
	mprotect(ptr, size, PROT_NONE);
}

#endif

FORCEINLINE void ForceRoundUpFloatingPoint()
{
	fesetround(FE_UPWARD);
}

FORCEINLINE bool SetLowPriority()
{
#ifdef _WIN32
	return SetThreadPriority(GetCurrentThread(), THREAD_PRIORITY_IDLE) ? true : false;
#else
	// the lowest priority: 19 (NZERO - 1 on Linux and macOS; FreeBSD's NZERO is 0, its nice values go up to 20)
	errno = 0;
	const int result = nice(19);
	return ((result != -1) || (errno == 0));
#endif
}

// All code that doesn't pass "-Wpedantic" must be below this comment

#pragma GCC system_header

typedef unsigned __int128 num128;

FORCEINLINE num64 _umul128(num64 a, num64 b, num64* h)
{
	const num128 result = static_cast<num128>(a) * b;
	*h = static_cast<num64>(result >> 64);
	return static_cast<num64>(result);
}

FORCEINLINE num64 udiv128(num64 numhi, num64 numlo, num64 den, num64* rem)
{
	const num128 n = (static_cast<num128>(numhi) << 64) + numlo;

	const num64 result = n / den;
	*rem = n % den;

	return result;
}

FORCEINLINE num64 udiv128_noremainder(num64 numlo, num64 numhi, num64 den)
{
	const num64 result = ((static_cast<num128>(numhi) << 64) + numlo) / den;
	return result;
}

FORCEINLINE num64 mulmod64(num64 a, num64 b, num64 n)
{
	return (static_cast<num128>(a) * b) % n;
}

FORCEINLINE bool AddAndDetectOverflow(num64 a, num64 b, num64* sum)
{
	const num64 prev_a = a;
	a += b;
	*sum = a;
	return (a < prev_a);
}

FORCEINLINE void add128(num64 a_lo, num64 a_hi, num64 b_lo, num64 b_hi, num64* result_lo, num64* result_hi)
{
	const num128 result = ((static_cast<num128>(a_hi) << 64) + a_lo) + ((static_cast<num128>(b_hi) << 64) + b_lo);
	*result_lo = static_cast<num64>(result);
	*result_hi = static_cast<num64>(result >> 64);
}

FORCEINLINE void sub128(num64 a_lo, num64 a_hi, num64 b_lo, num64 b_hi, num64* result_lo, num64* result_hi)
{
	const num128 result = ((static_cast<num128>(a_hi) << 64) + a_lo) - ((static_cast<num128>(b_hi) << 64) + b_lo);
	*result_lo = static_cast<num64>(result);
	*result_hi = static_cast<num64>(result >> 64);
}

FORCEINLINE byte leq128(num64 a_lo, num64 a_hi, num64 b_lo, num64 b_hi)
{
	return (static_cast<__int128>(((static_cast<num128>(a_hi) << 64) + a_lo) - ((static_cast<num128>(b_hi) << 64) + b_lo)) <= 0) ? 1 : 0;
}

FORCEINLINE byte less128(num64 a_lo, num64 a_hi, num64 b_lo, num64 b_hi)
{
	return (static_cast<__int128>(((static_cast<num128>(a_hi) << 64) + a_lo) - ((static_cast<num128>(b_hi) << 64) + b_lo)) < 0) ? 1 : 0;
}

FORCEINLINE void shl128(num64& lo, num64& hi, unsigned char count)
{
	num128 t = (static_cast<num128>(hi) << 64) + lo;
	t <<= count;
	lo = static_cast<num64>(t);
	hi = static_cast<num64>(t >> 64);
}

FORCEINLINE void shr128(num64& lo, num64& hi, unsigned char count)
{
	num128 t = (static_cast<num128>(hi) << 64) + lo;
	t >>= count;
	lo = static_cast<num64>(t);
	hi = static_cast<num64>(t >> 64);
}

#include "num128.h"

FORCEINLINE num64 LowWord(const num128& a) { return static_cast<num64>(a); }
FORCEINLINE num64 HighWord(const num128& a) { return static_cast<num64>(a >> 64); }

FORCEINLINE num128 CombineNum128(num64 _lo, num64 _hi)
{
	return (static_cast<num128>(_hi) << 64) + _lo;
}

FORCEINLINE double Num128ToDouble(const num128 a) { return static_cast<double>(a); }
