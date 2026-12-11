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

#define sprintf_s sprintf
#define strcat_s strcat

#ifdef _WIN32
#define PAUSE YieldProcessor
#else
#define PAUSE __builtin_ia32_pause
#endif

template <typename T, num64 N> char(*ArraySizeHelper(T(&)[N]))[N];
#undef ARRAYSIZE // (winnt.h has one)
#define ARRAYSIZE(A) (sizeof(*ArraySizeHelper(A)))

#ifndef _WIN32 // (MinGW-w64 has these)
typedef unsigned long DWORD;
typedef long long __int64;

FORCEINLINE void _BitScanReverse64(unsigned long* index, unsigned long long mask)
{
	*index = static_cast<unsigned long>(63 - __builtin_clzll(mask));
}

FORCEINLINE void _BitScanForward64(unsigned long* index, unsigned long long mask)
{
	*index = static_cast<unsigned long>(__builtin_ctzll(mask));
}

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

#if defined(__x86_64__) || defined(_M_X64)
#include <cpuid.h>
#endif

#include <time.h>
#include <limits.h>
#include <sys/types.h>
#include <sys/stat.h>
#include <fcntl.h>
#ifndef _WIN32
#include <sys/mman.h>
#include <sys/resource.h>
#include <unistd.h>
#include <semaphore.h>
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

// (Platform.cpp, as with MSVC)
num64 SetHighestTimerResolution();
void SetTimerResoluion(const num64 res);
void HiResSleep(const double ms);

class Semaphore
{
public:
	FORCEINLINE Semaphore() : mySemaphore(CreateSemaphore(nullptr, 0, 1, nullptr)) {}
	FORCEINLINE ~Semaphore() { CloseHandle(mySemaphore); }

	FORCEINLINE bool Signal() { return (ReleaseSemaphore(mySemaphore, 1, nullptr) != 0); }
	FORCEINLINE bool Wait() { return (WaitForSingleObject(mySemaphore, INFINITE) == WAIT_OBJECT_0);  }

private:
	HANDLE mySemaphore;
};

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

FORCEINLINE num64 SetHighestTimerResolution() { return 0; }
FORCEINLINE void SetTimerResoluion(const num64) {}
FORCEINLINE void HiResSleep(const double ms)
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

// Unnamed (sem_init) where it exists: a named one needs a name in /dev/shm, which snap's confinement refuses (errno 13).
// macOS has only named semaphores.
class Semaphore
{
public:
	Semaphore();
#ifdef __APPLE__
	FORCEINLINE ~Semaphore() { sem_close(mySemaphore); sem_unlink(myName); }
#else
	FORCEINLINE ~Semaphore() { sem_destroy(mySemaphore); }
#endif

	FORCEINLINE bool Signal() { return (sem_post(mySemaphore) == 0); }

	FORCEINLINE bool Wait()
	{
		while (sem_wait(mySemaphore))
		{
			if (errno == EINTR)
			{
				errno = 0;
			}
			else
			{
				return false;
			}
		}
		return true;
	}

private:
#ifdef __APPLE__
	char myName[NAME_MAX];
#else
	sem_t myUnnamed;
#endif
	sem_t* mySemaphore;
};

FORCEINLINE void* AllocateSystemMemory(num64 size, bool is_executable)
{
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
	const unsigned __int128 result = static_cast<unsigned __int128>(a) * b;
	*h = static_cast<num64>(result >> 64);
	return static_cast<num64>(result);
}

FORCEINLINE num64 udiv128(num64 numhi, num64 numlo, num64 den, num64* rem)
{
	const unsigned __int128 n = (static_cast<unsigned __int128>(numhi) << 64) + numlo;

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
	return (static_cast<unsigned __int128>(a) * b) % n;
}

FORCEINLINE void add128(num64 a_lo, num64 a_hi, num64 b_lo, num64 b_hi, num64* result_lo, num64* result_hi)
{
	const unsigned __int128 result = ((static_cast<unsigned __int128>(a_hi) << 64) + a_lo) + ((static_cast<unsigned __int128>(b_hi) << 64) + b_lo);
	*result_lo = static_cast<num64>(result);
	*result_hi = static_cast<num64>(result >> 64);
}

FORCEINLINE void sub128(num64 a_lo, num64 a_hi, num64 b_lo, num64 b_hi, num64* result_lo, num64* result_hi)
{
	const unsigned __int128 result = ((static_cast<unsigned __int128>(a_hi) << 64) + a_lo) - ((static_cast<unsigned __int128>(b_hi) << 64) + b_lo);
	*result_lo = static_cast<num64>(result);
	*result_hi = static_cast<num64>(result >> 64);
}

FORCEINLINE byte leq128(num64 a_lo, num64 a_hi, num64 b_lo, num64 b_hi)
{
	return (static_cast<__int128>(((static_cast<unsigned __int128>(a_hi) << 64) + a_lo) - ((static_cast<unsigned __int128>(b_hi) << 64) + b_lo)) <= 0) ? 1 : 0;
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
	unsigned __int128 t = (static_cast<unsigned __int128>(hi) << 64) + lo;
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
