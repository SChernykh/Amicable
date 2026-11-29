#pragma once

// Platform/compiler-dependent code must be here

#ifdef _MSC_VER
#include "Platform_MSVC_Windows.h"
#elif __GNUG__
#include "Platform_GCC_Linux.h"
#else
static_assert(false, "This compiler is not supported");
#endif

// The smallest L1 data cache of the CPUs in bytes, 0 if the system doesn't tell
unsigned int L1DataCacheSize();

// x86-64 (SSE2 included): the SIMD code paths (AVX2 and AVX-512 chosen at runtime by CPUID). ARM64: NEON (every ARM64 CPU has it).
// RISC-V on Linux: the vector extension, chosen at runtime (GCC 14 or Clang 18 for its functions). Other architectures only compile
// the portable code; AMICABLE_PORTABLE selects it everywhere (to test it).
#if (defined(__x86_64__) || defined(_M_X64)) && !defined(AMICABLE_PORTABLE)
#define AMICABLE_X64 1
#else
#define AMICABLE_X64 0
#endif

#if (defined(__aarch64__) || defined(_M_ARM64)) && !defined(AMICABLE_PORTABLE)
#define AMICABLE_NEON 1
#else
#define AMICABLE_NEON 0
#endif

#if defined(__riscv) && (__riscv_xlen == 64) && defined(__linux__) && !defined(AMICABLE_PORTABLE) && (defined(__clang__) ? (__clang_major__ >= 18) : (__GNUC__ >= 14))
#define AMICABLE_RVV 1
#else
#define AMICABLE_RVV 0
#endif

// A fast monotonic counter for shares of time (the time stamp counter on x86-64, steady_clock elsewhere)
#if AMICABLE_X64
FORCEINLINE num64 ReadCycleCounter()
{
	return __rdtsc();
}
#else
#include <chrono>
FORCEINLINE num64 ReadCycleCounter()
{
	return static_cast<num64>(std::chrono::steady_clock::now().time_since_epoch().count());
}
#endif
