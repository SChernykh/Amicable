#include "stdafx.h"
#include "Platform.h"

// Platform/compiler-dependent code must be here

#ifdef _MSC_VER // MSVC & Windows

#pragma section("udiv128", read, execute)
__declspec(allocate("udiv128"))
static const unsigned char MachineCode[] =
{
	// udiv128
	0x48, 0x89, 0xD0, // mov rax,rdx
	0x48, 0x89, 0xCA, // mov rdx,rcx
	0x49, 0xF7, 0xF0, // div r8
	0x49, 0x89, 0x11, // mov [r9],rdx
	0xC3,             // ret
	0x90, 0x90, 0x90,

	// udiv128_noremainder
	0x48, 0x89, 0xC8, // mov rax,rcx
	0x49, 0xF7, 0xF0, // div r8
	0xC3,             // ret
	0x90, 0x90, 0x90,
	0x90, 0x90, 0x90,
	0x90, 0x90, 0x90,

	// mulmod64
	0x48, 0x89, 0xC8, // mov rax,rcx
	0x48, 0xF7, 0xE2, // mul rdx
	0x49, 0xF7, 0xF0, // div r8
	0x48, 0x89, 0xD0, // mov rax,rdx
	0xC3,             // ret
	0x90, 0x90, 0x90,
};

num64 (*udiv128)(num64 numhi, num64 numlo, num64 den, num64* rem) = (num64(*)(num64, num64, num64, num64*))((const unsigned char*)MachineCode);
num64 (*udiv128_noremainder)(num64 numlo, num64 numhi, num64 den) = (num64(*)(num64, num64, num64))(((const unsigned char*)MachineCode) + 16);
num64 (*mulmod64)(num64 a, num64 b, num64 n) = (num64 (*)(num64, num64, num64))(((const unsigned char*) MachineCode) + 32);

#endif

#if defined(__riscv) && (__riscv_xlen == 64) && defined(__linux__)

#include <sys/syscall.h>
#include <unistd.h>

unsigned long long RiscvExtensions()
{
	struct { long long key; unsigned long long value; } probe = { 4, 0 }; // RISCV_HWPROBE_KEY_IMA_EXT_0
	return ((syscall(258, &probe, 1UL, 0UL, nullptr, 0U) == 0) && (probe.key == 4)) ? probe.value : 0; // riscv_hwprobe
}

#endif

#ifdef AMICABLE_RISCV_BITSCAN

const unsigned char g_bitIndex[64] =
{
	0, 1, 48, 2, 57, 49, 28, 3, 61, 58, 50, 42, 38, 29, 17, 4, 62, 55, 59, 36, 53, 51, 43, 22, 45, 39, 33, 30, 24, 18, 12, 5,
	63, 47, 56, 27, 60, 41, 37, 16, 54, 35, 52, 21, 44, 32, 23, 11, 46, 26, 40, 15, 34, 20, 31, 10, 25, 14, 19, 9, 13, 8, 7, 6,
};

// (set before main; scans before that use the portable code)
#ifdef AMICABLE_RISCV_ZBB_CODE
bool g_riscvZbb = (RiscvExtensions() & 16) != 0;
#else
bool g_riscvZbb = false;
#endif

#endif

#ifdef __linux__
#include <stdio.h>
#include <unistd.h>
#endif
#if defined(_WIN32)
#include <windows.h>
#elif defined(__APPLE__)
#include <sys/sysctl.h>
#elif defined(__x86_64__)
#include <cpuid.h>

namespace
{
	// The L1 data cache of the CPU that runs this thread (CPUID leaf 4, AMD: leaf 0x8000001D in the same format, or leaf 0x80000005)
	unsigned int L1DataCacheCPUID()
	{
		unsigned int a = 0, b = 0, c = 0, d = 0;
		for (const unsigned int leaf : { 4U, 0x8000001DU })
		{
			if (__get_cpuid_max(leaf & 0x80000000U, nullptr) < leaf)
			{
				continue;
			}
			for (unsigned int i = 0; i < 16; ++i)
			{
				__cpuid_count(leaf, i, a, b, c, d);
				const unsigned int type = a & 31; // 1 = data, 3 = unified
				if (type == 0)
				{
					break;
				}
				if (((type == 1) || (type == 3)) && (((a >> 5) & 7) == 1))
				{
					// ways * partitions * line size * sets
					return ((b >> 22) + 1) * (((b >> 12) & 1023) + 1) * ((b & 4095) + 1) * (c + 1);
				}
			}
		}
		if (__get_cpuid_max(0x80000000U, nullptr) >= 0x80000005U)
		{
			__cpuid(0x80000005U, a, b, c, d);
			return (c >> 24) * 1024;
		}
		return 0;
	}
}
#endif

unsigned int L1DataCacheSize()
{
#if defined(_WIN32)
	// (the caches of the processor group of this thread)
	DWORD bytes = 0;
	GetLogicalProcessorInformation(nullptr, &bytes);
	std::vector<SYSTEM_LOGICAL_PROCESSOR_INFORMATION> info(bytes / sizeof(SYSTEM_LOGICAL_PROCESSOR_INFORMATION) + 1);
	bytes = static_cast<DWORD>(info.size() * sizeof(SYSTEM_LOGICAL_PROCESSOR_INFORMATION));
	if (!GetLogicalProcessorInformation(info.data(), &bytes))
	{
		return 0;
	}
	unsigned int result = 0;
	for (size_t i = 0; i < bytes / sizeof(SYSTEM_LOGICAL_PROCESSOR_INFORMATION); ++i)
	{
		const SYSTEM_LOGICAL_PROCESSOR_INFORMATION& e = info[i];
		if ((e.Relationship == RelationCache) && (e.Cache.Level == 1) && ((e.Cache.Type == CacheData) || (e.Cache.Type == CacheUnified)) && e.Cache.Size)
		{
			if (!result || (e.Cache.Size < result))
			{
				result = e.Cache.Size;
			}
		}
	}
	return result;
#elif defined(__APPLE__)
	long long size = 0;
	size_t len = sizeof(size);
	return ((sysctlbyname("hw.l1dcachesize", &size, &len, nullptr, 0) == 0) && (size > 0)) ? static_cast<unsigned int>(size) : 0;
#else
	unsigned int result = 0;
#ifdef __linux__
	// /sys/devices/system/cpu/cpuN/cache/indexM: level, type (Data, Instruction, Unified) and size ("32K")
	for (unsigned int cpu = 0; cpu < 4096; ++cpu)
	{
		char path[96];
		snprintf(path, sizeof(path), "/sys/devices/system/cpu/cpu%u", cpu);
		if (access(path, F_OK) != 0)
		{
			break;
		}
		for (unsigned int index = 0; index < 8; ++index)
		{
			int level = 0;
			char type[16] = "";
			unsigned int size = 0;
			char unit = 0;
			snprintf(path, sizeof(path), "/sys/devices/system/cpu/cpu%u/cache/index%u/level", cpu, index);
			FILE* f = fopen(path, "r");
			if (!f)
			{
				break;
			}
			const bool hasLevel = (fscanf(f, "%d", &level) == 1);
			fclose(f);
			if (!hasLevel || (level != 1))
			{
				continue;
			}
			snprintf(path, sizeof(path), "/sys/devices/system/cpu/cpu%u/cache/index%u/type", cpu, index);
			f = fopen(path, "r");
			if (f)
			{
				if (fscanf(f, "%15s", type) != 1)
				{
					type[0] = 0;
				}
				fclose(f);
			}
			if ((type[0] != 'D') && (type[0] != 'U'))
			{
				continue;
			}
			snprintf(path, sizeof(path), "/sys/devices/system/cpu/cpu%u/cache/index%u/size", cpu, index);
			f = fopen(path, "r");
			if (f)
			{
				if (fscanf(f, "%u%c", &size, &unit) < 1)
				{
					size = 0;
				}
				fclose(f);
			}
			size *= (unit == 'M') ? 1048576U : ((unit == 'K') ? 1024U : 1U);
			if (size && (!result || (size < result)))
			{
				result = size;
			}
		}
	}
#endif
#if defined(__x86_64__)
	if (!result)
	{
		result = L1DataCacheCPUID();
	}
#endif
	return result;
#endif
}
