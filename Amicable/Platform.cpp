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
