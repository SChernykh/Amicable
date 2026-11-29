#include "stdafx.h"
#include "PrimeTables.h"
#include "Engine.h"
#include "RangeGen.h"
#include "PGO_Helper.h"
#include "Tests.h"
#include "RangeSieve.h"

double boinc_process_cpu_time_correction = 0.0;

PRAGMA_WARNING(push, 1)
PRAGMA_WARNING(disable : 4091 4917 4625 4626 5026 5027)
#include <boinc_api.h>
#include <diagnostics.h>
PRAGMA_WARNING(pop)

#if defined(_MSC_VER) && (_MSC_VER >= 1400)
void AppInvalidParameterHandler(const wchar_t* /*expression*/, const wchar_t* /*function*/, const wchar_t* /*file*/, unsigned int /*line*/, uintptr_t /*pReserved*/)
{
	DebugBreak();
}
#endif

// Reads the numbers of the output file. Returns false after an error message if the file is damaged or can't be read.
static bool ReadOutputFile(FILE* f, std::vector<num128>& numbers)
{
	numbers.clear();
	if (!f)
	{
		std::cerr << "Error: the output file could not be opened" << std::endl;
		return false;
	}

	// No number has more digits than the search limit
	char limit_buf[40];
	const size_t max_digits = strlen(itoa128(SearchLimit::value, limit_buf, sizeof(limit_buf)));

	num128 m = 0;
	size_t digits = 0;
	num64 line = 1;
	num64 offset = 0;
	num64 zero_bytes = 0;
	std::stringstream damage;

	rewind(f);

	char block[4096];
	size_t n;
	do
	{
		n = fread(block, 1, sizeof(block), f);
		for (size_t i = 0; i < n; ++i, ++offset)
		{
			const char c = block[i];
			if (c == '\0')
			{
				++zero_bytes;
			}
			if (!damage.str().empty())
			{
				// Only the zero bytes are counted after the first damaged place
				continue;
			}

			const bool is_digit = (c >= '0') && (c <= '9');
			if (is_digit && (digits < max_digits) && ((digits > 0) || (c != '0')))
			{
				m = m * 10 + static_cast<num64>(c - '0');
				++digits;
			}
			else if ((c == '\n') && (digits > 0))
			{
				numbers.push_back(m);
				m = 0;
				digits = 0;
				++line;
			}
			else
			{
				damage << "line " << line << ", offset " << offset << ": ";
				if (is_digit)
				{
					damage << ((digits > 0) ? "too many digits" : "a number that starts with 0");
				}
				else if (c == '\n')
				{
					damage << "an empty line";
				}
				else
				{
					damage << "byte value " << static_cast<unsigned int>(static_cast<unsigned char>(c)) << " instead of a digit or a line end";
				}
			}
		}
	} while (n == sizeof(block));

	if (ferror(f))
	{
		std::cerr << "Error: the output file could not be read" << std::endl;
		numbers.clear();
		return false;
	}
	if (damage.str().empty() && (digits > 0))
	{
		damage << "line " << line << ": no line end at the end of the file";
	}
	if (!damage.str().empty())
	{
		std::cerr << "Error: the output file is damaged (" << damage.str() << "; the file has " << offset << " bytes, " << zero_bytes << " of them zero)" << std::endl;
		numbers.clear();
		return false;
	}
	return true;
}

int main(int argc, char* argv[])
{
#if defined(_MSC_VER) && (_MSC_VER >= 1400)
	_set_invalid_parameter_handler(AppInvalidParameterHandler);
#endif

	if (!TestNum128Division())
	{
		std::cerr << "128 bit division test failed" << std::endl;
		return 1;
	}

	BOINC_OPTIONS options;
	boinc_options_defaults(options);
	options.multi_thread = true;

	boinc_init_diagnostics(BOINC_DIAG_REDIRECTSTDERR | BOINC_DIAG_TRACETOSTDERR);

	const int boinc_init_result = boinc_init_options(&options);
	if (boinc_init_result)
	{
		char buf[256];
		fprintf(stderr, "%s boinc_init returned %d\n", boinc_msg_prefix(buf, sizeof(buf)), boinc_init_result);
		exit(boinc_init_result);
	}

	boinc_fraction_done(0.0);

	char* startFrom = nullptr;
	char* stopAt = nullptr;
	unsigned int largestPrimePower = 1;
	num64 startPrime = 0;
	num64 primeLimit = 0;

	// Parse command line parameters
	for (int i = 1; i < argc; ++i)
	{
		if (strcmp(argv[i], "/bench") == 0)
		{
			g_PrintNumbers = false;
		}

		if (strcmp(argv[i], "/nosieve") == 0)
		{
			g_UseRangeSieve = false;
		}

		if (strcmp(argv[i], "/instrument") == 0)
		{
			// Quickly generate profile data for all hot (most used) code paths
			PrimeTablesInit(LowWord(SearchLimit::value / 1000000), SearchLimit::SafeLimit, nullptr);
			ProfileGuidedOptimization_Instrument();
			return 0;
		}

		// "/test_nolinear": /test without the candidates of the linear search (the large primes stage, ~24 GB of memory at 10^22): the prime
		// tables as for a range search (up to the main prime table bound), and no amicable candidates test
		if ((strcmp(argv[i], "/test") == 0) || (strcmp(argv[i], "/test_nolinear") == 0))
		{
			const bool linear = (strcmp(argv[i], "/test") == 0);
			if (linear)
			{
				PrimeTablesInit(SearchLimit::LinearLimit, SearchLimit::SafeLimit, nullptr);
			}
			else
			{
				PrimeTablesInit(0, SearchLimit::SafeLimit, "");
			}
			g_PrintNumbers = false;

			std::cout << "Testing CheckPair()...";
			flush(std::cout);
			if (!TestCheckPair())
			{
				std::cerr << "CheckPair() test failed" << std::endl;
				return 1;
			}
			// (the regression tests of 2026-11-08 both run, so that a failure of the first doesn't hide the second)
			std::cout << "done" << std::endl << "Testing CheckPair() with the cofactor q^e, sigma(q^e) >= 2^64...";
			flush(std::cout);
			const bool powerCofactorOk = TestCheckPairPowerCofactor();
			std::cout << (powerCofactorOk ? "done" : "FAILED") << std::endl << "Testing OverAbundant() with products above 2^128...";
			flush(std::cout);
			const bool overAbundantOk = TestOverAbundantExact();
			if (!powerCofactorOk)
			{
				std::cerr << "CheckPair() cofactor q^e test failed" << std::endl;
				return 6;
			}
			if (!overAbundantOk)
			{
				std::cerr << "OverAbundant() test failed" << std::endl;
				return 7;
			}
			std::cout << "done" << std::endl << "Testing CheckPair() with a cofactor of 2^64 or more that must be prime...";
			flush(std::cout);
			if (!TestCheckPairLargePrimeCofactor())
			{
				std::cerr << "CheckPair() large prime cofactor test failed" << std::endl;
				return 8;
			}
			if (linear)
			{
				std::cout << "done" << std::endl << "Testing amicable candidates...";
				flush(std::cout);
				if (!TestAmicableCandidates())
				{
					std::cerr << "Amicable candidates test failed" << std::endl;
					return 2;
				}
			}
			std::cout << "done" << std::endl << "Testing MaximumSumOfDivisors3()...";
			flush(std::cout);
			if (!TestMaximumSumOfDivisors3())
			{
				std::cerr << "MaximumSumOfDivisors3() test failed" << std::endl;
				return 3;
			}
			std::cout << "done" << std::endl << "Testing primesieve...";
			flush(std::cout);
			if (!TestPrimeSieve())
			{
				std::cerr << "primesieve test failed" << std::endl;
				return 4;
			}
			std::cout << "done" << std::endl << "Testing range sieve...";
			flush(std::cout);
			if (!TestRangeSieve())
			{
				std::cerr << "Range sieve test failed" << std::endl;
				return 5;
			}
			std::cout << "done" << std::endl << "All tests passed" << std::endl;
			return 0;
		}

		if ((strcmp(argv[i], "/from") == 0) && (i + 1 < argc))
		{
			startFrom = argv[++i];
		}

		if ((strcmp(argv[i], "/to") == 0) && (i + 1 < argc))
		{
			stopAt = argv[++i];
		}

		if (((strcmp(argv[i], "/largest_prime_power") == 0) || (strcmp(argv[i], "/lpp") == 0)) && (i + 1 < argc))
		{
			largestPrimePower = static_cast<unsigned int>(atoi(argv[++i]));
			if (largestPrimePower < 1)
			{
				largestPrimePower = 1;
			}
			if (largestPrimePower > MaxLargestPrimePower)
			{
				largestPrimePower = MaxLargestPrimePower;
			}
		}

		// testing: /lpp 2 and 3 with the code of k >= 4
		if (strcmp(argv[i], "/lpp_generic") == 0)
		{
			g_LppGeneric = true;
		}

		if (((strcmp(argv[i], "/large_primes_range") == 0) || (strcmp(argv[i], "/lpr") == 0)) && (i + 2 < argc))
		{
			startPrime = StrToNumber(argv[++i]);
			primeLimit = StrToNumber(argv[++i]);
		}

		if ((strcmp(argv[i], "/task_size") == 0) && (i + 1 < argc))
		{
			RangeGen::total_numbers_to_check = atof(argv[++i]);
		}

		// testing: the vector code of the range sieve scan (0 = SSE2, 1 = AVX2, 2 = AVX-512; at most what the CPU supports). ARM64: 0 = the
		// portable code, 1 = NEON. RISC-V: 0 = the portable code, 1 = the vector extension
		if ((strcmp(argv[i], "/sieve_scan") == 0) && (i + 1 < argc))
		{
			g_RangeSieveScanLevel = atoi(argv[++i]);
		}

		// testing: the band sieve of the near-degenerate ranges (0 = off)
		if ((strcmp(argv[i], "/sieve_band") == 0) && (i + 1 < argc))
		{
			g_RangeSieveBand = atoi(argv[++i]);
		}
		if ((strcmp(argv[i], "/sieve_band_min") == 0) && (i + 1 < argc))
		{
			g_RangeSieveBandMinSpanLog2 = atoi(argv[++i]);
		}

		// testing: the layout of the range sieve (30 or 210)
		if ((strcmp(argv[i], "/sieve_layout") == 0) && (i + 1 < argc))
		{
			g_RangeSieveLayout = atoi(argv[++i]);
		}

		// testing: the entries per row of the range sieve (6144 or 8192)
		if ((strcmp(argv[i], "/sieve_row") == 0) && (i + 1 < argc))
		{
			g_RangeSieveRow = atoi(argv[++i]);
		}

		// testing: force the depth tier of the range sieve (0..5)
		if ((strcmp(argv[i], "/sieve_tier") == 0) && (i + 1 < argc))
		{
			g_RangeSieveTierOverride = atoi(argv[++i]);
		}

		// testing: the deepest tier for each class of the window height W (8 comma-separated values)
		if ((strcmp(argv[i], "/sieve_wtiers") == 0) && (i + 1 < argc))
		{
			const char* s = argv[++i];
			for (unsigned int k = 0; (k < 8) && *s; ++k)
			{
				g_RangeSieveMaxTierByW[k] = atoi(s);
				while (*s && (*s != ','))
				{
					++s;
				}
				if (*s == ',')
				{
					++s;
				}
			}
		}
	}

	PrimeTablesInit(startPrime, primeLimit, stopAt);

	APP_INIT_DATA aid;
	boinc_get_init_data(aid);

	std::string resolved_name;
	const int boinc_resolve_result = boinc_resolve_filename_s("output.txt", resolved_name);
	if (boinc_resolve_result)
	{
		char buf[256];
		fprintf(stderr, "%s boinc_resolve_filename returned %d\n", boinc_msg_prefix(buf, sizeof(buf)), boinc_resolve_result);
		exit(boinc_resolve_result);
	}

	g_outputFile = boinc_fopen(resolved_name.c_str(), "ab+");
	{
		std::vector<num128> numbers;
		if (!ReadOutputFile(g_outputFile, numbers))
		{
			boinc_finish(-1);
			return -1;
		}
		fseek(g_outputFile, 0, SEEK_END);
	}
	RangeGen::Run(static_cast<num64>(ceil(aid.ncpus)), startFrom, stopAt, largestPrimePower, startPrime, primeLimit);
	RangeSievePrintStats();
#ifdef RANGE_SIEVE_VERIFY
	std::cerr << "Range sieve verification: " << g_RangeSieveVerifyCount << " sums checked, " << g_RangeSieveVerifyErrors << " mismatches" << std::endl;
#endif

	// Now sort all numbers found so far
	std::vector<num128> found_numbers;
	const bool output_ok = ReadOutputFile(g_outputFile, found_numbers);
	fclose(g_outputFile);
	if (!output_ok)
	{
		boinc_finish(-1);
		return -1;
	}

	std::sort(found_numbers.begin(), found_numbers.end());

	// Remove all duplicates
	found_numbers.erase(std::unique(found_numbers.begin(), found_numbers.end()), found_numbers.end());

	// And write remaining sorted numbers back to the output file.
	// They go to a temporary file that then takes the place of the output file in one step: a process that is stopped here leaves
	// either the old file or the new one. (The output file was truncated and written again. Stopped in between and started again,
	// the app went on from the checkpoint, which is still there, and the numbers found before it were lost.)
	const std::string tmp_name = resolved_name + ".tmp";
	bool replaced = false;
	FILE* tmp_file = boinc_fopen(tmp_name.c_str(), "wb");
	if (tmp_file)
	{
		bool written = true;
		for (num128 m : found_numbers)
		{
			char buf[40];
			if (fprintf(tmp_file, "%s\n", itoa128(m, buf, sizeof(buf))) < 0)
			{
				written = false;
			}
		}
		if (fclose(tmp_file) != 0)
		{
			written = false;
		}
		replaced = written && (boinc_rename(tmp_name.c_str(), resolved_name.c_str()) == 0);
		if (!replaced)
		{
			boinc_delete_file(tmp_name.c_str());
		}
	}
	if (!replaced)
	{
		// The temporary file could not be written or could not take the place of the output file: the old way
		g_outputFile = boinc_fopen(resolved_name.c_str(), "wb");
		for (num128 m : found_numbers)
		{
			char buf[40];
			fprintf(g_outputFile, "%s\n", itoa128(m, buf, sizeof(buf)));
		}
		fclose(g_outputFile);
	}

	boinc_finish(0);
	return 0;
}
