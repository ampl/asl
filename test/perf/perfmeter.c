/* Portable time and memory meters for ASL performance drivers (see
 * perfmeter.h).  Windows: QueryPerformanceCounter, GetProcessTimes,
 * GetProcessMemoryInfo, HeapWalk of the process heap (the UCRT malloc
 * heap since Visual Studio 2015).  Linux: clock_gettime, getrusage
 * (ru_maxrss in KB), /proc/self/status, mallinfo2 (glibc 2.33+).
 * macOS: clock_gettime (CLOCK_MONOTONIC_RAW), getrusage (ru_maxrss in bytes), task_info,
 * malloc_zone_statistics.
 */
#if !defined(_WIN32) && !defined(__APPLE__) && !defined(_GNU_SOURCE)
#define _GNU_SOURCE	/* clock_gettime under -std=c99 (glibc) */
#endif
#include "perfmeter.h"

#ifdef _WIN32
#include <windows.h>
#include <psapi.h>

 double
perf_wall(void)
{
	static double tick;
	LARGE_INTEGER c;
	if (!tick) {
		LARGE_INTEGER f;
		QueryPerformanceFrequency(&f);
		tick = 1. / (double)f.QuadPart;
		}
	QueryPerformanceCounter(&c);
	return (double)c.QuadPart * tick;
	}

/* FILETIME counts 100 ns units */
 static double
ft_sec(FILETIME t)
{
	ULARGE_INTEGER u;
	u.LowPart = t.dwLowDateTime;
	u.HighPart = t.dwHighDateTime;
	return (double)u.QuadPart * 1e-7;
	}

 double
perf_cpu(void)
{
	FILETIME c, e, k, u;
	if (!GetProcessTimes(GetCurrentProcess(), &c, &e, &k, &u))
		return -1.;
	return ft_sec(k) + ft_sec(u);
	}

/* Sum of the busy blocks of the process heap.  Not for timed sections:
 * it walks every block (a few ms per 10^5 blocks). */
 static double
heap_live(void)
{
	HANDLE h = GetProcessHeap();
	PROCESS_HEAP_ENTRY e;
	double s = 0.;
	if (!HeapLock(h))
		return -1.;
	e.lpData = NULL;
	while (HeapWalk(h, &e))
		if (e.wFlags & PROCESS_HEAP_ENTRY_BUSY)
			s += (double)e.cbData;
	HeapUnlock(h);
	return s;
	}

 void
perf_mem(PerfMem *m, int walk_heap)
{
	PROCESS_MEMORY_COUNTERS_EX pc;
	m->peak_rss = m->peak_commit = m->cur_private = m->heap_live = -1.;
	if (GetProcessMemoryInfo(GetCurrentProcess(),
			(PROCESS_MEMORY_COUNTERS*)&pc, sizeof(pc))) {
		m->peak_rss = (double)pc.PeakWorkingSetSize;
		m->peak_commit = (double)pc.PeakPagefileUsage;
		m->cur_private = (double)pc.PrivateUsage;
		}
	if (walk_heap)
		m->heap_live = heap_live();
	}

 const char *
perf_platform(void) { return "windows"; }

#else /* POSIX */
#include <time.h>
#include <sys/resource.h>
#include <stdio.h>
#ifdef __APPLE__
#include <mach/mach.h>
#include <malloc/malloc.h>
#elif defined(__GLIBC__)
#include <malloc.h>
#endif

 double
perf_wall(void)
{
	struct timespec t;
#ifdef __APPLE__
	/* CLOCK_MONOTONIC has microsecond resolution on macOS; the raw */
	/* clock has nanoseconds (one call on a small model is below 1 us) */
	clock_gettime(CLOCK_MONOTONIC_RAW, &t);
#else
	clock_gettime(CLOCK_MONOTONIC, &t);
#endif
	return t.tv_sec + 1e-9 * t.tv_nsec;
	}

 double
perf_cpu(void)
{
	struct timespec t;
	if (clock_gettime(CLOCK_PROCESS_CPUTIME_ID, &t))
		return -1.;
	return t.tv_sec + 1e-9 * t.tv_nsec;
	}

 static double
cur_rss(void)
{
#ifdef __APPLE__
	mach_task_basic_info_data_t ti;
	mach_msg_type_number_t n = MACH_TASK_BASIC_INFO_COUNT;
	if (task_info(mach_task_self(), MACH_TASK_BASIC_INFO,
			(task_info_t)&ti, &n) != KERN_SUCCESS)
		return -1.;
	return (double)ti.resident_size;
#else
	FILE *f = fopen("/proc/self/status", "r");
	char line[256];
	double kb = -1.;
	if (!f)
		return -1.;
	while (fgets(line, sizeof line, f))
		if (sscanf(line, "VmRSS: %lf", &kb) == 1)
			break;
	fclose(f);
	return kb < 0 ? -1. : kb * 1024.;
#endif
	}

 void
perf_mem(PerfMem *m, int walk_heap)
{
	struct rusage ru;
	m->peak_rss = m->peak_commit = m->heap_live = -1.;
	if (!getrusage(RUSAGE_SELF, &ru))
#ifdef __APPLE__
		m->peak_rss = (double)ru.ru_maxrss;		/* bytes */
#else
		m->peak_rss = (double)ru.ru_maxrss * 1024.;	/* KB */
#endif
	m->cur_private = cur_rss();
	if (!walk_heap)
		return;
#ifdef __APPLE__
	{
	malloc_statistics_t st;
	malloc_zone_statistics(NULL, &st);
	m->heap_live = (double)st.size_in_use;
	}
#elif defined(__GLIBC__) && (__GLIBC__ > 2 || __GLIBC_MINOR__ >= 33)
	{
	struct mallinfo2 mi = mallinfo2();
	m->heap_live = (double)(mi.uordblks + mi.hblkhd);
	}
#endif
	}

 const char *
perf_platform(void)
{
#ifdef __APPLE__
	return "macos";
#else
	return "linux";
#endif
	}
#endif /* _WIN32 */
