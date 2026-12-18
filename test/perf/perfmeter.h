/* Portable time and memory meters for ASL performance drivers.
 *
 * Times: wall (monotonic, high resolution) and CPU of the whole process
 * (all threads), in seconds.  Memory: the process-wide high-water marks
 * the operating system keeps (they only grow; one model and reader per
 * process gives that reader's peak), the current private usage, and the
 * bytes the C heap holds now (live allocations), in bytes.  A value the
 * platform does not provide is reported as -1.
 *
 * Caveats, so that values are compared only within one platform:
 * - process CPU time on Windows has the scheduler's resolution (about
 *   15.6 ms), so it suits whole timed sections, not single calls;
 * - peak_rss and cur_private depend on what the system trims or shares
 *   (Linux and macOS: resident set, shared pages included); the heap
 *   and commit counts are steadier;
 * - heap_live counts what the C library's malloc holds: on Windows the
 *   blocks of the process heap (the UCRT heap; other heaps are not
 *   counted), on Linux mallinfo2 (glibc 2.33 and later, else -1), on
 *   macOS all malloc zones.  Each counts its own overhead, so
 *   the values differ between platforms for the same allocations;
 * - perf_mem with walk_heap walks the heap (Windows) and takes
 *   milliseconds on large models: call it outside timed sections.
 */
#ifndef PERFMETER_H
#define PERFMETER_H

typedef struct PerfMem {
	double peak_rss;	/* peak resident set (Windows: working set) */
	double peak_commit;	/* peak private commit (Windows only) */
	double cur_private;	/* current private usage (commit / RSS) */
	double heap_live;	/* bytes in live heap blocks, now */
	} PerfMem;

double perf_wall(void);	/* seconds since an arbitrary origin */
double perf_cpu(void);	/* process CPU (user + system), seconds */
void perf_mem(PerfMem *m, int walk_heap);	/* walk_heap: fill heap_live */
const char *perf_platform(void);

#endif /* PERFMETER_H */
