/* Portable time and memory meters for ASL performance drivers.
 *
 * Times: wall (monotonic, high resolution) and CPU of the whole process
 * (all threads), in seconds.  Memory: the process-wide high-water marks
 * the operating system keeps (they only grow; one model and reader per
 * process gives that reader's peak), the current private usage, and the
 * bytes the C heap holds now (live allocations), in bytes.  A value the
 * platform does not provide is reported as -1.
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
