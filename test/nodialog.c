/* Windows: no dialog boxes when a test program crashes or aborts.
 *
 * Linked into every checker (CMakeLists.txt, aslTestChecker).  Without
 * it, a crash (access violation, heap corruption) or abort() can open a
 * Windows Error Reporting or C runtime dialog that waits for a click:
 * unattended runs then wait for the test timeout, and a person at the
 * machine gets one window per failing test.  With it, the program ends
 * at once with its exit code (ctest reports it as a failure), and the
 * runtime's messages go to stderr, where the test log keeps them; in a
 * Debug build a failed assertion or heap check ends the program (exit
 * code 3), as its dialog's Abort button would.
 *
 * The function runs before main, from the C runtime's initializer table
 * (MSVC, clang-cl) or as a constructor (GCC, Clang), so no checker needs
 * to call it.  Elsewhere this file is empty.
 */
#ifdef _WIN32
#include <windows.h>
#include <stdlib.h>
#include <crtdbg.h>
#include <stdio.h>

#if defined(_MSC_VER) && defined(_DEBUG)
/* Debug runtime: write the report of a failed assertion or a runtime */
/* error (a heap check among them) to stderr and end the program with */
/* the exit code of abort(), 3.  Without a dialog box, the runtime */
/* would go on after such a report, and the test could pass. */
 static int __cdecl
report_and_exit(int type, char *msg, int *rv)
{
	fputs(msg, stderr);
	fflush(stderr);
	if (type == _CRT_WARN) {
		*rv = 0;	/* no break into a debugger */
		return 1;	/* reported */
		}
	_exit(3);
	}
#endif

 static void
no_dialogs(void)
{
	/* no "has stopped working" box, no box for missing media */
	SetErrorMode(SEM_FAILCRITICALERRORS | SEM_NOGPFAULTERRORBOX
		| SEM_NOOPENFILEERRORBOX);
#ifdef _MSC_VER
	/* abort(): no report to Microsoft.  Its message stays: a console */
	/* program writes it to stderr, and in Debug builds the report hook */
	/* below takes the place of its message box. */
	_set_abort_behavior(0, _CALL_REPORTFAULT);
#endif
#if defined(_MSC_VER) && defined(_DEBUG)
	/* Debug runtime: reports to stderr instead of an Abort/Retry/Ignore */
	/* box; failed assertions and runtime errors end the program */
	_CrtSetReportHook2(_CRT_RPTHOOK_INSTALL, report_and_exit);
#else
	/* other runtimes with crtdbg.h (MinGW): reports to stderr */
	_CrtSetReportMode(_CRT_ASSERT, _CRTDBG_MODE_FILE);
	_CrtSetReportFile(_CRT_ASSERT, _CRTDBG_FILE_STDERR);
	_CrtSetReportMode(_CRT_ERROR, _CRTDBG_MODE_FILE);
	_CrtSetReportFile(_CRT_ERROR, _CRTDBG_FILE_STDERR);
#endif
	}

#ifdef _MSC_VER
 static int
no_dialogs_init(void)
{
	no_dialogs();
	return 0;
	}
#pragma section(".CRT$XIU", long, read)
__declspec(allocate(".CRT$XIU"))
	int (*no_dialogs_ptr)(void) = no_dialogs_init;
#else
 static void __attribute__((constructor))
no_dialogs_ctor(void)
{
	no_dialogs();
	}
#endif
#else
/* ISO C wants a translation unit to declare something. */
typedef int asl_test_nodialog_empty;
#endif /* _WIN32 */
