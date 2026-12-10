/* optcheck [funcadd] [switches] stub [-AMPL] [assignments]
 *
 * The command-line switches of getstub and getopts, called separately
 * as some drivers do (svccheck.c uses getstops and covers the keyword
 * functions).  The Option_Info has no ASL_OI_want_funcadd unless the
 * first argument is "funcadd": without it "-u" (list the imported
 * functions) is not a switch of the program and must be rejected like
 * any unknown one.
 * Prints what the switches set: the stub (a final ".nl" removed),
 * getopts' return value, wantsol (-s), whether assignments are echoed
 * (-e), the solution file (-o), the bounds file (-b), the value of the
 * keyword "ival", that of the command-line option "clval" ("-clval 7"
 * or "-clval=7") and amplflag.
 */
#include <string.h>
#include "getstub.h"

static int clopt = -5, iopt = -3;

/* Command-line options ("-clval 7" or "-clval=7"). */
 static keyword
cl_options[] = {
	KW("clval",	I_val,	&clopt,	"int value on the command line")
	};

 static keyword
keywds[] = {
	KW("ival",	I_val,	&iopt,	"int value")
	};

static char *usage_msg[] = {
	"  optcheck [funcadd] [switches] stub [-AMPL] [assignments]", 0 };

 static Option_Info
Oinfo = { "optcheck", "OPTCHECK", "optcheck_options", keywds, nkeywds,
	ASL_OI_keep_underscores, "optcheck 1.0", usage_msg, 0, 0,
	cl_options, 1, 20260101 };

 int
main(int argc, char **argv)
{
	ASL *asl;
	char *stub;
	int rc;

	if (argc > 1 && !strcmp(argv[1], "funcadd")) {
		Oinfo.flags |= ASL_OI_want_funcadd;
		argv[1] = argv[0];
		argv++;
		}
	asl = ASL_alloc(ASL_read_fg);
	stub = getstub(&argv, &Oinfo);
	if (!stub)
		usage_ASL(&Oinfo, 1);
	rc = getopts(argv, &Oinfo);
	printf("stub %s\n", stub);
	printf("getopts %d\n", rc);
	printf("wantsol %d\n", Oinfo.wantsol);
	printf("echo %d\n", (Oinfo.option_echo & ASL_OI_echo) != 0);
	printf("solfile %s\n", asl->i.solfile ? asl->i.solfile : "none");
	printf("boundsfile %s\n",
		asl->i.boundsfile ? asl->i.boundsfile : "none");
	printf("ival %d\n", iopt);
	printf("clval %d\n", clopt);
	printf("amplflag %d\n", amplflag);
	ASL_free(&asl);
	return 0;
}
