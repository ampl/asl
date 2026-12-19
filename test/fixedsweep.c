/* Contributed by Sergei Bochkanov, 2026. */
/* fixedsweep fg|pfgh dir name...
 *
 * Reads each model dir/name and sets fixed-variable masks on it
 * (setfixedmask, specifications.md section 2.9) without evaluating:
 * all variables fixed, then every other one.  The first mask compiles
 * the dependencies from the reader's instructions, and the walkers stop
 * the program on an instruction they do not know ("Unexpected opno").
 * The readers' instructions may change; a sweep over every operator
 * form keeps the walkers in step with them.  Logical constraints are
 * accepted.  Exit status 0, or 1 when a model cannot be read.
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include "asl.h"

/* pfgh_read needs the imported functions of a model, even unused: sel,
 * which takes a string argument (feat/func).  Never called here. */
static real sel(arglist *al)
{
	(void)al;
	return 0.;
	}

/* In place of the library's funcadd, which loads shared libraries. */
const char *ix_details_ASL[] = {0};

 void
funcadd(AmplExports *ae)
{
	(*ae->Addfunc)("sel", sel, FUNCADD_STRING_ARGS, 2, 0, ae);
	}

int main(int argc, char **argv)
{
	ASL *asl;
	FILE *nl;
	char stub[4096];
	unsigned char *fixed;
	int fg, i, k;

	if (argc < 4) {
		fprintf(stderr, "usage: fixedsweep fg|pfgh dir name...\n");
		return 2;
		}
	fg = !strcmp(argv[1], "fg");
	for(k = 3; k < argc; ++k) {
		snprintf(stub, sizeof(stub), "%s/%s", argv[2], argv[k]);
		printf("%s\n", argv[k]);
		fflush(stdout);
		asl = ASL_alloc(fg ? ASL_read_fg : ASL_read_pfgh);
		nl = jac0dim(stub, strlen(stub));
		if (fg ? fg_read(nl, ASL_return_read_err | ASL_allow_CLP)
		       : pfgh_read(nl, ASL_return_read_err | ASL_allow_CLP)) {
			fprintf(stderr, "%s: not read\n", stub);
			return 1;
			}
		fixed = (unsigned char*)Malloc(n_var + 1);
		memset(fixed, 1, n_var);
		setfixedmask(fixed, 0);
		for(i = 0; i < n_var; ++i)
			fixed[i] = i & 1;
		setfixedmask(fixed, ASL_fixed_zero);
		setfixedmask(NULL, 0);
		free(fixed);
		ASL_free(&asl);
		}
	return 0;
	}
