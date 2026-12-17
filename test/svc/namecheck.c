/* namecheck stub
 *
 * The names of variables, constraints, logical constraints and
 * objectives as var_name, con_name, lcon_name and obj_name give them
 * after jac0dim, from "stub.col" and "stub.row", one per line:
 *
 *	kind index length checksum text
 *
 * kind is v, c, l or o; the checksum covers every character of the name;
 * text is the first 32 characters, with every character outside the
 * printable ASCII range (and the backslash) as \xNN.  A carriage return
 * left at the end of a name, or a long name cut in two, thus shows in the
 * length, the checksum and the text, also for a comparison that skips
 * white space.  gen/gen_variants.py writes the expected listings.
 */
#include <string.h>
#include "asl.h"

 static void
show(const char *kind, int i, const char *s)
{
	size_t k, n = strlen(s);
	unsigned c, sum = 0;

	for (k = 0; k < n; k++)
		sum = (31*sum + (unsigned char)s[k]) & 0xffff;
	printf("%s %d %d %u ", kind, i, (int)n, sum);
	for (k = 0; k < n && k < 32; k++) {
		c = (unsigned char)s[k];
		if (c > 32 && c < 127 && c != '\\')
			putchar((int)c);
		else
			printf("\\x%02x", c);
		}
	putchar('\n');
}

 int
main(int argc, char **argv)
{
	ASL *asl;
	FILE *nl;
	int i;

	if (argc < 2) {
		fprintf(stderr, "usage: namecheck stub\n");
		return 2;
		}
	asl = ASL_alloc(ASL_read_fg);
	nl = jac0dim(argv[1], (fint)strlen(argv[1]));
	for (i = 0; i < n_var; i++)
		show("v", i, var_name(i));
	for (i = 0; i < n_con; i++)
		show("c", i, con_name(i));
	for (i = 0; i < n_lcon; i++)
		show("l", i, lcon_name(i));
	for (i = 0; i < n_obj; i++)
		show("o", i, obj_name(i));
	fclose(nl);
	ASL_free(&asl);
	return 0;
}
