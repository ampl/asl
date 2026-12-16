/* nltextcmp original.nl copy.nl
 *
 * Compares two text .nl files as a writer (fg_write) is expected to
 * reproduce them: the same header and the same segments, in any order.
 * Both files are normalised first:
 * - comments and trailing whitespace outside string fields are dropped,
 *   as are empty lines outside string fields;
 * - header line 9 (the longest constraint and variable names) is dropped:
 *   the names live in the .row and .col files, which a copy need not have;
 * - the lines after the 10-line header are cut into segments, each
 *   starting at a line whose first character is a segment letter
 *   (F S V C O L b r x d k J G; expressions start with o n v h f, numbers
 *   with a digit, a sign or a point);
 * - in a suffix segment ("S<kind> <n> <name>") the count is checked and
 *   dropped.  Nonzero entries are sorted: a suffix value is 0 where
 *   the file gives none;
 * - outside string fields, every token that is a number (also after the
 *   "n" of a constant) is written again with %.17g, so that "6e+05" and
 *   "600000" agree;
 * - the segments are sorted (as text).
 * The tokens must then be the same text.
 *
 * Exit status: 0 = the same, 3 = a difference (the header, or the first
 * few segments that only one file has, are printed), 2 = usage error or a file that cannot
 * be read.  Needs only the C library.
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <errno.h>

enum { HeaderLines = 10, NameLine = 9, ShowMax = 6 };

typedef struct Seg { char *text; size_t len; } Seg;
typedef struct Nl {
	char *head;		/* normalised header lines */
	Seg *seg;
	int nseg;
	} Nl;

 static void *
xrealloc(void *p, size_t n)
{
	if (!(p = realloc(p, n ? n : 1))) {
		fprintf(stderr, "nltextcmp: out of memory\n");
		exit(2);
		}
	return p;
}

 static char *
append(char *s, size_t *len, const char *t)
{
	size_t n = strlen(t);

	s = (char*)xrealloc(s, *len + n + 2);
	memcpy(s + *len, t, n);
	s[*len + n] = '\n';
	*len += n + 1;
	s[*len] = 0;
	return s;
}

/* The line without its comment and the blanks at its end. */
 static void
strip(char *line, size_t *payload)
{
	char *s = line, *end;
	unsigned long len;
	size_t n;

	if (!*payload && *s == 'h' && s[1] >= '1' && s[1] <= '9') {
		errno = 0;
		len = strtoul(s + 1, &end, 10);
		if (!errno && *end == ':' && (size_t)len == len) {
			*payload = (size_t)len;
			s = end + 1;
			}
		}
	n = strlen(s);
	if (*payload >= n && *payload) {
		*payload -= n;
		if (n && s[n-1] == '\n')
			s[n-1] = 0;	/* append() restores the payload newline */
		return;
		}
	s += *payload;
	*payload = 0;
	end = strchr(s, '#');
	if (end)
		*end = 0;
	end = line + strlen(line);
	while (end > s && strchr(" \t\r\n", end[-1]))
		*--end = 0;
}

/* Rewrites each token of the line that is a number, alone or after the
 * "n" of a numeric constant, as %.17g: AMPL writes 600000 as "6e+05",
 * fg_write as "600000", and both stand for the same value. */
 static void
norm_numbers(char *line, size_t size)
{
	char out[65536], *s = line, *end, *o = out;
	size_t room = sizeof(out);
	double v;
	int k;

	while (*s && room > 1) {
		size_t blanks = strspn(s, " \t"), tok;
		if (blanks) {
			k = snprintf(o, room, "%.*s", (int)blanks, s);
			o += k; room -= k; s += blanks;
			continue;
			}
		tok = strcspn(s, " \t");
		end = s + (*s == 'n');
		v = strtod(end, &end);
		if (end == s + tok && end > s + (*s == 'n'))
			k = snprintf(o, room, "%s%.17g", *s == 'n' ? "n" : "", v);
		else
			k = snprintf(o, room, "%.*s", (int)tok, s);
		if (k < 0 || (size_t)k >= room)
			return;	/* too long: leave the line as it is */
		o += k; room -= k; s += tok;
		}
	if (!*s && (size_t)(o - out) < size)
		memcpy(line, out, o - out + 1);
}

 static int
cmp_str(const void *a, const void *b)
{
	return strcmp(*(char*const*)a, *(char*const*)b);
}

 static int
cmp_seg(const void *a, const void *b)
{
	return strcmp(((const Seg*)a)->text, ((const Seg*)b)->text);
}

/* Is the entry line "index value" of a suffix segment a zero value? */
 static int
zero_entry(const char *line)
{
	char *end;
	const char *v = strpbrk(line, " \t");

	return v && strtod(v, &end) == 0. && end != v;
}

/* Rewrites a suffix segment: header without the count, nonzero entries
 * sorted. */
 static int
norm_suffix(Seg *g, const char *path)
{
	char **lines = 0, *s, *t, *out = 0, *count, *end;
	int i, n = 0;
	long declared;
	size_t len = 0;

	for (s = strtok(g->text, "\n"); s; s = strtok(0, "\n")) {
		lines = (char**)xrealloc(lines, (n + 1)*sizeof(char*));
		lines[n++] = s;
		}
	t = lines[0];
	count = strpbrk(t, " \t");
	errno = 0;
	declared = count ? strtol(count, &end, 10) : -1;
	if (!count || end == count || !*end || !strchr(" \t", *end)
	 || !end[strspn(end, " \t")] || errno) {
		printf("%s: invalid suffix header: %s\n", path, t);
		free(lines);
		return 3;
		}
	if (declared != n - 1) {
		printf("%s: suffix %s: count %ld, %d entries\n",
			path, end + strspn(end, " \t"), declared, n - 1);
		free(lines);
		return 3;
		}
	memmove(count, end, strlen(end) + 1);
	out = append(out, &len, t);
	qsort(lines + 1, n - 1, sizeof(char*), cmp_str);
	for (i = 1; i < n; i++)
		if (!zero_entry(lines[i]))
			out = append(out, &len, lines[i]);
	free(lines);
	free(g->text);
	g->text = out;
	g->len = len;
	return 0;
}

 static int
read_nl(const char *path, Nl *nl)
{
	FILE *f = fopen(path, "r");
	char line[65536];
	int k = 0;
	size_t hlen = 0, payload = 0;
	Seg *g = 0;

	memset(nl, 0, sizeof(*nl));
	if (!f) {
		fprintf(stderr, "nltextcmp: cannot open %s\n", path);
		return 2;
		}
	while (fgets(line, sizeof(line), f)) {
		int continuation = payload != 0;
		strip(line, &payload);
		if (!*line && !continuation)
			continue;
		/* Not inside a string continued from or to another line.
		 * A string that ends on this line can have number tokens
		 * rewritten too: harmless, as both files are treated
		 * alike and the h<n>: length prefix is kept. */
		if (!continuation && !payload)
			norm_numbers(line, sizeof(line));
		if (++k <= HeaderLines) {
			if (k != NameLine)
				nl->head = append(nl->head, &hlen, line);
			continue;
			}
		if ((!continuation && strchr("FSVCOLbrxdkJG", *line)) || !g) {
			nl->seg = (Seg*)xrealloc(nl->seg,
				(nl->nseg + 1)*sizeof(Seg));
			g = nl->seg + nl->nseg++;
			g->text = 0;
			g->len = 0;
			}
		g->text = append(g->text, &g->len, line);
		}
	fclose(f);
	for (k = 0; k < nl->nseg; k++)
		if (nl->seg[k].text[0] == 'S' && norm_suffix(nl->seg + k, path))
			return 3;
	qsort(nl->seg, nl->nseg, sizeof(Seg), cmp_seg);
	if (!nl->head)
		nl->head = append(0, &hlen, "");
	return 0;
}

 static void
free_nl(Nl *nl)
{
	int k;

	for (k = 0; k < nl->nseg; k++)
		free(nl->seg[k].text);
	free(nl->seg);
	free(nl->head);
}

 int
main(int argc, char **argv)
{
	Nl a, b;
	int c, i, j, nshow = 0, rc = 0, ac, bc;

	if (argc != 3) {
		fprintf(stderr, "usage: nltextcmp original.nl copy.nl\n");
		return 2;
		}
	ac = read_nl(argv[1], &a);
	bc = read_nl(argv[2], &b);
	if (ac || bc) {
		free_nl(&a);
		free_nl(&b);
		return ac == 2 || bc == 2 ? 2 : 3;
		}
	if (strcmp(a.head, b.head)) {
		printf("header differs:\noriginal:\n%scopy:\n%s", a.head, b.head);
		rc = 3;
		}
	/* both lists are sorted: a merge walk finds the segments of one
	 * file that the other lacks */
	for (i = j = 0; i < a.nseg || j < b.nseg; ) {
		c = i >= a.nseg ? 1 : j >= b.nseg ? -1
			: strcmp(a.seg[i].text, b.seg[j].text);
		if (!c) {
			i++;
			j++;
			continue;
			}
		if (++nshow <= ShowMax)
			printf("only in the %s:\n%s", c < 0 ? "original" : "copy",
				c < 0 ? a.seg[i].text : b.seg[j].text);
		if (c < 0)
			i++;
		else
			j++;
		rc = 3;
		}
	printf("nltextcmp: %d and %d segments, %s\n", a.nseg, b.nseg,
		rc ? "different" : "the same");
	free_nl(&a);
	free_nl(&b);
	return rc;
}
