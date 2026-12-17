#!/usr/bin/env python3
r"""Write the list of known failures (test/known_failures.txt) from logs.

  known_failures.py LOG [LOG ...] [--old FILE] [--flaky FILE] [--out FILE]
                    [--flaky-out FILE] [--configs TEXT]

LOG    the console output of a ctest run (or its --output-log), one
       per configuration (platform, compiler, build type).  Not Run,
       Skipped and Disabled have no outcome.  Other results besides
       Passed are failures.  A test that failed in every log where it
       ran is listed; one that failed in some logs and passed in others
       depends on the platform or on memory contents: it is not listed but
       written as a pattern for known_failures_flaky.txt (--flaky-out, or
       standard error).  CI artifacts contain runs selected by
       -L known-failure.  Use them to shrink the list; CTest may also
       include fixture setup tests.  Use full runs to find new failures.
--old  the current list (default: test/known_failures.txt).  Each failing
       test goes to the section of the first entry that matches it; an
       entry is a test name or, in older lists, a regular expression
       matched against the whole name.  A section is the comment block
       before its entries (the defect they show).
--flaky  regular expressions of tests whose outcome depends on memory
       contents or the platform (default: test/known_failures_flaky.txt);
       failing tests that match one are left out of the list
--out  where to write the list (default: standard output)
--flaky-out  write the flaky file (--flaky) there, with the tests of mixed
       outcome added in a section at its end
--configs  the configurations the logs came from, for the list's header
       (default: the names of the log files)

Failing tests that no entry of --old matches are written under a section
"not yet classified" at the end, to be given a defect by hand.  Listed
tests that passed, or did not run, are dropped.  A summary goes to
standard error.  Needs only the Python standard library.

Flaky patterns are matched by CMake as well as here: only anchored
expressions with ".", "*", "+", "?", "[...]", "(...)", "|" and escaped
characters such as "\." are allowed (no "\d", "\w", "\s", "{n}" or
"(?"); the script rejects other syntax.
"""
import argparse
import os
import re
import sys

TEST = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
RESULT = re.compile(r'Test +#\d+: (\S+) [ .]*(\*\*\*)?(\w+)')
MT = re.compile(r'\.(asl2?)-mt-')
UNCLASSIFIED = '# not yet classified: describe the defect'
HEADER = """\
# Tests that fail because of known library defects, one name per line,
# grouped by defect.  They get the CTest label known-failure (see
# CMakeLists.txt and README.md, "Known failures").  Written by
# gen/known_failures.py from the logs of full ctest runs; a listed test
# that passes is reported by check_known_failures.cmake: remove it (rerun
# the script).
# Configurations of the logs: %s
"""
MIXED = """
# Outcome differs between the configurations (%s): failed in some, passed
# in others.  Give each its reason, or move it into a section above.
"""
# Regular-expression syntax that CMake does not share with Python.
NOT_CMAKE = re.compile(r'\\[dwsDWSbB]|\{|\(\?')


def results(path):
    """{test name: passed} from a ctest log."""
    out = {}
    with open(path, errors='replace') as f:
        for line in f:
            m = RESULT.search(line)
            if m and m.group(3) not in ('Not', 'Skipped', 'Disabled'):
                out[m.group(1)] = m.group(3) == 'Passed'
    return out


def sections(path):
    """[(comment block, [entries])] of a list, in file order."""
    secs, block, entries = [], [], None
    if not os.path.exists(path):
        return secs
    with open(path) as f:
        for raw in f:
            line = raw.rstrip('\n')
            if line.startswith('#'):
                if entries is not None:	# a new block after entries
                    block, entries = [], None
                block.append(line)
            elif line.strip():
                if entries is None:
                    entries = []
                    secs.append(('\n'.join(block), entries))
                entries.append(re.sub(r'\s*#.*$', '', line).strip())
            elif entries is None:
                block = []		# a blank line ends a header block
    return secs


def patterns(path):
    if not os.path.exists(path):
        return []
    out = []
    with open(path) as f:
        for l in f:
            if not l.strip() or l.startswith('#'):
                continue
            if NOT_CMAKE.search(l):
                sys.exit('%s: not CMake regular-expression syntax: %s'
                         % (path, l.strip()))
            out.append(re.compile(l.strip()))
    return out


def merge(logs):
    """{test name: True (passed everywhere it ran), False (failed
    everywhere), None (mixed)} over several logs."""
    out = {}
    for path in logs:
        res = results(path)
        if not res:
            sys.exit('no test results in ' + path)
        for n, ok in res.items():
            out[n] = ok if out.get(n, ok) == ok else None
    return out


def classify(failed, secs):
    """{section index: [names]}; index -1: no entry matches."""
    compiled = [(k, e, re.compile(e)) for k, (_, es) in enumerate(secs)
                for e in es]
    exact = {e: k for k, e, _ in reversed(compiled)}
    out = {}
    for name in failed:
        k = exact.get(name)
        if k is None:
            k = next((k for k, _, r in compiled if r.fullmatch(name)), -1)
        out.setdefault(k, []).append(name)
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    ap.add_argument('log', nargs='+')
    ap.add_argument('--old', default=os.path.join(TEST, 'known_failures.txt'))
    ap.add_argument('--flaky',
                    default=os.path.join(TEST, 'known_failures_flaky.txt'))
    ap.add_argument('--out')
    ap.add_argument('--flaky-out')
    ap.add_argument('--configs')
    a = ap.parse_args()
    configs = a.configs or ', '.join(os.path.basename(l) for l in a.log)
    res = merge(a.log)
    flaky = patterns(a.flaky)
    # A test of a multithreaded library ("<lib>-mt-<reader>") shares the
    # entry of its library's test; it is listed only when that one did
    # not fail everywhere.
    key = {n: MT.sub(r'.\1-', n) for n in res}
    known = [n for n in res
             if not any(p.fullmatch(key[n]) for p in flaky)
             and (key[n] == n or res.get(key[n], True) is not False)]
    failed = sorted(n for n in known if res[n] is False)
    mixed = sorted(n for n in known if res[n] is None)
    secs = sections(a.old)
    groups = classify(failed, secs)
    text = [HEADER % configs]
    for k, (block, _) in enumerate(secs):
        if k in groups:
            text.append('\n%s\n%s\n' % (block, '\n'.join(groups[k])))
    if -1 in groups:
        text.append('\n%s\n%s\n' % (UNCLASSIFIED, '\n'.join(groups[-1])))
    out = open(a.out, 'w', newline='\n') if a.out else sys.stdout
    out.write(''.join(text))
    if a.out:
        out.close()
    write_mixed(a, mixed, configs)
    nfail = sum(1 for n, ok in res.items() if ok is False)
    sys.stderr.write('%d tests, %d failing everywhere: %d listed, %d flaky '
                     'or covered by their library\'s entry; %d not yet '
                     'classified; %d with mixed outcomes\n'
                     % (len(res), nfail, len(failed), nfail - len(failed),
                        len(groups.get(-1, [])), len(mixed)))


def write_mixed(a, mixed, configs):
    """The tests of mixed outcome as flaky patterns: appended to a copy of
    the flaky file (--flaky-out), or printed."""
    if not mixed:
        if a.flaky_out and a.flaky_out != a.flaky:
            with open(a.flaky) as f, open(a.flaky_out, 'w',
                                         newline='\n') as g:
                g.write(f.read())
        return
    text = MIXED % configs + ''.join('^%s$\n' % re.escape(n).replace(
        '\\-', '-') for n in mixed)
    if not a.flaky_out:
        sys.stderr.write(text)
        return
    with open(a.flaky) as f:
        old = f.read()
    with open(a.flaky_out, 'w', newline='\n') as f:
        f.write(old.rstrip('\n') + '\n' + text)


if __name__ == '__main__':
    main()
