"""Compares the output of a program with the stored output.
Usage: python3 -I compare_output.py exact|close|words NEW STORED
  exact   passes if the words agree and every number agrees up to one unit of its last printed digit
  close   passes if the words agree and every number agrees up to a relative error of 1e-5 or an absolute error of 1e-7
  words   passes if the words agree; numbers are not compared
Prints the closest description of the output and ends with exit code 0 if it passes, 1 if not.
The certificates use "words": what counts there is the exit code, which rests on the strict inequalities checked by the
program. Printed bounds, midpoints and numbers of subintervals may depend on the versions of the libraries."""
import re
import sys
from decimal import Decimal
NUMBER = re.compile(r'(?<![\w.])[-+]?(?:\d+\.?\d*|\.\d+)(?:[eE][-+]?\d+)?(?![\w.])')


def digit(a, b):
    p, q = Decimal(a), Decimal(b)
    return abs(p - q) <= max(Decimal(1).scaleb(x.as_tuple().exponent) for x in (p, q)) * ('.' in a + b or 'e' in (a + b).lower())


def near(a, b):
    p, q = float(a), float(b)
    return abs(p - q) <= max(1e-7, 1e-5 * max(abs(p), abs(q)))


def compare(new, old):
    if not new.strip():
        return 'no output', ()
    if new == old:
        return 'same', ('exact', 'close', 'words')
    if ' '.join(NUMBER.sub('#', new).split()) != ' '.join(NUMBER.sub('#', old).split()):
        return 'DIFFERENT', ()
    pairs = list(zip(NUMBER.findall(new), NUMBER.findall(old)))
    if all(digit(*p) for p in pairs):
        return 'same up to the last printed digit', ('exact', 'close', 'words')
    if all(near(*p) for p in pairs):
        return 'same up to 1e-5', ('close', 'words')
    return 'words same, some numbers differ', ('words',)


if __name__ == '__main__':
    if len(sys.argv) != 4 or sys.argv[1] not in ('exact', 'close', 'words'):
        sys.exit(__doc__)
    new, old = [open(name, errors='replace').read() for name in sys.argv[2:]]
    text, modes = compare(new, old)
    ok = sys.argv[1] in modes
    print(text if ok else text + ' (not accepted)')
    sys.exit(0 if ok else 1)
