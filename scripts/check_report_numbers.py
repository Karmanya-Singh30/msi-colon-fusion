"""Check that a report edit did not change numbers.

Usage: python check_report_numbers.py OLD.md NEW.md
Checks: (1) numeric-token multiset of all table lines unchanged,
(2) numeric-token multiset of the Abstract section unchanged,
(3) every decimal in NEW also appears in OLD.
Also prints word counts and the full-text multiset diff (informational).
"""
import re
import sys
from collections import Counter

NUM = re.compile(r"(?<![\w.])-?\d+(?:\.\d+)?%?")


def toks(text):
    return Counter(NUM.findall(text))


def tables(text):
    return "\n".join(l for l in text.splitlines() if l.lstrip().startswith("|"))


def abstract(text):
    m = re.search(r"^## Abstract\s*$(.*?)^## ", text, re.S | re.M)
    return m.group(1) if m else ""


def main(old_p, new_p):
    old, new = (open(p, encoding="utf-8").read() for p in (old_p, new_p))
    ok = True
    for name, f in (("tables", tables), ("abstract", abstract)):
        a, b = toks(f(old)), toks(f(new))
        same = a == b and sum(a.values()) > 0
        ok &= same
        print(f"{name}: {'PASS' if same else 'FAIL'} ({sum(a.values())} -> {sum(b.values())} tokens)")
        if not same:
            print("  missing:", dict(a - b), "added:", dict(b - a))
    dec = lambda t: {x for x in NUM.findall(t) if "." in x}
    extra = dec(new) - dec(old)
    ok &= not extra
    print(f"new decimals not in old: {'PASS' if not extra else 'FAIL ' + str(sorted(extra))}")
    a, b = toks(old), toks(new)
    print("body numeric tokens dropped:", dict(a - b))
    print("body numeric tokens added:", dict(b - a))
    print(f"words: {len(old.split())} -> {len(new.split())}")
    print("OVERALL", "PASS" if ok else "FAIL")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main(*sys.argv[1:3]))
