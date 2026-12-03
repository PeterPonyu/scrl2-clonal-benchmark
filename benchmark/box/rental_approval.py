"""Laptop: the user's approvals, in one exact form each, matched whole (create.sh, up.sh, the watchdog and
finish_and_destroy.sh all read them here). Anything else is refused: no other words, no negation, no second amount.
    to rent:     rent offer <id>, cap $<amount> / <hours> h
    to rent and destroy after a checked, complete return:
                 rent offer <id>, cap $<amount> / <hours> h, auto-destroy
    a destroy given later, naming the instance:
                 destroy instance <id>
(a trailing full stop is allowed; spaces around the words are ignored; nothing else is).

    python3 -I rental_approval.py rent "<words>"        prints: <offer> <usd> <hours> <1 if auto-destroy, else 0>
    python3 -I rental_approval.py destroy "<words>"     prints: <instance id>
    python3 -I rental_approval.py record RENTAL.json    prints: <instance_id> <label> <offer_id or -> <1 if RENTAL.json's
                                                        words approve an auto-destroy of the offer it records, else 0>
Exit 0 when the words are of the form, 1 when they are not (nothing printed then).
"""
import json
import re
import sys

NUM = r'(?:0|[1-9][0-9]*)(?:\.[0-9]+)?'
RENT = re.compile(r'rent offer ([1-9][0-9]*), cap \$(' + NUM + r') / (' + NUM + r') h(, auto-destroy)?\.?')
DESTROY = re.compile(r'destroy instance ([1-9][0-9]*)\.?')


def parse_rent(words):
    """(offer, usd, hours, auto) when the words are exactly the rent form, else None."""
    m = RENT.fullmatch((words or '').strip())
    if not m or float(m.group(2)) <= 0 or float(m.group(3)) <= 0:
        return None
    return m.group(1), m.group(2), m.group(3), bool(m.group(4))


def parse_destroy(words):
    m = DESTROY.fullmatch((words or '').strip())
    return m.group(1) if m else None


def record_approves(rental):
    """RENTAL.json's words approve an auto-destroy of the offer RENTAL.json records."""
    a = rental.get('auto_destroy') or {}
    p = parse_rent(a.get('approval_words'))
    return bool(p and p[3] and p[0] == str(rental.get('offer_id') or ''))


def main():
    if len(sys.argv) < 3:
        print(__doc__)
        return 2
    mode, arg = sys.argv[1], sys.argv[2]
    if mode == 'rent':
        p = parse_rent(arg)
        if not p:
            return 1
        print(p[0], p[1], p[2], int(p[3]))
        return 0
    if mode == 'destroy':
        i = parse_destroy(arg)
        if not i:
            return 1
        print(i)
        return 0
    if mode == 'record':
        try:
            d = json.load(open(arg))
        except (OSError, ValueError):
            print('None None - 0')
            return 1
        print(d.get('instance_id'), d.get('label'), d.get('offer_id') or '-', int(record_approves(d)))
        return 0
    print(__doc__)
    return 2


if __name__ == '__main__':
    sys.exit(main())
