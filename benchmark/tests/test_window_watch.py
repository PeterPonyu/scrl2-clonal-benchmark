"""The window's watch (benchmark/staged/window_watch.py) ends with the evening's part, not with one of its tries: a try
that ends with a refused run is tried again by benchmark/staged/evening.sh, and the watch goes on through it; it ends
once the stop file is removed after the last try, or once the evening's unit runs no more. Lines before the watch began
are not read.
Usage  env/matrix/bin/python -I benchmark/tests/test_window_watch.py
"""
import os
import sys
import tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, '..', '..'))
sys.path.insert(0, os.path.join(ROOT, 'benchmark', 'staged'))
import window_watch as W  # noqa: E402

UNIT = 'scrl2-test-no-such-unit'


def test_ended():
    root0, is_active = W.ROOT, W.subprocess.run
    with tempfile.TemporaryDirectory() as tmp:
        log = os.path.join(tmp, 'results', 'benchmark', 'staged', 'evening.log')
        os.makedirs(os.path.dirname(log))
        state = {'unit': 'active'}

        class R:
            def __init__(self, out):
                self.stdout = out
        W.ROOT = tmp
        W.subprocess.run = lambda *a, **k: R(state['unit'] + '\n')
        try:
            lines = ["2026-11-27 05:28:24  evening (timed): started; rest at 20:30, open at 21:00",
                     "2026-11-27 18:00:00  the stop file removed; the outside drivers resumed:",       # an earlier evening
                     "2026-11-27 21:00:00  the window's part 'timed': try 1",
                     "2026-11-27 21:05:00  the window's part 'timed' ended (exit 3)",
                     "2026-11-27 21:05:00  tried again in 15 minutes"]
            open(log, 'w').write('\n'.join(lines) + '\n')
            assert not W.ended('timed', '2026-11-27 20:55:00', UNIT)      # a try ended; the part is tried again
            with open(log, 'a') as fh:
                fh.write("2026-11-27 21:20:00  the window's part 'timed': try 2\n"
                         "2026-11-28 01:10:00  the window's part 'timed' ended (exit 0)\n")
            assert not W.ended('timed', '2026-11-27 20:55:00', UNIT)
            with open(log, 'a') as fh:
                fh.write("2026-11-28 01:10:00  the stop file removed; the outside drivers resumed:\n")
            assert W.ended('timed', '2026-11-27 20:55:00', UNIT)
            open(log, 'w').write('\n'.join(lines[:4]) + '\n')
            state['unit'] = 'inactive'
            assert W.ended('timed', '2026-11-27 20:55:00', UNIT)          # the evening's unit runs no more
        finally:
            W.ROOT, W.subprocess.run = root0, is_active


if __name__ == '__main__':
    test_ended()
    print('ok  test_ended')
