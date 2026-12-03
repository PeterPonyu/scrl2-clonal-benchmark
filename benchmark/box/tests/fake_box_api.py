"""Tests only: a stand-in for vast.ai's API as the box guard sees it (guard.sh's BOX_SELFSTOP_CMD and BOX_APISTATE_CMD).
    python3 -I fake_box_api.py stop BOX     answers one stop request: the next of FAKE_STOP_ANSWERS (comma-separated,
                                            the last one repeats; default "ok"): ok -> {"success": true} and the
                                            instance becomes stopped; false -> {"success": false, "msg": ...} (what an
                                            HTTP 200 can carry); garbage -> an HTML page. Each answer is appended to
                                            BOX/out/guard/FAKE-SELFSTOP.
    python3 -I fake_box_api.py state BOX    the instance record's three states, as GET /instances/ID/ returns them
"""
import json
import os
import sys

mode, box = sys.argv[1], sys.argv[2]
p = os.path.join(box, 'api-state.json')
s = json.load(open(p)) if os.path.exists(p) else {'n': 0, 'stopped': False}
if mode == 'stop':
    answers = os.environ.get('FAKE_STOP_ANSWERS', 'ok').split(',')
    a = answers[min(s['n'], len(answers) - 1)]
    s['n'] += 1
    os.makedirs(os.path.join(box, 'out', 'guard'), exist_ok=True)
    with open(os.path.join(box, 'out', 'guard', 'FAKE-SELFSTOP'), 'a') as fh:
        fh.write(a + '\n')
    if a == 'ok':
        s['stopped'] = True
        print(json.dumps({'success': True}))
    elif a == 'false':
        print(json.dumps({'success': False, 'msg': 'synthetic refusal'}))
    else:
        print('<html>502 Bad Gateway</html>')
    json.dump(s, open(p, 'w'))
else:
    st = s['stopped']
    print(json.dumps({'instances': {'intended_status': 'stopped' if st else 'running',
                                    'cur_state': 'stopped' if st else 'running',
                                    'actual_status': 'exited' if st else 'running'}}))
