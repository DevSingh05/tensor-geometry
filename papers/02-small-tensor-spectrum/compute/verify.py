"""Re-run every check and confirm the shipped outputs are reproduced byte for byte.

Usage: python -I verify.py   (from any directory)
"""
import hashlib, os, subprocess, sys
HERE = os.path.dirname(os.path.abspath(__file__))


def digests():
    out = {}
    with open(os.path.join(HERE, 'SHA256SUMS')) as f:
        for line in f:
            h, name = line.split()
            out[name] = h
    return out


def check(expected):
    bad = []
    for name, h in expected.items():
        with open(os.path.join(HERE, name), 'rb') as f:
            if hashlib.sha256(f.read()).hexdigest() != h:
                bad.append(name)
    return bad


if __name__ == '__main__':
    expected = digests()
    assert not check(expected), 'files differ from SHA256SUMS before the run'
    for script in ('check_supports.py', 'catalogue.py'):
        print(subprocess.check_output([sys.executable, '-I', '-B', os.path.join(HERE, script)], text=True).strip().splitlines()[-1])
    bad = check(expected)
    assert not bad, f'not reproduced: {bad}'
    print('All', len(expected), 'files match SHA256SUMS after regeneration.')
