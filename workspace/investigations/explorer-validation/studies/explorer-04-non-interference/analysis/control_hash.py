"""Study 4, the negative control: five changes planted in a separate copy must all be reported, and nothing else.

    python control_hash.py <study folder>

The three one-byte changes keep the file's size and time, so only its content can give them away.
"""
import json
import os
import random
import shutil
import subprocess
import sys

from tree_hash import diff, take

SEED = 20270110
W = os.path.abspath(sys.argv[1])
C = os.path.join(W, "control")
shutil.rmtree(C, ignore_errors=True)
os.makedirs(C)
subprocess.run(["cp", "-cRp", f"{W}/models/viva-mgen", f"{C}/viva-mgen"], check=True)
subprocess.run(["cp", "-cRp", f"{W}/runs_mgen", f"{C}/runs_mgen"], check=True)
rng = random.Random(SEED)


def pick(folder, ends):
    got = sorted(os.path.join(d, f) for d, _, fs in os.walk(folder) for f in fs if f.endswith(ends))
    return rng.choice([p for p in got if os.path.getsize(p)])


def flip(path):
    s = os.stat(path)
    data = bytearray(open(path, "rb").read())
    i = rng.randrange(len(data))
    data[i] ^= 1
    with open(path, "r+b") as f:
        f.write(data)
    os.utime(path, ns=(s.st_atime_ns, s.st_mtime_ns))
    assert os.stat(path).st_size == s.st_size and os.stat(path).st_mtime_ns == s.st_mtime_ns


before = take([C])
untouched = diff(before, take([C]))
code, build, run = pick(f"{C}/viva-mgen/viva_mgen", ".py"), pick(f"{C}/viva-mgen/datasets", ""), pick(f"{C}/runs_mgen", ".npz")
for p in (code, build, run):
    flip(p)
new, gone = f"{C}/viva-mgen/viva_mgen/added.py", pick(f"{C}/viva-mgen/scripts", ".py")
open(new, "w").close()
os.remove(gone)
found = diff(before, take([C]))
want = {"added": [new], "removed": [gone], "changed": sorted([code, build, run])}
short = lambda d: {k: [os.path.relpath(p, C) for p in v] for k, v in d.items()}     # noqa: E731
print(json.dumps({"seed": SEED, "entries": len(before), "found_when_nothing_changed": short(untouched), "planted": short(want),
                  "found": short(found), "passed": found == want and not any(untouched.values())}, indent=1))
shutil.rmtree(C)
