"""Study 4: what is in a folder, and what changed. Imports nothing from the Explorer.

    python tree_hash.py take <out.json> <folder> [<folder> ...]
    python tree_hash.py diff <before.json> <after.json>

Of every file: kind, permissions, size, link target, SHA-256. Links are not followed. Times are not compared. A .git/index is
compared by what it lists (git ls-files -s), because git status rewrites the times inside it.
"""
import hashlib
import json
import os
import stat
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor


def entry(path):
    s = os.lstat(path)
    mode = oct(stat.S_IMODE(s.st_mode))
    if stat.S_ISLNK(s.st_mode):
        return ["link", mode, os.readlink(path)]
    if stat.S_ISDIR(s.st_mode):
        return ["folder", mode]
    if not stat.S_ISREG(s.st_mode):
        return ["other", mode]
    if path.endswith("/.git/index"):
        listed = subprocess.run(["git", "-C", path[:-len("/.git/index")], "ls-files", "-s"], capture_output=True, check=True).stdout
        return ["git index", hashlib.sha256(listed).hexdigest()]
    with open(path, "rb") as f:
        return ["file", mode, s.st_size, hashlib.file_digest(f, "sha256").hexdigest()]


def fail(e):
    raise e


def take(folders):
    paths = []
    for top in folders:
        top = os.path.abspath(top)
        paths.append(top)
        for d, subs, files in os.walk(top, onerror=fail):
            paths += [os.path.join(d, x) for x in subs + files]
    with ThreadPoolExecutor(6) as ex:
        return dict(zip(paths, ex.map(entry, paths)))


def diff(a, b):
    return {"added": sorted(b.keys() - a.keys()), "removed": sorted(a.keys() - b.keys()),
            "changed": sorted(p for p in a.keys() & b.keys() if a[p] != b[p])}


if __name__ == "__main__":
    if sys.argv[1] == "take":
        got = take(sys.argv[3:])
        with open(sys.argv[2], "w") as f:
            json.dump(got, f)
        print(len(got), "entries,", round(sum(v[2] for v in got.values() if v[0] == "file") / 1e9, 2), "GB")
    else:
        d = diff(*(json.load(open(p)) for p in sys.argv[2:4]))
        print(json.dumps(d, indent=1))
        sys.exit(any(d.values()))
