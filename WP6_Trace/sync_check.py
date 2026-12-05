import json, os, sys, hashlib, urllib.request

REPO = "clh1109/uwacoustic-v1"
BRANCH = "main"
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))


def fetch_tree():
    url = "https://api.github.com/repos/%s/git/trees/%s?recursive=1" % (REPO, BRANCH)
    req = urllib.request.Request(url, headers={"User-Agent": "sync-check"})
    with urllib.request.urlopen(req, timeout=30) as resp:
        return json.load(resp)


def blob_sha(path):
    with open(path, "rb") as fh:
        data = fh.read()
    h = hashlib.sha1()
    h.update(b"blob %d\0" % len(data))
    h.update(data)
    return h.hexdigest()


def main():
    tree = fetch_tree()
    remote = {t["path"]: t["sha"] for t in tree["tree"] if t["type"] == "blob"}
    changed, added = [], []
    local = {}
    for base in ("v1",):
        for dirpath, _, filenames in os.walk(os.path.join(ROOT, base)):
            for name in filenames:
                full = os.path.join(dirpath, name)
                rel = os.path.relpath(full, ROOT).replace(os.sep, "/")
                local[rel] = full
    for rel, full in local.items():
        if rel not in remote:
            added.append(rel)
        elif remote[rel] != blob_sha(full):
            changed.append(rel)
    missing = [p for p in remote if p.startswith("v1/") and p not in local]
    print("远端文件总数: %d" % len(remote))
    print("本地 v1 文件数: %d" % len(local))
    print("内容有变化: %d" % len(changed))
    for p in sorted(changed):
        print("  M  " + p)
    print("本地新增: %d" % len(added))
    for p in sorted(added):
        print("  A  " + p)
    print("远端有而本地无: %d" % len(missing))
    for p in sorted(missing):
        print("  D  " + p)


if __name__ == "__main__":
    main()
