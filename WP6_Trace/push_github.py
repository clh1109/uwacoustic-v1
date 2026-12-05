"""通过 GitHub REST API 推送工作区改动（本机 github.com 不可达，git push 走不通）。

令牌从 Windows 凭据管理器经 `git credential fill` 读取，不落盘、不打印。
用法：python WP6_Trace/push_github.py
"""
import base64
import json
import os
import subprocess
import sys
import urllib.error
import urllib.request

OWNER = "clh1109"
REPO = "uwacoustic-v1"
BRANCH = "main"
API = "https://api.github.com"
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))

UPLOAD_FILES = [
    "v1/3.receiver/estCfoRough.m",
    "v1/3.receiver/compCfoSync.m",
    "PROGRESS.md",
    "WP4_PLAN.md",
    "WP6_Trace/diag_alpha_search_wp6.m",
    "WP6_Trace/diag_beat_source_wp6.m",
    "WP6_Trace/diag_beat_wp6.m",
    "WP6_Trace/diag_delay_wp6.m",
    "WP6_Trace/diag_ideal_wp6.m",
    "WP6_Trace/diag_realchain_wp6.m",
    "WP6_Trace/estCfoRough.m.bak_wp6",
    "WP6_Trace/estCfoRough_baseline.m",
    "WP6_Trace/test_estCfoRough_wp6.m",
    "WP6_Trace/test_fullchain_stable_wp6.m",
    "WP6_Trace/test_fullchain_wp6.m",
    "WP6_Trace/test_highspeed_wp6.m",
    "WP6_Trace/test_multipath_wp6.m",
    "WP6_Trace/sync_check.py",
    "WP6_Trace/push_github.py",
]

COMMIT_MESSAGE = (
    "WP6: 粗估改为拍频二次项反推 alpha，精估 alpha 网格扩至 0.99~1.01\n"
    "\n"
    "- estCfoRough: 单段上扫 LFM 存在距离-多普勒耦合，lfm_sync 帧起点在\n"
    "  v=+-3 m/s 时前移 +-30.1 采样，折算 +-31 Hz 假频偏抵消真实 +-24 Hz，\n"
    "  旧实现（拍频频谱取峰）恒输出 0.000 Hz。改为拍频相位二次拟合，\n"
    "  chirpRate=k(alpha^2-1) 反推 alpha，二次项不含起点偏差；\n"
    "  加 0.8 rad 残差门控，超限回退取峰口径。\n"
    "- compCfoSync: alpha 网格 0.996~1.004 -> 0.99~1.01（+-6 -> +-15 m/s），\n"
    "  粗估不能作为可靠兜底，精估自行覆盖全速域。\n"
    "- 实测：粗估 v=+-3 误差 24 Hz -> 0.8 Hz；多径三径以上门控回退；\n"
    "  精估 v=+-10/+12 误差 <0.04 Hz；全链路 3 场景 527/527。\n"
    "- 新增 PROGRESS.md、WP4_PLAN.md、WP6_Trace 诊断与测试脚本。\n"
)


def get_token():
    proc = subprocess.run(
        ["git", "credential", "fill"],
        input="protocol=https\nhost=github.com\n\n",
        capture_output=True,
        text=True,
        check=True,
    )
    for line in proc.stdout.splitlines():
        if line.startswith("password="):
            return line[len("password="):]
    raise RuntimeError("凭据管理器未返回 password 字段")


def api(method, path, token, payload=None):
    url = API + path
    data = None
    if payload is not None:
        data = json.dumps(payload).encode("utf-8")
    req = urllib.request.Request(url, data=data, method=method)
    req.add_header("Authorization", "token " + token)
    req.add_header("Accept", "application/vnd.github+json")
    req.add_header("User-Agent", "wp6-push")
    if data is not None:
        req.add_header("Content-Type", "application/json")
    try:
        with urllib.request.urlopen(req, timeout=60) as resp:
            return json.load(resp)
    except urllib.error.HTTPError as exc:
        body = exc.read().decode("utf-8", "replace")
        raise RuntimeError("%s %s -> %d %s" % (method, path, exc.code, body[:400]))


def main():
    token = get_token()
    user = api("GET", "/user", token)
    print("认证账号: %s" % user["login"])

    ref = api("GET", "/repos/%s/%s/git/ref/heads/%s" % (OWNER, REPO, BRANCH), token)
    head_sha = ref["object"]["sha"]
    head_commit = api("GET", "/repos/%s/%s/git/commits/%s" % (OWNER, REPO, head_sha), token)
    base_tree = head_commit["tree"]["sha"]
    print("当前 HEAD: %s" % head_sha[:10])
    print("基础 tree: %s" % base_tree[:10])

    entries = []
    for rel in UPLOAD_FILES:
        full = os.path.join(ROOT, rel.replace("/", os.sep))
        if not os.path.exists(full):
            raise RuntimeError("缺少文件: %s" % rel)
        with open(full, "rb") as fh:
            raw = fh.read()
        blob = api("POST", "/repos/%s/%s/git/blobs" % (OWNER, REPO), token, {
            "content": base64.b64encode(raw).decode("ascii"),
            "encoding": "base64",
        })
        entries.append({"path": rel, "mode": "100644", "type": "blob", "sha": blob["sha"]})
        print("  blob %s  %7d B  %s" % (blob["sha"][:8], len(raw), rel))

    tree = api("POST", "/repos/%s/%s/git/trees" % (OWNER, REPO), token, {
        "base_tree": base_tree,
        "tree": entries,
    })
    print("新 tree: %s" % tree["sha"][:10])

    commit = api("POST", "/repos/%s/%s/git/commits" % (OWNER, REPO), token, {
        "message": COMMIT_MESSAGE,
        "tree": tree["sha"],
        "parents": [head_sha],
    })
    print("新 commit: %s" % commit["sha"])

    api("PATCH", "/repos/%s/%s/git/refs/heads/%s" % (OWNER, REPO, BRANCH), token, {
        "sha": commit["sha"],
        "force": False,
    })
    print("分支 %s 已更新" % BRANCH)

    verify = api("GET", "/repos/%s/%s/git/trees/%s?recursive=1" % (OWNER, REPO, commit["sha"]), token)
    remote = {t["path"]: t["sha"] for t in verify["tree"] if t["type"] == "blob"}
    print("远端文件总数: %d" % len(remote))

    mismatch = []
    for rel in UPLOAD_FILES:
        full = os.path.join(ROOT, rel.replace("/", os.sep))
        with open(full, "rb") as fh:
            raw = fh.read()
        import hashlib
        h = hashlib.sha1()
        h.update(b"blob %d\0" % len(raw))
        h.update(raw)
        if remote.get(rel) != h.hexdigest():
            mismatch.append(rel)
    if mismatch:
        print("核验失败: %s" % mismatch)
        return 1
    print("核验通过: %d 个文件远端内容与本地逐字节一致" % len(UPLOAD_FILES))
    print("提交地址: https://github.com/%s/%s/commit/%s" % (OWNER, REPO, commit["sha"]))
    return 0


if __name__ == "__main__":
    sys.exit(main())
