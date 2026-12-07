
import json, urllib.request
for pkg in ("python-flint", "flint", "cypari2", "antlr4-python3-runtime"):
    try:
        with urllib.request.urlopen(f"https://pypi.org/pypi/{pkg}/json", timeout=30) as r:
            d = json.load(r)
        ver = d["info"]["version"]
        files = [u["filename"] for u in d["urls"]]
        win = [f for f in files if "win" in f.lower()]
        print(f"{pkg:22s} latest={ver:10s} files={len(files):3d} win_wheels={len(win)} {win[:2]}")
    except Exception as e:
        print(f"{pkg:22s} ERR {e}")
