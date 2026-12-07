import json, sys, time, urllib.request

print("=== PyPI wheel availability (JSON API) ===")
for pkg in ("fpylll", "sympy", "gmpy2", "cypari2"):
    try:
        with urllib.request.urlopen(f"https://pypi.org/pypi/{pkg}/json", timeout=30) as r:
            d = json.load(r)
        ver = d["info"]["version"]
        files = [u["filename"] for u in d["urls"]]
        win = [f for f in files if "win" in f.lower()]
        print(f"{pkg:10s} latest={ver:10s} files={len(files):3d} win_wheels={len(win)}  {win[:2]}")
    except Exception as e:
        print(f"{pkg:10s} ERROR {e}")