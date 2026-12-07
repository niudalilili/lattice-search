import sys
sys.path.insert(0, r'D:\Objet\2026\ai\rsa')
import subprocess, json
res = subprocess.run([sys.executable, r'repro/e2_bd.py', '--help'], capture_output=True, text=True, cwd=r'D:\Objet\2026\ai\rsa')
print(res.stdout[:2500])
print(res.stderr[:500])
