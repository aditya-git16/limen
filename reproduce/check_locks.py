"""Compare the forecast files in this folder with the SHA-256 fingerprints recorded before the runs."""
import hashlib
from pathlib import Path

S = Path(__file__).resolve().parent / "work/sprint_017_full_solution"
ok, edited, absent, bad = 0, [], [], []
for line in (S / "LOCKS.log").read_text().splitlines():
    p = line.split()
    if len(p) != 4 or len(p[2]) != 64:
        continue
    f = S / p[3]
    if not f.exists():
        absent.append(p[3])
    elif hashlib.sha256(f.read_bytes()).hexdigest() == p[2]:
        ok += 1
    elif b"/path/to/limen" in f.read_bytes():
        edited.append(p[3])
    else:
        bad.append(p[3])
print(f"{ok} files match their recorded fingerprint")
print("local folder name replaced by /path/to/limen:", *edited)
print("not included here:", *absent)
print("DIFFERENT:", *bad)
raise SystemExit(bool(bad))
