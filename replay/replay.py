#!/usr/bin/env python3
from pathlib import Path
from tempfile import TemporaryDirectory
from hashlib import sha256
import csv, subprocess, shutil, sys
root=Path(__file__).resolve().parent
if not __debug__:raise SystemExit("Run without -O so assertions are active")
for s in (root/"SHA256SUMS").read_text().splitlines():
    d,p=s.split("  ",1)
    if sha256((root/p).read_bytes()).hexdigest()!=d:raise SystemExit("Checksum failure "+p)
print("All file digests agree",flush=True)
with TemporaryDirectory() as d:
    p=Path(d)
    for name in ['verify_bases.py','verify_atoms.py']:
        shutil.copyfile(root/name,p/name)
        subprocess.run([sys.executable,name],cwd=d,check=True)
    for name in ['basis_summary.csv','active_bases.csv','exceptional_bases.csv','atom_checks.csv']:
        if (root/name).read_bytes()!=(p/name).read_bytes():raise SystemExit("Output mismatch "+name)
    rows=list(csv.DictReader((p/'basis_summary.csv').open()))
    assert len(rows)==226
    for key,count in dict(enumerated=343739,active=14662,isolated_interior=96,
                          empty_interior=328981,transitions=14436,one_pair_shifts=14392,
                          simultaneous_shifts=44).items():
        assert sum(int(x[key]) for x in rows)==count
    exc=list(csv.DictReader((p/'exceptional_bases.csv').open()))
    assert len(exc)==44 and sum(x['multiplicity']=='3' for x in exc)==2
    assert len(list(csv.DictReader((p/'atom_checks.csv').open())))==1050
print("PASS: reproduced all four CSVs byte for byte and checked the totals.")
