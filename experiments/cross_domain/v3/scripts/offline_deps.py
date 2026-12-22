"""Provision only pinned non-MML packages from an existing, read-only CPython install."""
import base64
import hashlib
from importlib.metadata import distributions
import json
import os
from pathlib import Path
import shutil
import sys
import sysconfig

home = Path(os.environ["MML_V3_HOME"]).resolve()
source = Path(os.environ["MML_V2_HOME"]) / "venv/Lib/site-packages"
dest = Path(sysconfig.get_path("purelib")).resolve()
assert sys.prefix != sys.base_prefix and dest.is_relative_to(home)
assert sys.version_info[:2] == (3, 12)
lock = dict(line.split("==") for line in
            (Path(__file__).resolve().parents[1]/"requirements.txt").read_text().splitlines() if line)
log = {}
for d in distributions(path=[str(source)]):
    name = d.metadata["Name"]
    if name not in lock:
        continue
    assert not name.lower().startswith("mml") and d.version == lock[name]
    records = []
    for f in d.files:
        if ".." in f.parts or f.suffix == ".pyc":
            continue
        src, target = (source/f).resolve(), (dest/f).resolve()
        assert src.is_relative_to(source.resolve()) and target.is_relative_to(dest)
        assert not f.name.startswith(("mml_native", "mml9044"))
        check = hashlib.sha256(src.read_bytes()).digest()
        if f.hash:
            assert f.hash.mode == "sha256"
            assert base64.urlsafe_b64encode(check).rstrip(b"=").decode() == f.hash.value, f
        records.append((str(f), check.hex()))
        if not target.exists():
            target.parent.mkdir(parents=True, exist_ok=True)
            shutil.copyfile(src,target)
        assert hashlib.sha256(target.read_bytes()).digest() == check
    log[name] = dict(version=d.version, files=len(records),
                     inventory_sha256=hashlib.sha256(json.dumps(sorted(records)).encode()).hexdigest())
assert set(lock)==set(log), set(lock)-set(log)
(home/"build/dependencies.json").write_text(json.dumps(log,indent=2))
print("Verified offline runtime dependencies",len(log))
