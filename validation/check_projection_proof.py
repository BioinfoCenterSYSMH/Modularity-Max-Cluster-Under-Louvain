"""Rebuild the Simple reference dependencies and the projection lemma in a fresh directory."""
import argparse
import os
from pathlib import Path
import subprocess
import tempfile
import zipfile


def check(lean, mathlib):
    release = Path(__file__).resolve().parents[1]
    dependencies = [mathlib / ".lake/build/lib/lean"]
    dependencies.extend(path / ".lake/build/lib/lean" for path in
                        sorted((mathlib / ".lake/packages").iterdir()) if path.is_dir())
    with zipfile.ZipFile(release / "proofs/Louvain_Lean_proof.zip") as source, tempfile.TemporaryDirectory() as tmp:
        folder = Path(tmp)
        modules = {Path(name).stem: source.read(name) for name in source.namelist() if name.endswith(".lean")}
        for name in ("AutoProjection", "ProjectionDomain"):
            modules[name] = (release / "proofs" / (name + ".lean")).read_bytes()
        built = set()
        env = dict(os.environ, LEAN_PATH=os.pathsep.join(map(str, [folder, *dependencies])))

        def build(name):
            if name in built:
                return
            code = modules[name]
            for line in code.decode("utf-8-sig").splitlines():
                if line.startswith("import "):
                    for dep in line.split()[1:]:
                        if dep in modules:
                            build(dep)
            (folder / (name + ".lean")).write_bytes(code)
            run = subprocess.run([str(lean), "-DwarningAsError=true", "-o", name + ".olean", name + ".lean"],
                                 cwd=folder, env=env, capture_output=True, text=True, encoding="utf8")
            if run.returncode or "sorryAx" in run.stdout:
                raise RuntimeError(run.stdout + run.stderr)
            built.add(name)
            if name in ("AutoProjection", "ProjectionDomain"):
                print(run.stdout.strip())

        build("ProjectionDomain")
        print(f"Checked {len(built)} modules against the supplied reference sources and mathlib 4.19.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("lean", type=Path)
    parser.add_argument("mathlib", type=Path)
    args = parser.parse_args()
    check(args.lean.resolve(strict=True), args.mathlib.resolve(strict=True))
