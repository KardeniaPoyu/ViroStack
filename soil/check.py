"""Is a module finished? python check.py [NAME ...]   (no name: every module, and the shared tests)

For each module: its files and module.yaml are complete, its tests pass, its example runs, the example gives
the same tables twice, and summary.json is a valid record. Exit code 0 only when everything holds.
"""

from __future__ import annotations

import hashlib
import json
import os
import shutil
import subprocess
import sys
from pathlib import Path

import yaml

ROOT = Path(__file__).resolve().parent
KEYS = {"name", "title", "question", "inputs", "settings", "outputs", "tools", "example"}


def environment(folder: Path) -> tuple[str, dict[str, str]]:
    """(python, environment variables): the shared environment, or the module's own from env.yaml."""
    if not (folder / "env.yaml").is_file():
        return sys.executable, dict(os.environ)
    digest = hashlib.sha256((folder / "env.yaml").read_bytes()).hexdigest()[:12]
    prefix = ROOT / ".envs" / f"{folder.name}-{digest}"
    if not (prefix / "ready").is_file():
        tool = next((t for t in ("micromamba", "mamba", "conda") if shutil.which(t)), None)
        if tool is None:
            raise SystemExit("env.yaml needs micromamba, mamba or conda: run bash setup.sh first")
        shutil.rmtree(prefix, ignore_errors=True)
        verb = ["create"] if tool == "micromamba" else ["env", "create"]
        command = [tool, *verb, "-y", "-q", "-p", str(prefix), "-f", str(folder / "env.yaml")]
        subprocess.run(command, check=True)
        (prefix / "ready").touch()
    path = f"{prefix / 'bin'}{os.pathsep}{os.environ['PATH']}"
    return str(prefix / "bin/python"), {**os.environ, "PATH": path, "CONDA_PREFIX": str(prefix)}


def bilingual(value) -> bool:
    return isinstance(value, dict) and all(isinstance(value.get(k), str) and value[k] for k in ("zh", "en"))


def manifest_problems(folder: Path) -> tuple[dict, list[str]]:
    problems = [
        f"no {name}" for name in ("module.yaml", "run.py", "README.md") if not (folder / name).is_file()
    ]
    if not list((folder / "tests").glob("test_*.py")):
        problems.append("no tests/test_*.py")
    if problems:
        return {}, problems
    spec = yaml.safe_load((folder / "module.yaml").read_text(encoding="utf-8"))
    if set(spec) != KEYS:
        return {}, [f"module.yaml: keys must be {sorted(KEYS)}, found {sorted(spec)}"]
    if spec["name"] != folder.name:
        problems.append("module.yaml: name is not the folder's name")
    problems += [
        f"module.yaml: {key} needs zh and en" for key in ("title", "question") if not bilingual(spec[key])
    ]
    for section, needed in (("inputs", "required"), ("settings", "default")):
        for name, item in (spec[section] or {}).items():
            if not bilingual(item) or needed not in item:
                problems.append(f"module.yaml: {section}.{name} needs {needed}, zh and en")
    for tool in spec["tools"]:
        if set(tool) != {"name", "version", "licence", "citation"}:
            problems.append(f"module.yaml: tool {tool} needs name, version, licence and citation")
    return spec, problems


def run_example(folder: Path, spec: dict, python: str, env: dict, out: Path) -> str | None:
    shutil.rmtree(out, ignore_errors=True)
    command = [python, str(folder / "run.py"), "--out", str(out)]
    for name, path in spec["example"]["inputs"].items():
        command += ["--input", f"{name}={ROOT / path}"]
    for name, value in (spec["example"].get("settings") or {}).items():
        command += ["--set", f"{name}={json.dumps(value, ensure_ascii=False)}"]
    done = subprocess.run(command, cwd=ROOT, env=env, capture_output=True, text=True)
    return None if done.returncode == 0 else (done.stderr or done.stdout)[-1500:]


def result_problems(spec: dict, first: Path, second: Path) -> list[str]:
    problems = [f"example did not write {name}" for name in spec["outputs"] if not (first / name).is_file()]
    extra = sorted({p.name for p in first.iterdir()} - set(spec["outputs"]))
    if extra:
        problems.append(f"example wrote files that outputs does not list: {', '.join(extra)}")
    for path in sorted(first.iterdir()):
        if path.suffix in (".tsv", ".json") and path.read_bytes() != (second / path.name).read_bytes():
            problems.append(f"{path.name} differs between two runs of the same input")
    if problems:
        return problems
    record = json.loads((first / "summary.json").read_text(encoding="utf-8"))
    if record.get("module") != spec["name"] or record.get("schema_version") != 1:
        problems.append("summary.json was not written with community.write_summary")
    elif record["state"] != "completed" or not record["findings"]:
        problems.append("the example must be a case the module can answer, with findings")
    elif not record["limits"]:
        problems.append("summary.json: limits is empty; every analysis has something it cannot show")
    return problems


def check(folder: Path) -> list[str]:
    spec, problems = manifest_problems(folder)
    if problems:
        return problems
    python, env = environment(folder)
    tests = subprocess.run(
        [python, "-m", "pytest", "-q", str(folder / "tests")],
        cwd=ROOT,
        env=env,
        capture_output=True,
        text=True,
    )
    if tests.returncode:
        return [f"tests fail:\n{tests.stdout[-2500:]}{tests.stderr[-500:]}"]
    runs = [ROOT / "out/check" / folder.name / n for n in ("1", "2")]
    for out in runs:
        if error := run_example(folder, spec, python, env, out):
            return [f"example fails:\n{error}"]
    return result_problems(spec, *runs)


def main(names: list[str]) -> int:
    folders = [ROOT / "modules" / n for n in names] or sorted(
        p for p in (ROOT / "modules").iterdir() if p.is_dir()
    )
    failed = 0
    for folder in folders:
        problems = check(folder) if folder.is_dir() else ["no such module"]
        failed += bool(problems)
        print(
            f"{'FAIL' if problems else 'ok  '} {folder.name}",
            *(f"  - {p}" for p in problems),
            sep="\n",
            flush=True,
        )
    targets = [str(f) for f in folders if f.is_dir()] if names else ["."]
    steps = [["ruff", "format", "--check", *targets], ["ruff", "check", *targets]]
    if not names:
        steps.append([sys.executable, "-m", "pytest", "-q", "tests"])
    for step in steps:
        done = subprocess.run(step, cwd=ROOT, capture_output=True, text=True)
        if done.returncode:
            failed += 1
            print(f"FAIL {' '.join(step)}\n{(done.stdout + done.stderr)[-2500:]}")
    print("all checks passed" if not failed else f"{failed} failed")
    return 1 if failed else 0


if __name__ == "__main__":
    raise SystemExit(main(sys.argv[1:]))
