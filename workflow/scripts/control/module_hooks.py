"""Find Context extension methods in module directories, then import them on demand."""

import ast
import hashlib
import importlib.util
import sys
from functools import cache
from pathlib import Path
from types import MethodType

from control.modules import module_dirs


@cache
def hook_paths(repo: Path) -> dict[str, Path]:
    """Index public top-level hook functions without importing any module code."""
    paths: dict[str, Path] = {}
    for directory in module_dirs(repo):
        path = directory / "hooks.py"
        if not path.is_file():
            continue
        if not directory.resolve().is_relative_to(repo) or not path.resolve().is_relative_to(
            directory.resolve()
        ):
            raise ValueError(f"Module hooks must be inside their module: {path}")
        syntax = ast.parse(path.read_bytes(), filename=str(path))
        for node in syntax.body:
            if not isinstance(node, ast.FunctionDef) or node.name.startswith("_"):
                continue
            if node.name in paths:
                raise ValueError(
                    f"Context hook {node.name!r} is declared in both {paths[node.name]} and {path}"
                )
            paths[node.name] = path
    return paths


@cache
def load_hooks(path: Path):
    identity = hashlib.sha256(str(path).encode()).hexdigest()[:12]
    name = f"_virostack_hooks_{path.parent.name}_{identity}"
    spec = importlib.util.spec_from_file_location(name, path)
    if spec is None or spec.loader is None:
        raise ValueError(f"Cannot load module hooks from {path}")
    module = importlib.util.module_from_spec(spec)
    sys.modules[name] = module
    try:
        spec.loader.exec_module(module)
    except BaseException:
        sys.modules.pop(name, None)
        raise
    return module


def bind_hook(context, name: str):
    """Bind a method to the Context for the requested checkout or frozen release."""
    repo = object.__getattribute__(context, "repo")
    path = hook_paths(repo).get(name)
    if path is None:
        raise AttributeError(name)
    return MethodType(getattr(load_hooks(path), name), context)
