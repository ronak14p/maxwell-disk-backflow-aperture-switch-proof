"""Emit a deterministic transcript for byte comparison with REPLAY.txt."""
from pathlib import Path
import ast
import subprocess
import sys

root = Path(__file__).resolve().parent
parts = []
for file in ('verify.py','crosscheck.py','negative_controls.py','replay.py'):
    tree = ast.parse((root.joinpath(file)).read_bytes())
    for node in ast.walk(tree):
        if (isinstance(node,(ast.Assert,ast.Div)) or
                isinstance(node,ast.Constant) and isinstance(node.value,(float,complex))):
            raise RuntimeError('arithmetic audit failed in '+file)
    if file!='replay.py':
        parts.append(subprocess.check_output(
            [sys.executable,'-I','-S','-O','-B',file],cwd=root))
sys.stdout.buffer.write(b'AST audit PASS | 4 scripts, no asserts, true division or inexact literals\n'
                        +b''.join(parts))
