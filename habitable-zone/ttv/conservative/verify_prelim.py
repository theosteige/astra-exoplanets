from pathlib import Path
import sys,ast
for p in Path(__file__).resolve().parent.glob('*.py'):
 ast.parse(p.read_text())
print('Syntax verified')
