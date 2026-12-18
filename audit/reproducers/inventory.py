#!/usr/bin/env python3
"""Static navigation index, no imports from the project."""
from pathlib import Path
import ast,hashlib,re
files=[Path('README.md'),Path('uv.lock'),Path('pyproject.toml')]
for root in ('src','scripts','tests','research_notes','reports','pandora_review','.k318c_frozen','results_corrected/code','results_corrected/code_baseline','results_corrected/kepler/k359d'):
 files+=sorted(p for p in Path(root).rglob('*') if p.suffix in {'.py','.md','.json','.html'} and p.is_file())
files+=sorted(Path('.').glob('results*/SUMMARY.md'))
print('file\tsha256\tlines\tenvironment literals\tfunctions / sections / predicates')
for p in files:
 b=p.read_bytes()
 s=b.decode()
 nav=[]
 if p.suffix=='.py':
  for a in sorted(ast.walk(ast.parse(s)),key=lambda a:getattr(a,'lineno',0)):
   if isinstance(a,(ast.ClassDef,ast.FunctionDef)):nav.append(f'{a.lineno} {a.name}')
   if isinstance(a,(ast.If,ast.IfExp,ast.While,ast.Assert)):nav.append(f'{a.lineno} ?{ast.unparse(a.test)}')
 elif p.suffix=='.md':
  nav=[f'{i} {l}' for i,l in enumerate(s.splitlines(),1) if l.startswith('#')]
 print(p,hashlib.sha256(b).hexdigest(),len(s.splitlines()),','.join(sorted(set(re.findall(r'(?:EXOMOONS|FPR|E2E|V2)_[A-Z_0-9]+',s)))),' | '.join(nav).replace('\t',' '),sep='\t')
