"""Regenerate the two six-bit construction certificates and compare all fields."""
import json
from pathlib import Path
import mixed
import ring

def generate(d):
    if d == 1:
        g, _, w, rows, _ = ring.build(5, 1)
        return dict(q=6, d=1, g=g, witness=w, rows=rows)
    g, _, _, _, w, rows, flips = mixed.mixed()
    return dict(q=6, d=2, g=g, witness=w, rows=rows, flips=flips)

if __name__ == '__main__':
    import sys
    for d in (1, 2):
        path = Path(__file__).with_name(f'q6-d{d}.json')
        data = json.dumps(generate(d), indent=1)
        if sys.argv[1:] == ['--write']:
            path.write_text(data+'\n', encoding='utf-8')
        if json.loads(path.read_text()) != json.loads(data):
            raise ValueError(f'Certificate mismatch in {path.name}')
        print(path.name, 'regenerated and matched')
