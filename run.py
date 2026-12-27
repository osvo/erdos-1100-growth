"""Rebuild the certificates in memory and compare with the published files."""
import csv
import io
import json
from pathlib import Path
import checks
import small

root = Path(__file__).resolve().parent
if not __debug__:
    raise SystemExit("Run Python without -O.")
data = json.dumps(checks.main(), indent=2, sort_keys=True) + "\n"
assert data == (root/'checks.json').read_text(encoding='utf-8')
print('Marker, product, rounding, layer and exact prime checks passed.')
output = io.StringIO()
writer = csv.writer(output, lineterminator='\n')
writer.writerow(['k', 'bound', 'profiles', 'upper'])
lower = json.loads(data)['lower']
for k in range(1, 5):
    row = small.certificate(k)
    assert row[-1] == lower[k-1]
    writer.writerow(row)
    print(f'h({k}) = {row[-1]}  ({row[2]} primary profiles)')
assert output.getvalue() == (root/'small.csv').read_text(encoding='utf-8')
print('Both output files reproduced exactly.')
