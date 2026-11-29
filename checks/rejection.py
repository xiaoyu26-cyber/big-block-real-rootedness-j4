"""Five edited copies of the first dyadic record must fail the finite verifier."""
from pathlib import Path
import subprocess
import sys

verifier, table = map(Path, sys.argv[1:])
with table.open() as rows:
    record = rows.readline().split()
assert record[:2] == ['4','1']
cases = {
    'valid': record,
    'wrong index': ['4','2',*record[2:]],
    'missing row': [],
    'reversed interval': [*record[:2],record[3],record[2],*record[4:]],
    'same sign': [*record[:2],'0x1p+0','0x1p+1',*record[4:]],
    'extra data': [*record,'extra'],
}
for name, fields in cases.items():
    path = Path('test-record.tsv')
    path.write_text(' '.join(fields)+'\n')
    result = subprocess.run([verifier.resolve(),'4',path],capture_output=True)
    assert (result.returncode == 0) == (name == 'valid'), name
    print(name, result.returncode)
print('PASS valid control accepted and five corruptions rejected')
