"""Read the fixed Pinho round-10 input and reconstruct the fixed extension."""
from hashlib import sha256
import json
from pathlib import Path
from urllib.request import urlopen

ROOT=Path(__file__).resolve().parent
BASE='round17/upstream/pinho/c47/round10/certificates/c47_3537atoms_1.7070088508278.json'
CANDIDATE='round17/47a-preview-candidate.json'
EXTRA='round17/47a-preview-extra.json'
MANIFEST='round17/audit47/CANDIDATE-SHA256SUMS'
URL='https://raw.githubusercontent.com/rpinho/math-certificates/b0305555150c667fff78de0436c8066015c0065a/c47/round10/certificates/c47_3537atoms_1.7070088508278.json'


def checked(name,raw):
    if sha256(raw).hexdigest()!=hashes[name]:
        raise ValueError(f'SHA-256 mismatch: {name}')
    return raw


hashes={name:digest for digest,name in (row.split() for row in (ROOT/MANIFEST).read_text().splitlines())}
if not (ROOT/BASE).exists():
    with urlopen(URL,timeout=90) as response:
        data=checked(BASE,response.read())
    (ROOT/BASE).parent.mkdir(parents=True,exist_ok=True)
    (ROOT/BASE).write_bytes(data)
parent=json.loads(checked(BASE,(ROOT/BASE).read_bytes()))
extra=json.loads(checked(EXTRA,(ROOT/EXTRA).read_bytes()))
parent['witnesses']+=extra
encoded=(json.dumps(parent,separators=(',',':'))+'\n').encode()
(ROOT/CANDIDATE).write_bytes(checked(CANDIDATE,encoded))
print('Pinned parent and reconstructed candidate match the manifest')
