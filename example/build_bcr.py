"""Optional rebuild from the four RCSB entity FASTA records. No Python needed for plotting."""
import csv
from pathlib import Path
import sys

from Bio import SeqIO
from anarci import anarci

# (antibody, PDB, heavy entity, light entity, expected light locus)
pairs = [
    ("Trastuzumab", "1N8Z", 2, 1, "K"),
    ("Pertuzumab", "1S78", 3, 2, "K"),
    ("Aducanumab", "6CO3", 2, 1, "K"),
    ("Belimumab", "5Y9J", 2, 1, "L"),
]
records = {r.id.split("|")[0]: str(r.seq) for r in SeqIO.parse(sys.argv[1], "fasta")}
keys = [f"{pdb}_{entity}" for _, pdb, h, l, _ in pairs for entity in (h, l)]
numbered, details, _ = anarci(
    [(key, records[key]) for key in keys], scheme="imgt", allow=set("HKL"),
    allowed_species=["human"], assign_germline=True,
)
rows = []
for i, (name, pdb, h, l, locus) in enumerate(pairs):
    row = dict(id=name, pdb=pdb, heavy_entity=h, light_entity=l, light_type="IG"+locus)
    for k, chain in enumerate(("h", "l")):
        j = 2 * i + k
        assert len(numbered[j]) == 1
        info = details[j][0]
        assert info["chain_type"] == ("H" if k == 0 else locus)
        aa, start, end = numbered[j][0]
        seq = "".join(a for _, a in aa if a != "-")
        assert seq == records[keys[j]][start:end+1]
        for segment in ("v", "j"):
            # Closest human germline matches, not inferred original rearrangements.
            field = "igh"+segment if k == 0 else segment+"_light"
            row[field] = info["germlines"][segment+"_gene"][0][1]
        for n, (lo, hi) in enumerate(((27, 38), (56, 65), (105, 117)), 1):
            loop = "".join(a for (pos, _), a in aa if lo <= pos <= hi and a != "-")
            assert loop and loop in seq
            row[f"cdr{n}{chain}"] = loop
    rows.append(row)

with Path(__file__).with_name("bcr.csv").open("w", newline="") as out:
    writer = csv.DictWriter(out, fieldnames=rows[0], lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)
