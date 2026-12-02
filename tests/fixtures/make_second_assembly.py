"""Regenerate the second fixture assembly, reference/TEST2, from reference/TEST.

    python3 tests/fixtures/make_second_assembly.py

Every dataset is processed on two assemblies (PLAN.md §4.1), so the fixtures
need two. TEST2 is the same fixture genome assembled differently, as a second
assembly of one species is:

* chr1 is split into two contigs, ctgA (chr1:0-10000) and ctgB (chr1:10000-20000),
  at a point inside an intergenic region;
* chr2 is reverse-complemented and named ctgC, so its genes change strand;
* the annotation is another release: genes G1..G4 are K1..K4, and the
  transcripts carry other accessions.

The fixture reads were simulated from TEST. They map to TEST2 as well, apart
from the few that span the chr1 break, so a real run can be checked against
the same truth on both assemblies. Nothing shares coordinates, sequence names
or gene IDs between the two, which is what keeps a test honest about never
mixing them. GENE_MAP below is the fixtures' gene ID map between the two.

Deterministic: derived from the committed TEST files only. Run it after
make_fixtures.py or make_rnaseq_fixtures.py change them.
"""
from __future__ import annotations

from pathlib import Path

HERE = Path(__file__).resolve().parent
SRC = HERE / "reference" / "TEST"
DEST = HERE / "reference" / "TEST2"

BREAK = 10_000                      # chr1 is cut here
CONTIGS = ["ctgA", "ctgB", "ctgC"]  # order in genomic.fna and in every BED
GENE_MAP = {"G1": "K1", "G2": "K2", "G3": "K3", "G4": "K4"}
FLIP = {"+": "-", "-": "+", ".": "."}
COMP = str.maketrans("ACGT", "TGCA")
WIDTH = 80


def read_fasta(path: Path) -> dict[str, str]:
    out: dict[str, list[str]] = {}
    name = None
    for line in path.read_text().splitlines():
        if line.startswith(">"):
            name = line[1:].split()[0]
            out[name] = []
        elif name:
            out[name].append(line.strip())
    return {k: "".join(v) for k, v in out.items()}


def wrap(seq: str) -> str:
    return "\n".join(seq[i:i + WIDTH] for i in range(0, len(seq), WIDTH))


def lift(chrom: str, start: int, end: int, strand: str, chr2_len: int) -> list[tuple[str, int, int, str]]:
    """A TEST interval in TEST2 coordinates; two pieces when it spans the chr1 break."""
    if chrom == "chr2":
        return [("ctgC", chr2_len - end, chr2_len - start, FLIP[strand])]
    if end <= BREAK:
        return [("ctgA", start, end, strand)]
    if start >= BREAK:
        return [("ctgB", start - BREAK, end - BREAK, strand)]
    return [("ctgA", start, BREAK, strand), ("ctgB", 0, end - BREAK, strand)]


def main() -> None:
    genome = read_fasta(SRC / "genomic.fna")
    chr1, chr2 = genome["chr1"], genome["chr2"]
    seqs = {"ctgA": chr1[:BREAK], "ctgB": chr1[BREAK:], "ctgC": chr2.translate(COMP)[::-1]}
    DEST.mkdir(parents=True, exist_ok=True)
    (DEST / "genomic.fna").write_text("".join(f">{c}\n{wrap(seqs[c])}\n" for c in CONTIGS))

    (DEST / "features").mkdir(exist_ok=True)
    order = {c: i for i, c in enumerate(CONTIGS)}
    for bed in sorted((SRC / "features").glob("*.bed")):
        rows = []
        for line in bed.read_text().splitlines():
            chrom, start, end, name, score, strand = line.split("\t")
            pieces = lift(chrom, int(start), int(end), strand, len(chr2))
            if len(pieces) > 1 and name != "intergenic":
                raise SystemExit(f"{bed.name}: {name} spans the chr1 break at {BREAK}; move BREAK")
            rows += [(c, s, e, GENE_MAP.get(name, name), score, st) for c, s, e, st in pieces]
        rows.sort(key=lambda r: (order[r[0]], r[1], r[2], r[3], r[5]))
        (DEST / "features" / bed.name).write_text("".join("\t".join(map(str, r)) + "\n" for r in rows))

    # The same transcripts under another release's accessions and gene IDs.
    tx_map = {}
    lines = []
    for line in (SRC / "rna.fna").read_text().splitlines():
        if line.startswith(">"):
            old, _, rest = line[1:].partition(" ")
            new = old.replace("_9", "_8", 1)
            tx_map[old] = new
            for g, k in GENE_MAP.items():
                rest = rest.replace(f"({g})", f"({k})")
            line = f">{new} {rest}"
        lines.append(line)
    (DEST / "rna.fna").write_text("\n".join(lines) + "\n")
    (DEST / "tx2gene.tsv").write_text("".join(
        f"{tx_map[tx]}\t{GENE_MAP[gene]}\n"
        for tx, gene in (ln.split("\t") for ln in (SRC / "tx2gene.tsv").read_text().splitlines())))
    print(f"wrote {DEST}: {', '.join(f'{c} {len(seqs[c])} bp' for c in CONTIGS)}")


if __name__ == "__main__":
    main()
