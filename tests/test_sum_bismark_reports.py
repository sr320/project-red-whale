"""workflows/methylation/bin/sum_bismark_reports.sh: chunk reports summed into one Bismark report."""
from __future__ import annotations

import importlib.util
import subprocess
import sys

import pytest
from conftest import REPO

SCRIPT = REPO / "workflows/methylation/bin/sum_bismark_reports.sh"
_spec = importlib.util.spec_from_file_location("methylome_qc", REPO / "workflows/methylation/bin/methylome_qc.py")
qc = importlib.util.module_from_spec(_spec)
sys.modules["methylome_qc"] = qc
_spec.loader.exec_module(qc)

PE = """Bismark report for: S_val_1.fq.gz and S_val_2.fq.gz (version: v0.24.2)
Bismark was run with Bowtie 2 against the bisulfite genome of /g/ with the specified options: -q --score-min L,0,-0.6

Final Alignment report
======================
Sequence pairs analysed in total:\t{total}
Number of paired-end alignments with a unique best hit:\t{unique}
Mapping efficiency:\t{eff}% 
Sequence pairs with no alignments under any condition:\t{none}

Final Cytosine Methylation Report
=================================
Total methylated C's in CpG context:\t{m}
Total unmethylated C's in CpG context:\t{u}
C methylated in CpG context:\t{cpg}%

Bismark completed in 0d 1h 2m 3s
"""

SE = """Bismark report for: S_trimmed.fq.gz (version: v0.24.2)
Sequences analysed in total:\t{total}
Number of alignments with a unique best hit from the different alignments:\t{unique}
Mapping efficiency:\t{eff}%
"""


def _run(tmp_path, texts):
    paths = []
    for i, t in enumerate(texts):
        p = tmp_path / f"S.chunk{i + 1:04d}_PE_report.txt"
        p.write_text(t)
        paths.append(str(p))
    return subprocess.run(["bash", str(SCRIPT), "S", *paths], check=True, capture_output=True, text=True).stdout


def test_paired_end_counts_summed_and_percentages_recomputed(tmp_path):
    out = _run(tmp_path, [
        PE.format(total=100, unique=60, eff="60.0", none=40, m=10, u=90, cpg="10.0"),
        PE.format(total=300, unique=120, eff="40.0", none=180, m=50, u=150, cpg="25.0"),
    ])
    assert out.startswith("Bismark report for: S (sum of 2 chunk reports; version: v0.24.2)")
    assert "Sequence pairs analysed in total:\t400\n" in out
    assert "Number of paired-end alignments with a unique best hit:\t180\n" in out
    assert "Mapping efficiency:\t45.0% \n" in out          # 180 / 400, not the mean of 60 and 40
    assert "C methylated in CpG context:\t20.0%\n" in out  # 60 / 300
    assert "Bismark completed" not in out
    assert qc.parse_alignment_report(out) == {"pairs_or_reads": 400, "mapping_pct": 45.0}


def test_single_end(tmp_path):
    out = _run(tmp_path, [SE.format(total=10, unique=9, eff="90.0"), SE.format(total=30, unique=21, eff="70.0")])
    assert qc.parse_alignment_report(out) == {"pairs_or_reads": 40, "mapping_pct": 75.0}


def test_needs_a_report(tmp_path):
    with pytest.raises(subprocess.CalledProcessError):
        _run(tmp_path, [])
