"""File-adapter tests using the real shared cbio-refkb GI implementation."""
import json
from pathlib import Path
import subprocess
import sys


SCRIPT = Path(__file__).resolve().parents[1] / "scripts/wes_genomic_index.py"


def run_adapter(tmp_path, extra=None):
    mask, seg, out = tmp_path / "mask.bed", tmp_path / "segments.tsv", tmp_path / "gi.json"
    mask.write_text("chr1\t5000\t6000\n")
    seg.write_text("sample\tchrom\tstart\tend\tsegment_mean\ttotal_cn\tnum_probes\n"
                   "S1\t1\t1\t1000\t0.5\t5\t10\n"
                   "S1\t2\t1\t1000\t-0.5\t3\t12\n")
    cmd = [sys.executable, str(SCRIPT), "--segments", str(seg), "--mask-bed", str(mask),
           "--genome-build", "GRCh38", "--mask-build", "GRCh38", "--coordinates",
           "1-based-inclusive", "--sample", "S1", "--min-probes", "10", "--out", str(out)]
    return cmd + (extra or []), seg, out


def test_wes_adapter_uses_core_and_marks_fga_unavailable(tmp_path):
    cmd, _, out = run_adapter(tmp_path)
    subprocess.run(cmd, check=True)
    result = json.loads(out.read_text())
    assert (result["A"], result["C"], result["GI"]) == (2, 2, 2)
    assert result["fraction_genome_altered"] is None
    assert result["parameters"]["min_probes"] == 10
    assert result["gi_core_sha256"]
    assert "array_cutoffs_not_validated_for_wes" in result["qc_flags"]


def test_absolute_ploidy_and_input_mismatch(tmp_path):
    cmd, seg, out = run_adapter(tmp_path, ["--mode", "absolute_cn", "--ploidy", "4"])
    subprocess.run(cmd, check=True)
    assert json.loads(out.read_text())["GI"] == 2
    previous = out.read_bytes()
    seg.write_text(seg.read_text().replace("S1\t2", "S2\t2"))
    result = subprocess.run(cmd, capture_output=True, text=True)
    assert result.returncode != 0
    assert "sample values" in result.stderr
    assert out.read_bytes() == previous


def test_rejects_different_genome_builds(tmp_path):
    cmd, _, out = run_adapter(tmp_path)
    cmd[cmd.index("--mask-build") + 1] = "GRCh37"
    result = subprocess.run(cmd, capture_output=True, text=True)
    assert result.returncode != 0
    assert "builds do not match" in result.stderr
    assert not out.exists()
