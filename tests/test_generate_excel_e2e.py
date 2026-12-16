"""generate_excel_run de principio a fin sobre un proyecto sintético (sin snippy)."""
import pandas as pd

import resfinder_run
from generate_excel_run import generate_excel_run
from test_resfinder_filter import region

P = "FAKEPROJ"


def make_project(root, monkeypatch):
    a = root / P / f"ANALYSIS_{P}"
    files = {
        f"oprD_results/{P}_oprD_results.csv":
            "sample_name;oprD;oprD_REFERENCE;bit_score;gaps;identity\n"
            "S01;Q142X;PAO1;800.1;0;99.1\nS02;Not complete (1-300);PAO1;-1;-1;-1\n",
        f"PDC_results/{P}_PDC_results.csv":
            "sample_name;PDC;PDC_REFERENCE;bit_score;gaps;identity\n"
            "S01;T105A, V205L;PDC-3 (WP_000000001.1);700.5;0;99.5\nS02;;PDC-1 (WP_000000002.1);710.0;0;100\n",
        f"mlst_results/{P}_mlst_results.csv":
            "sample_name;scheme;sequence_type;alleles\n"
            "S01;paeruginosa;175;acsA(28) aroE(22)\nS02;paeruginosa;235;acsA(38) aroE(11)\n",
        f"gene_absence_results/{P}_gene_absence_results.csv":
            "sample_name;PA2023;PA2018;PA2020;PA2019;PA4522\nS01;;;ABSENT;;\nS02;;;;;\n",
        f"piuAD_results/{P}_piuAD_results.csv":
            "sample_name;piuA/D;piuA/D_REFERENCE;gaps;identity\nS01;piuD;PAO1;0;99.0\nS02;piuA;PAO1;0;100\n",
    }
    for rel, txt in files.items():
        (a / rel).parent.mkdir(parents=True, exist_ok=True)
        (a / rel).write_text(txt)
    csvdir = a / "resfinder_results" / "csv_samples"
    csvdir.mkdir(parents=True)
    monkeypatch.setitem(resfinder_run.config, "DATABASE_PATH", str(root / "db"))
    full, _ = resfinder_run.filter_output({"seq_regions": {0: region("blaVIM-2", phenotypes=("meropenem",))}})
    (csvdir / "S01.fullcoverage.csv").write_text(full)
    return a


def test_generate_excel_summary(tmp_path, monkeypatch):
    a = make_project(tmp_path, monkeypatch)
    generate_excel_run(P, config={"PROJECTS_PATH": str(tmp_path), "DATABASE_PATH": str(tmp_path / "db")})
    df = pd.read_excel(a / f"{P}_summary.xlsx", sheet_name="Summary", index_col=0)

    assert df.index.name == "Isolate ID"
    assert sorted(df.index) == ["S01", "S02"]
    cols = list(df.columns)
    assert cols[:4] == ["Error en:", "ST", "MLST allelic profile", "Acquired beta-lactamases"]
    assert df["Error en:"].isna().all()                    # sin fallos registrados
    for c in ["oprD", "oprD_reference-strain", "aminoacid substitutions (vs PDC-1)",
              "PDC variant (RefSeq protein ID)", "PA2020_mexZ", "piuA/D", "piuA/D_REFERENCE"]:
        assert c in cols
    assert df.loc["S01", "ST"] == 175
    assert df.loc["S01", "Acquired beta-lactamases"] == "blaVIM-2 (100.00%)"
    assert df.loc["S01", "aminoacid substitutions (vs PDC-1)"] == "T105A, V205L"
    assert df.loc["S01", "PA2020_mexZ"] == "ABSENT"
    assert df.loc["S02", "piuA/D"] == "piuA"
