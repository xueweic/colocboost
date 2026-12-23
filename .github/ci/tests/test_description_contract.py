from pathlib import Path
import re


ROOT = Path(__file__).resolve().parents[3]


def test_optional_description_date_has_iso_format():
    lines = (ROOT / "DESCRIPTION").read_text(encoding="utf-8").splitlines()
    dates = [line.removeprefix("Date:").strip() for line in lines if line.startswith("Date:")]
    assert len(dates) <= 1
    if dates:
        assert re.fullmatch(r"\d{4}-\d{2}-\d{2}", dates[0])
