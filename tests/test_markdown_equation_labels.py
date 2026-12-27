import re
from pathlib import Path


def test_generated_manuscript_preserves_source_equation_labels():
    root = Path(__file__).resolve().parents[1]
    labels = re.compile(r"\\label\{([^}]+)\}")
    source = set()
    for path in (root / "site/components").glob("*.html"):
        source.update(labels.findall(path.read_text()))
    manuscripts = list(root.glob("D*-TEP-*.md"))
    assert len(manuscripts) == 1
    generated = set(labels.findall(manuscripts[0].read_text()))
    assert source
    assert generated == source
