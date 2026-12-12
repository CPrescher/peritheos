import pytest


def test_audit_comparison_allows_only_small_float_drift(assert_audit_close):
    assert_audit_close({"fit": [158.00001], "rows": 49}, {"fit": [158.0], "rows": 49})
    with pytest.raises(AssertionError, match=r"report.fit\[0\]"):
        assert_audit_close({"fit": [159.0]}, {"fit": [158.0]})


@pytest.mark.parametrize(
    ("actual", "expected"),
    [
        ({"rows": 50}, {"rows": 49}),
        ({"status": "parity"}, {"status": "similar"}),
        ({"rows": 49.0}, {"rows": 49}),
        ({"fit": [1.0, 2.0]}, {"fit": [1.0]}),
        ({"extra": None}, {}),
    ],
)
def test_audit_comparison_keeps_metadata_and_structure_exact(
    assert_audit_close, actual, expected
):
    with pytest.raises(AssertionError):
        assert_audit_close(actual, expected)


def test_a_tree_snapshot_compares_exactly_and_reports_a_bounded_difference():
    from tests.conftest import TreeSnapshot, tree_difference

    left = TreeSnapshot({f"docs/{i}.md": b"line\n" * 2000 for i in range(3000)})
    right = TreeSnapshot(left)
    assert left == right and not (left != right)
    for i in range(40):
        right[f"docs/{i}.md"] = b"line\n" * 1999 + b"line\r\n"
    del right["docs/2999.md"]
    right["docs/new.md"] = b""
    assert left != right and left != dict(right)
    lines = tree_difference(left, right)
    assert lines[0] == (
        "tree snapshots differ in 42 of 3001 paths: "
        "40 changed, 1 only left, 1 only right"
    )
    assert lines[1].startswith("changed: docs/0.md, docs/1.md, docs/10.md")
    assert lines[1].endswith("(+35 more)")
    assert lines[2:4] == ["only left: docs/2999.md", "only right: docs/new.md"]
    assert "docs/0.md at byte 9999 (left 10000 bytes, right 10001 bytes)" in lines[4]
    assert lines[5] == "  left  " + repr(b"e\nline\nline\nline\n")
    assert lines[6] == "  right " + repr(b"e\nline\nline\nline\r\n")
    assert len(lines) == 7 and sum(map(len, lines)) < 800
    # A single changed byte is found although every length agrees.
    other = TreeSnapshot(left)
    other["docs/7.md"] = b"line\n" * 1000 + b"Line\n" + b"line\n" * 999
    assert left != other
    assert "docs/7.md at byte 5000" in tree_difference(left, other)[2]
    with pytest.raises(AssertionError) as failure:
        assert left == other
    assert "tree snapshots differ in 1 of 3000 paths" in str(failure.value)
    assert len(str(failure.value)) < 1000
