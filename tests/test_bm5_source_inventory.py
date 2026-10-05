from scripts.inventory_bm5_multigenerator_source import rank, stable_file_row


def test_stable_file_row_accepts_pdb_and_capri_style_four_char_ids():
    pdb = stable_file_row({
        "key": "3RVW.tar.gz",
        "size": 1234567,
        "checksum": "md5:0123456789abcdef0123456789abcdef",
        "links": {"content": "https://example.test/3RVW"},
    })
    capri = stable_file_row({
        "key": "CP57.tar.gz",
        "size": 7654321,
        "checksum": "md5:abcdef0123456789abcdef0123456789",
        "links": {"content": "https://example.test/CP57"},
    })
    assert pdb["target_id"] == "3RVW"
    assert capri["target_id"] == "CP57"


def test_source_rank_is_deterministic_and_case_normalized():
    assert rank("3rvw") == rank("3RVW")
    assert rank("3RVW") != rank("CP57")


def test_stable_file_row_rejects_non_archive_and_missing_md5():
    try:
        stable_file_row({"key": "3RVW.zip", "size": 1, "checksum": "md5:x", "links": {}})
    except ValueError as exc:
        assert "file name" in str(exc)
    else:
        raise AssertionError("non tar.gz source must fail")

    try:
        stable_file_row({"key": "3RVW.tar.gz", "size": 1, "checksum": "sha256:x", "links": {}})
    except ValueError as exc:
        assert "MD5" in str(exc)
    else:
        raise AssertionError("non-MD5 source checksum must fail")
