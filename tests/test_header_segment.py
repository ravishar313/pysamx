"""Unit tests for Phase 1A: AlignmentHeader, AlignedSegment, and SAM/BAM auxiliary tags."""

from __future__ import annotations

import array
import copy
import pickle

import pytest

from pysamx._pysamx import AlignedSegment, AlignmentHeader


# ---------------------------------------------------------------------------
# AlignmentHeader tests
# ---------------------------------------------------------------------------


def test_header_from_dict_and_roundtrip() -> None:
    d = {
        "HD": {"VN": "1.6", "SO": "coordinate"},
        "SQ": [
            {"SN": "chr1", "LN": 1000},
            {"SN": "chr2", "LN": 500, "AS": "hg38"},
        ],
        "RG": [{"ID": "rg1", "SM": "sample1"}],
        "PG": [{"ID": "bwa", "PN": "bwa", "VN": "0.7.17"}],
        "CO": ["hello world", "second comment"],
    }
    h = AlignmentHeader.from_dict(d)
    assert h.nreferences == 2
    assert len(h) == 5
    assert h.references == ("chr1", "chr2")
    assert h.lengths == (1000, 500)
    assert h.get_tid("chr1") == 0
    assert h.get_tid("chr2") == 1
    assert h.get_tid("chrM") == -1
    assert h.get_reference_name(0) == "chr1"
    assert h.get_reference_name(1) == "chr2"
    assert h.get_reference_name(-1) is None
    assert h.get_reference_length("chr1") == 1000
    assert h.get_reference_length("chr2") == 500
    assert h.is_valid_reference_name("chr1") is True
    assert h.is_valid_reference_name("nope") is False
    assert "SQ" in h
    assert "HD" in h
    assert "chr1" not in h
    assert h["SQ"] == d["SQ"]
    assert 123 not in h
    assert h.to_dict() == d
    assert str(h).startswith("@HD\tVN:1.6\tSO:coordinate\n")

    with pytest.raises((ValueError, KeyError)):
        h.get_reference_name(2)
    with pytest.raises((ValueError, KeyError)):
        h.get_reference_name(-2)
    with pytest.raises(KeyError):
        h.get_reference_length("missing")


def test_header_from_text_and_eq() -> None:
    txt = "@HD\tVN:1.6\n@SQ\tSN:chr1\tLN:200\n@SQ\tSN:chr2\tLN:300\n"
    h1 = AlignmentHeader.from_text(txt)
    h2 = AlignmentHeader.from_text(txt.rstrip("\n"))
    h3 = AlignmentHeader.from_dict(
        {"HD": {"VN": "1.6"}, "SQ": [{"SN": "chr1", "LN": 200}, {"SN": "chr2", "LN": 300}]}
    )
    assert h1 == h2
    assert h1 == h3
    assert h1 != "not a header"
    assert h1.copy() == h1
    assert copy.deepcopy(h1) == h1


def test_header_from_references() -> None:
    h = AlignmentHeader.from_references(["a", "b"], [100, 200], text="@HD\tVN:1.6\n")
    assert h.references == ("a", "b")
    assert h.lengths == (100, 200)
    assert "@SQ\tSN:a\tLN:100" in str(h)
    assert "@SQ\tSN:b\tLN:200" in str(h)

    h_nosq = AlignmentHeader.from_references(["x"], [42], add_sq_text=False)
    assert h_nosq.references == ("x",)
    assert h_nosq.lengths == (42,)
    assert h_nosq.get_tid("x") == 0

    with pytest.raises(ValueError):
        AlignmentHeader.from_references(["a"], [1, 2])
    with pytest.raises(ValueError):
        AlignmentHeader.from_references(["a"], [0])


def test_header_pickle(monkeypatch: pytest.MonkeyPatch) -> None:
    import pysamx

    # `__init__.py` isn't re-exporting yet; expose temporarily so pickle resolves `module="pysamx"`.
    monkeypatch.setattr(pysamx, "AlignmentHeader", AlignmentHeader, raising=False)
    h = AlignmentHeader.from_dict(
        {
            "HD": {"VN": "1.6"},
            "SQ": [{"SN": "chr1", "LN": 1000}],
            "CO": ["pickled"],
        }
    )
    for proto in range(pickle.HIGHEST_PROTOCOL + 1):
        h2 = pickle.loads(pickle.dumps(h, protocol=proto))
        assert h2 == h
        assert h2.to_dict() == h.to_dict()
        assert h2.references == ("chr1",)
        assert h2.lengths == (1000,)


# ---------------------------------------------------------------------------
# AlignedSegment core getters/setters & flags
# ---------------------------------------------------------------------------


def _sample_header() -> AlignmentHeader:
    return AlignmentHeader.from_dict(
        {
            "HD": {"VN": "1.6", "SO": "coordinate"},
            "SQ": [{"SN": "chr1", "LN": 10000}, {"SN": "chr2", "LN": 5000}],
        }
    )


def test_segment_empty_defaults() -> None:
    s = AlignedSegment()
    assert s.query_name is None
    assert s.flag == 0
    assert s.reference_id == -1
    assert s.reference_name is None
    assert s.reference_start == -1
    assert s.reference_end is None
    assert s.reference_length is None
    assert s.mapping_quality == 0
    assert s.cigartuples is None
    assert s.cigarstring is None
    assert s.next_reference_id == -1
    assert s.next_reference_name is None
    assert s.next_reference_start == -1
    assert s.template_length == 0
    assert s.query_sequence is None
    assert s.query_qualities is None
    assert s.query_qualities_str is None
    assert s.query_length == 0
    assert s.header is None
    assert s.infer_query_length() is None
    assert s.infer_read_length() is None
    assert s.modified_bases == {}
    assert s.modified_bases_forward == {}


def test_segment_setters_and_aliases() -> None:
    hdr = _sample_header()
    s = AlignedSegment(hdr)
    s.query_name = "read1"
    s.reference_name = "chr1"
    s.reference_start = 100
    s.mapping_quality = 42
    s.next_reference_name = "chr2"
    s.next_reference_start = 250
    s.template_length = 150
    s.query_sequence = "ACGTACGTAC"
    s.query_qualities = array.array("B", [30, 31, 32, 33, 34, 35, 36, 37, 38, 39])
    s.cigarstring = "2S6M2S"

    assert s.qname == "read1"
    assert s.tid == 0
    assert s.rname == 0
    assert s.reference_name == "chr1"
    assert s.pos == 100
    assert s.mapq == 42
    assert s.mrnm == 1
    assert s.next_reference_name == "chr2"
    assert s.mpos == 250
    assert s.tlen == 150
    assert s.seq == "ACGTACGTAC"
    assert s.query_qualities == array.array("B", range(30, 40))
    assert s.qual == "?@ABCDEFGH"
    assert s.query_length == 10
    assert s.cigartuples == [(4, 2), (0, 6), (4, 2)]
    assert s.cigar == [(4, 2), (0, 6), (4, 2)]
    assert s.cigarstring == "2S6M2S"
    assert s.query_alignment_start == 2
    assert s.qstart == 2
    assert s.query_alignment_end == 8
    assert s.qend == 8
    assert s.query_alignment_length == 6
    assert s.qlen == 6
    assert s.query_alignment_sequence == "GTACGT"
    assert s.query_alignment_qualities == array.array("B", [32, 33, 34, 35, 36, 37])
    assert s.reference_length == 6
    assert s.alen == 6
    assert s.reference_end == 106
    assert s.aend == 106
    assert s.infer_query_length() == 10
    assert s.infer_read_length() == 10
    assert s.bin >= 4680

    # Set qualities via string
    s.query_qualities_str = "IIIIIIIIII"
    assert list(s.query_qualities) == [40] * 10
    s.query_qualities = None
    assert s.query_qualities is None
    assert s.qual is None

    # Setting invalid qual length raises
    with pytest.raises(ValueError):
        s.query_qualities = [30, 31]

    # Setting reference_name to None unsets tid
    s.reference_name = None
    assert s.reference_id == -1
    assert s.reference_name is None


def test_segment_flags() -> None:
    s = AlignedSegment()
    for attr in [
        "is_paired",
        "is_proper_pair",
        "is_unmapped",
        "mate_is_unmapped",
        "is_reverse",
        "mate_is_reverse",
        "is_read1",
        "is_read2",
        "is_secondary",
        "is_qcfail",
        "is_duplicate",
        "is_supplementary",
    ]:
        assert getattr(s, attr) is False
        setattr(s, attr, True)
        assert getattr(s, attr) is True
        setattr(s, attr, False)
        assert getattr(s, attr) is False

    assert s.is_forward is True
    s.is_forward = False
    assert s.is_reverse is True
    assert s.is_forward is False

    assert s.mate_is_forward is True
    s.mate_is_forward = False
    assert s.mate_is_reverse is True

    assert s.is_mapped is True
    s.is_mapped = False
    assert s.is_unmapped is True

    assert s.mate_is_mapped is True
    s.mate_is_mapped = False
    assert s.mate_is_unmapped is True


# ---------------------------------------------------------------------------
# Coordinate methods, MD reconstruction, forward seq/qual
# ---------------------------------------------------------------------------


def test_coordinates_and_md_tag() -> None:
    hdr = _sample_header()
    s = AlignedSegment(hdr)
    s.query_name = "r_md"
    s.reference_id = 0
    s.reference_start = 10
    s.query_sequence = "ACGTAAAACCGG"  # 12bp
    s.query_qualities = array.array("B", list(range(20, 32)))
    # 2S + 3M (AC->G mismatch at ref 14?) wait:
    # qpos: 0,1 (S) | 2,3,4 (3M: G,T,A at 10,11,12) | 5 (I: A) | 6,7 (2M: A,A at 13,14) | D(15,16) | 8,9 (2M: C,C at 17,18) | N(19..21) | 10,11 (2M: G,G at 22,23)
    s.cigarstring = "2S3M1I2M2D2M3N2M"
    # MD for M(3)+M(2)+D(2)+M(2)+M(2): 4 match, 1 mismatch (T instead of A at 14), 2 del (GG), 4 match
    s.set_tag("MD", "4T0^GG4", value_type="Z")
    s.set_tag("NM", 3, value_type="i")

    assert s.get_blocks() == [(10, 13), (13, 15), (17, 19), (22, 24)]
    assert s.get_overlap(12, 18) == 4  # 12, 13, 14, 17
    assert s.get_overlap(100, 200) == 0

    assert s.get_reference_positions() == [10, 11, 12, 13, 14, 17, 18, 22, 23]
    assert s.get_reference_positions(full_length=True) == [
        None,
        None,
        10,
        11,
        12,
        None,
        13,
        14,
        17,
        18,
        22,
        23,
    ]

    pairs = s.get_aligned_pairs(matches_only=True)
    assert len(pairs) == 9
    assert pairs[0] == (2, 10)
    assert pairs[-1] == (11, 23)

    pairs_seq = s.get_aligned_pairs(with_seq=True)
    assert pairs_seq[0] == (0, None, None)
    assert pairs_seq[2] == (2, 10, "G")
    assert pairs_seq[7] == (7, 14, "t")  # mismatch lowercase
    assert pairs_seq[8] == (None, 15, "G")  # deletion
    assert pairs_seq[9] == (None, 16, "G")
    assert pairs_seq[12] == (None, 19, None)  # ref skip

    assert s.get_reference_sequence() == "GTAAtGGCCGG"

    counts, blocks = s.get_cigar_stats()
    assert counts[0] == 9  # M
    assert counts[1] == 1  # I
    assert counts[2] == 2  # D
    assert counts[3] == 3  # N
    assert counts[4] == 2  # S
    assert counts[10] == 3  # NM
    assert blocks[0] == 4  # 4 M blocks

    s.is_reverse = True
    assert s.get_forward_sequence() == "CCGGTTTTACGT"
    assert list(s.get_forward_qualities()) == list(range(31, 19, -1))


def test_aligned_pairs_with_seq_missing_md_raises() -> None:
    s = AlignedSegment()
    s.query_sequence = "ACGT"
    s.cigarstring = "4M"
    with pytest.raises(ValueError):
        s.get_aligned_pairs(with_seq=True)
    with pytest.raises(ValueError):
        s.get_reference_sequence()


def test_infer_read_length_with_hard_clip() -> None:
    s = AlignedSegment()
    s.cigarstring = "5H10M2I3S7H"
    assert s.infer_query_length() == 15
    assert s.infer_read_length() == 27


# ---------------------------------------------------------------------------
# Auxiliary tags
# ---------------------------------------------------------------------------


def test_aux_tags_all_types() -> None:
    s = AlignedSegment()
    s.set_tag("XA", "Y", value_type="A")
    s.set_tag("Xc", -5, value_type="c")
    s.set_tag("XC", 200, value_type="C")
    s.set_tag("Xs", -1000, value_type="s")
    s.set_tag("XS", 50000, value_type="S")
    s.set_tag("Xi", -100000, value_type="i")
    s.set_tag("XI", 3000000000, value_type="I")
    s.set_tag("Xf", 1.5, value_type="f")
    s.set_tag("XZ", "hello", value_type="Z")
    s.set_tag("XH", "1A2B", value_type="H")
    s.set_tag("B1", array.array("b", [-1, 2, -3]), value_type="Bc")
    s.set_tag("B2", array.array("B", [1, 2, 255]), value_type="BC")
    s.set_tag("B3", array.array("h", [-100, 100]), value_type="Bs")
    s.set_tag("B4", array.array("H", [0, 65000]), value_type="BS")
    s.set_tag("B5", [-10, 20, 30], value_type="Bi")
    s.set_tag("B6", [10, 20, 30], value_type="BI")
    s.set_tag("B7", [1.0, 2.5], value_type="Bf")

    assert s.has_tag("XA") is True
    assert s.has_tag("NO") is False
    assert s.get_tag("XA", with_value_type=True) == ("Y", "A")
    assert s.get_tag("Xc", with_value_type=True) == (-5, "c")
    assert s.get_tag("XC", with_value_type=True) == (200, "C")
    assert s.get_tag("Xs", with_value_type=True) == (-1000, "s")
    assert s.get_tag("XS", with_value_type=True) == (50000, "S")
    assert s.get_tag("Xi", with_value_type=True) == (-100000, "i")
    assert s.get_tag("XI", with_value_type=True) == (3000000000, "I")
    assert s.get_tag("Xf", with_value_type=True) == (1.5, "f")
    assert s.get_tag("XZ", with_value_type=True) == ("hello", "Z")
    assert s.get_tag("XH", with_value_type=True) == ("1A2B", "H")
    assert s.get_tag("B1", with_value_type=True) == (array.array("b", [-1, 2, -3]), "Bc")
    assert s.get_tag("B2", with_value_type=True) == (array.array("B", [1, 2, 255]), "BC")
    assert s.get_tag("B3", with_value_type=True) == (array.array("h", [-100, 100]), "Bs")
    assert s.get_tag("B4", with_value_type=True) == (array.array("H", [0, 65000]), "BS")
    assert s.get_tag("B5", with_value_type=True) == (array.array("i", [-10, 20, 30]), "Bi")
    assert s.get_tag("B6", with_value_type=True) == (array.array("I", [10, 20, 30]), "BI")
    assert s.get_tag("B7", with_value_type=True) == (array.array("f", [1.0, 2.5]), "Bf")

    # Delete tag
    s.set_tag("XZ", None)
    assert s.has_tag("XZ") is False
    with pytest.raises(KeyError):
        s.get_tag("XZ")

    # Replace via set_tags
    s.set_tags([("NM", 2), ("RG", "grp1", "Z"), ("XS", -10, "i")])
    assert s.get_tags() == [("NM", 2), ("RG", "grp1"), ("XS", -10)]
    assert s.get_tags(with_value_type=True) == [
        ("NM", 2, "C"),
        ("RG", "grp1", "Z"),
        ("XS", -10, "i"),
    ]


# ---------------------------------------------------------------------------
# Base modifications (MM/ML)
# ---------------------------------------------------------------------------


def test_modified_bases_forward_and_reverse() -> None:
    # Forward strand: C at 0, 2, 4 -> MM=C+m,0,1; skips 1st C (0), skips 2nd C (2), hits 4?
    # Delta=0 hits 1st C (0), delta=1 skips 1 C (2) and hits 3rd C (4)
    s = AlignedSegment()
    s.query_name = "m1"
    s.query_sequence = "CACACA"
    s.cigarstring = "6M"
    s.set_tag("MM", "C+m.,0,1;", value_type="Z")
    s.set_tag("ML", array.array("B", [200, 128]), value_type="BC")
    assert s.modified_bases == {("C", 0, "m"): [(0, 200), (4, 128)]}
    assert s.modified_bases_forward == {("C", 0, "m"): [(0, 200), (4, 128)]}

    # Reverse strand: read forward is CACACA, stored in BAM as reverse-comp TGTGTG.
    # G positions in BAM: 1, 3, 5. Forward C positions correspond to BAM 5, 3, 1.
    # Delta=0,1 from forward hits forward pos 0 (BAM 5) with 200 and forward pos 4 (BAM 1) with 128.
    sr = AlignedSegment()
    sr.query_name = "m2"
    sr.flag = 16
    sr.query_sequence = "TGTGTG"
    sr.cigarstring = "6M"
    sr.set_tag("MM", "C+m.,0,1;", value_type="Z")
    sr.set_tag("ML", array.array("B", [200, 128]), value_type="BC")
    assert sr.modified_bases == {("C", 1, "m"): [(1, 128), (5, 200)]}
    assert sr.modified_bases_forward == {("C", 0, "m"): [(4, 128), (0, 200)]}


# ---------------------------------------------------------------------------
# Serialization, equality, copy, pickle
# ---------------------------------------------------------------------------


def test_segment_string_dict_copy_pickle(monkeypatch: pytest.MonkeyPatch) -> None:
    import pysamx

    # `__init__.py` isn't re-exporting yet; expose temporarily so pickle resolves `module="pysamx"`.
    monkeypatch.setattr(pysamx, "AlignmentHeader", AlignmentHeader, raising=False)
    monkeypatch.setattr(pysamx, "AlignedSegment", AlignedSegment, raising=False)
    hdr = _sample_header()
    sam_line = "r1\t99\tchr1\t101\t60\t10M\t=\t301\t210\tACGTACGTAC\tIIIIIIIIII\tNM:i:0\tRG:Z:rg1"
    s = AlignedSegment.fromstring(sam_line, hdr)
    assert s.query_name == "r1"
    assert s.reference_start == 100
    assert s.next_reference_start == 300
    assert s.template_length == 210
    assert s.to_string() == sam_line
    assert (
        str(s)
        == "r1\t99\tchr1\t101\t60\t10M\tchr1\t301\t210\tACGTACGTAC\tarray('B', [40, 40, 40, 40, 40, 40, 40, 40, 40, 40])\t[('NM', 0), ('RG', 'rg1')]"
    )

    d = s.to_dict()
    s2 = AlignedSegment.from_dict(d, hdr)
    assert s2 == s
    assert s2.to_dict() == d

    s3 = s.copy()
    assert s3 == s
    s3.mapping_quality = 10
    assert s3 != s
    assert s.mapping_quality == 60

    for proto in range(pickle.HIGHEST_PROTOCOL + 1):
        sp = pickle.loads(pickle.dumps(s, protocol=proto))
        assert sp == s
        assert sp.reference_name == "chr1"
        assert sp.get_tag("RG") == "rg1"
        assert sp.header is not None
        assert sp.header == hdr
