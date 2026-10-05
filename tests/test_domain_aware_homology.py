from interface_esm.data.curation import (
    domain_aware_homology_stats,
    sequence_components_domain_aware,
)


def test_exact_sequence_is_linked():
    seq = "ACDEFGHIKLMNPQRSTVWY" * 3
    hit = domain_aware_homology_stats(seq, seq)
    assert hit is not None
    assert hit["identity"] == 1.0
    assert hit["whole_chain"]


def test_embedded_domain_rule_links_longer_context_without_bilateral_coverage():
    shared = "ACDEFGHIKLMNPQRSTVWY" * 2 + "ACDEFGHIKL"
    assert len(shared) == 50
    longer = "YYYYYYYYYYYYYYYYYYYYYYYYY" + shared + "VVVVVVVVVVVVVVVVVVVVVVVVV"
    assert len(longer) == 100

    hit = domain_aware_homology_stats(shared, longer)

    assert hit is not None
    assert hit["embedded_domain"]
    assert not hit["whole_chain"]
    assert hit["aligned"] >= 40
    assert hit["shorter_coverage"] >= 0.8
    assert hit["longer_coverage"] >= 0.4


def test_length_ratio_below_frozen_prefilter_is_not_linked():
    short = "ACDEFGHIKLMNPQRSTVWY" * 2
    long = short + "A" * 80
    assert len(short) / len(long) < 0.4
    assert domain_aware_homology_stats(short, long) is None


def test_domain_aware_components_are_transitive():
    a = "ACDEFGHIKLMNPQRSTVWY" * 3
    b = "GGGGGGGGGGGGGGGGGGGG" + a + "TTTTTTTTTTTTTTTTTTTT"
    c = b
    d = "VVVVVVVVVVAAAAAAAAAAGGGGGGGGGGCCCCCCCCCC" * 2

    groups, comparisons = sequence_components_domain_aware([a, b, c, d])

    assert comparisons == 3
    assert groups[a] == groups[b] == groups[c]
    assert groups[d] != groups[a]
