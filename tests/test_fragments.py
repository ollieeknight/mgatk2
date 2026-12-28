from core.config import SimpleRead
from processing.fragments import (
    Fragment,
    deduplicate_fragments,
    fragment_observations,
)


def _read(
    name,
    sequence="AAAA",
    quality=30,
    start=10,
    reverse=False,
    template_length=100,
    **kwargs,
):
    qualities = [quality] * len(sequence) if isinstance(quality, int) else quality
    return SimpleRead(
        reference_start=start,
        is_reverse=reverse,
        mapping_quality=kwargs.pop("mapping_quality", 60),
        query_sequence=sequence.encode(),
        query_qualities=bytes(qualities),
        cigar=[(0, len(sequence))],
        template_length=template_length,
        query_name=name,
        **kwargs,
    )


def test_deduplication_modes_choose_the_best_read():
    low = Fragment("z", [_read("z", quality=10)])
    high = Fragment("a", [_read("a", quality=40)])
    different_length = Fragment("length", [_read("length", template_length=120)])

    retained, stats = deduplicate_fragments(
        [low, high, different_length], "alignment_and_fragment_length"
    )
    assert [fragment.query_name for fragment in retained] == ["a", "length"]
    assert stats == {"duplicate_groups": 1, "duplicate_reads": 1}

    retained, _ = deduplicate_fragments([low, high, different_length], "alignment_start")
    assert [fragment.query_name for fragment in retained] == ["a"]

    retained, _ = deduplicate_fragments([low, high], "none")
    assert retained == [low, high]


def test_deduplication_is_stable_for_paired_reads():
    first = Fragment(
        "a",
        [
            _read("a", is_read1=True, is_paired=True),
            _read("a", start=20, reverse=True, is_read2=True, is_paired=True),
        ],
    )
    second = Fragment(
        "b",
        [
            _read("b", is_read1=True, is_paired=True),
            _read("b", start=20, reverse=True, is_read2=True, is_paired=True),
        ],
    )

    retained, _ = deduplicate_fragments([second, first], "alignment_and_fragment_length")

    assert [fragment.query_name for fragment in retained] == ["a"]


A, C = 0, 1


def test_agreeing_mates_count_once():
    fragment = Fragment(
        "pair",
        [
            _read("pair", start=0, is_paired=True),
            _read("pair", start=0, reverse=True, is_paired=True),
        ],
    )

    observations, stats = fragment_observations([fragment], 20, 0)

    assert observations["position"].tolist() == [0, 1, 2, 3]
    assert len(set(observations["strand"].tolist())) == 1  # one mate kept throughout
    assert stats["overlap_agreements"] == 4


def test_overlap_disagreements_downgrade_quality_or_mask():
    def disagreeing(quality_a, quality_c, min_baseq=0):
        fragment = Fragment(
            "pair",
            [
                _read("pair", "A", quality_a, start=0, is_paired=True),
                _read("pair", "C", quality_c, start=0, reverse=True, is_paired=True),
            ],
        )
        return fragment_observations([fragment], min_baseq, 0)

    observations, stats = disagreeing(30, 20)
    assert observations["allele"].tolist() == [A]
    assert observations["base_quality"].tolist() == [10]
    assert stats["overlap_disagreements"] == 1

    # Q30 vs Q20 downgrades to Q10, which fails min_baseq=20.
    observations, _ = disagreeing(30, 20, min_baseq=20)
    assert observations["position"].size == 0

    observations, _ = disagreeing(20, 30)
    assert observations["allele"].tolist() == [C]
    assert observations["base_quality"].tolist() == [10]

    observations, _ = disagreeing(30, 30)
    assert observations["position"].size == 0


def test_end_trimming_and_insertions_keep_register():
    read = _read("solo", "ACGTTTACGT", start=100)
    read.cigar = [(4, 2), (0, 3), (1, 2), (0, 3)]  # soft clip, match, insertion, match
    observations, _ = fragment_observations([Fragment("solo", [read])], 0, 1)

    # Query 0-1 soft-clipped so aligned span is [2, 10); min_dist=1 trims
    # aligned ends (query 2 -> ref 100 and query 9 -> ref 105). The insertion
    # (5-6) advances the query without consuming the reference.
    assert observations["position"].tolist() == [101, 102, 103, 104]
    assert observations["distance"].tolist() == [1, 2, 2, 1]


def test_tied_mates_do_not_favour_one_strand():
    """Always keeping the forward mate turned every overlap into strand bias."""
    fragments = [
        Fragment(
            f"read{index}",
            [
                _read(f"read{index}", "A", start=0, is_paired=True),
                _read(f"read{index}", "A", start=0, reverse=True, is_paired=True),
            ],
        )
        for index in range(200)
    ]

    strands = fragment_observations(fragments, 20, 0)[0]["strand"].tolist()

    assert len(strands) == 200
    assert 60 < sum(strands) < 140
    assert strands == fragment_observations(fragments, 20, 0)[0]["strand"].tolist()
